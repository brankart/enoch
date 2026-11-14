# Conditions of the connectivity destinations defined by a condition
# (ICONNECT2/2a): parser, compiled program, evaluation along a segment.
#
# Grammar (keywords and variable names are case-sensitive):
#     condition := or
#     or        := and { "or" and }
#     and       := unary { "and" unary }
#     unary     := "not" unary | "(" condition ")" | atom
#     atom      := "true"
#                | variable op number                 op: < <= > >=
#                | variable "in" "[" number "," number "]"   (closed interval)
#                | "month" "in" "{" integer { "," integer } "}"
#                | "in" area_name
#     variable  := lon | lat | age_days | year | month | doy
#                | any variable (obs, trajectory) of the trajectory files
#                  (depth, tracers: votemper, vosaline, voavt, ...)
# Units: those of the trajectory files (depth in m, positive down); age_days
# in days since the release (|t − release| in backward runs); year, month
# (1–12) and doy (day of year, 1–366) of the observation time, on the
# Gregorian calendar of the files.
#
# Evaluation on a segment between two observations, s ∈ [0, 1] (time
# t0 + s (t1 − t0)): every numeric variable (lon, lat, depth, tracers, age)
# is linear in s, as the position on the straight segment of the cell
# traversal; a comparison then holds on one interval of s. Calendar
# variables are piecewise constant (pieces bounded by the calendar
# boundaries crossed). `in area` holds on the pieces of the segment inside
# the ocean cells of the area (cell traversal). `and`, `or`, `not` are the
# intersection, union and complement of these sets of intervals. Intervals
# are closed: boundaries are treated as belonging to both sides
# (differences of measure zero). A comparison involving a non-finite value
# (NaN: masked tracer) is false on the whole segment.
#
# The compiled program (`CondOp`, reverse Polish) and the interval sets
# (`ISet`, fixed capacity) are plain value types: the same evaluation can run
# in a GPU kernel during the advection (online computation, later).

const COND_COMPARISONS = Dict(">" => 1, ">=" => 2, "<" => 3, "<=" => 4)
const COND_CALENDAR = ("year", "month", "doy")

# ---------------------------------------------------------------- parser

abstract type CondNode end
struct CondTrue <: CondNode end
struct CondCompare <: CondNode
    var :: String
    op :: Int                  # 1 >, 2 >=, 3 <, 4 <=
    value :: Float64
end
struct CondRange <: CondNode
    var :: String
    lo :: Float64
    hi :: Float64
end
struct CondMonths <: CondNode
    months :: Vector{Int}
end
struct CondArea <: CondNode
    area :: String
end
struct CondNot <: CondNode
    arg :: CondNode
end
struct CondAnd <: CondNode
    left :: CondNode
    right :: CondNode
end
struct CondOr <: CondNode
    left :: CondNode
    right :: CondNode
end

struct ConditionSyntaxError <: Exception
    text :: String
    message :: String
end
Base.showerror(io::IO, e::ConditionSyntaxError) =
    print(io, "condition \"", e.text, "\": ", e.message)

function cond_tokens(text)
    tokens = String[]
    i, n = 1, lastindex(text)
    while i <= n
        c = text[i]
        if isspace(c)
            i = nextind(text, i)
        elseif c in "()[]{},"
            push!(tokens, string(c)); i = nextind(text, i)
        elseif c in "<>"
            if i < n && text[nextind(text, i)] == '='
                push!(tokens, string(c, '=')); i = nextind(text, nextind(text, i))
            else
                push!(tokens, string(c)); i = nextind(text, i)
            end
        elseif isletter(c) || c == '_'
            j = i
            while j <= n && (isletter(text[j]) || isdigit(text[j]) || text[j] == '_')
                j = nextind(text, j)
            end
            push!(tokens, text[i:prevind(text, j)]); i = j
        elseif isdigit(c) || c in "+-."
            m = match(r"^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?", SubString(text, i))
            m === nothing && throw(ConditionSyntaxError(text, "unexpected '$c'"))
            push!(tokens, m.match); i += ncodeunits(m.match)
        else
            throw(ConditionSyntaxError(text, "unexpected character '$c'"))
        end
    end
    return tokens
end

"""
    parse_condition(text) -> CondNode

Parse a condition (grammar at the top of src/Connectivity/conditions.jl).
Throws `ConditionSyntaxError`.
"""
function parse_condition(text::AbstractString)
    text = String(text)
    tokens = cond_tokens(text)
    pos = Ref(1)
    peek() = pos[] <= length(tokens) ? tokens[pos[]] : ""
    next!() = (t = peek(); t == "" && throw(ConditionSyntaxError(text, "unexpected end")); pos[] += 1; t)
    expect!(t) = (s = next!(); s == t || throw(ConditionSyntaxError(text, "expected '$t', found '$s'")); s)
    isname(t) = occursin(r"^[A-Za-z_][A-Za-z0-9_]*$", t) && !(t in ("and", "or", "not", "in", "true"))
    function number!()
        t = next!()
        x = tryparse(Float64, t)
        (x === nothing || !isfinite(x)) && throw(ConditionSyntaxError(text, "expected a number, found '$t'"))
        return x
    end
    function por()
        node = pand()
        while peek() == "or"
            next!(); node = CondOr(node, pand())
        end
        return node
    end
    function pand()
        node = punary()
        while peek() == "and"
            next!(); node = CondAnd(node, punary())
        end
        return node
    end
    function punary()
        t = peek()
        if t == "not"
            next!(); return CondNot(punary())
        elseif t == "("
            next!(); node = por(); expect!(")"); return node
        elseif t == "true"
            next!(); return CondTrue()
        elseif t == "in"
            next!()
            name = next!()
            isname(name) || throw(ConditionSyntaxError(text, "expected an area name after 'in', found '$name'"))
            return CondArea(name)
        elseif isname(t)
            var = next!()
            op = next!()
            if haskey(COND_COMPARISONS, op)
                return CondCompare(var, COND_COMPARISONS[op], number!())
            elseif op == "in"
                if peek() == "["
                    next!(); lo = number!(); expect!(","); hi = number!(); expect!("]")
                    lo <= hi || throw(ConditionSyntaxError(text, "empty interval [$lo, $hi]"))
                    return CondRange(var, lo, hi)
                elseif peek() == "{"
                    var == "month" || throw(ConditionSyntaxError(text, "a set {...} is only allowed for month"))
                    next!()
                    months = Int[]
                    while true
                        x = number!()
                        (isinteger(x) && 1 <= x <= 12) ||
                            throw(ConditionSyntaxError(text, "month $x not an integer in 1..12"))
                        push!(months, Int(x))
                        s = next!()
                        s == "}" && break
                        s == "," || throw(ConditionSyntaxError(text, "expected ',' or '}', found '$s'"))
                    end
                    return CondMonths(months)
                else
                    throw(ConditionSyntaxError(text, "expected '[' or '{' after '$var in'"))
                end
            else
                throw(ConditionSyntaxError(text, "expected a comparison (< <= > >=) or 'in' after '$var', found '$op'"))
            end
        else
            throw(ConditionSyntaxError(text, t == "" ? "unexpected end" : "unexpected '$t'"))
        end
    end
    isempty(tokens) && throw(ConditionSyntaxError(text, "empty condition"))
    node = por()
    pos[] <= length(tokens) && throw(ConditionSyntaxError(text, "unexpected '$(tokens[pos[]])'"))
    return node
end

"""Variable names and area names used by a condition."""
function condition_names(node::CondNode)
    vars, areas = String[], String[]
    walk(n::CondCompare) = push!(vars, n.var)
    walk(n::CondRange) = push!(vars, n.var)
    walk(n::CondMonths) = push!(vars, "month")
    walk(n::CondArea) = push!(areas, n.area)
    walk(n::CondNot) = walk(n.arg)
    walk(n::Union{CondAnd, CondOr}) = (walk(n.left); walk(n.right))
    walk(::CondTrue) = nothing
    walk(node)
    return unique(vars), unique(areas)
end

# --------------------------------------------------------------- program

const OP_TRUE, OP_COMPARE, OP_RANGE, OP_MONTHS, OP_AREA, OP_NOT, OP_AND, OP_OR = Int8.(1:8)
const CAL_YEAR, CAL_MONTH, CAL_DOY = -1, -2, -3        # variable codes of calendar variables

"""One operation of a compiled condition (reverse Polish)."""
struct CondOp
    kind :: Int8
    var :: Int16       # numeric variable slot (> 0), calendar code (< 0), or area index
    op :: Int8         # comparison: 1 >, 2 >=, 3 <, 4 <=
    a :: Float64       # value, or interval lower bound
    b :: Float64       # interval upper bound
    months :: UInt16   # bit m − 1 set for month m
end
CondOp(kind; var = 0, op = 0, a = 0.0, b = 0.0, months = 0) =
    CondOp(Int8(kind), Int16(var), Int8(op), Float64(a), Float64(b), UInt16(months))

"""
    compile_condition(node, slot, area_index) -> (program, stack depth)

`slot(name)`: slot (> 0) of a numeric variable, or `nothing` if unknown;
`area_index(name)`: index of an area, or `nothing`.
"""
function compile_condition(node::CondNode, slot, area_index)
    prog = CondOp[]
    depth, maxdepth = Ref(0), Ref(0)
    push(op) = (push!(prog, op); depth[] += 1; maxdepth[] = max(maxdepth[], depth[]))
    pop(op, n) = (push!(prog, op); depth[] -= n - 1)
    function var_code(name)
        name == "year" && return CAL_YEAR
        name == "month" && return CAL_MONTH
        name == "doy" && return CAL_DOY
        s = slot(name)
        s === nothing && throw(ArgumentError("unknown variable '$name' (not in the trajectory files; " *
                                             "known: lon, lat, age_days, year, month, doy, and the " *
                                             "variables (obs, trajectory) of the files)"))
        return s
    end
    emit(n::CondTrue) = push(CondOp(OP_TRUE))
    emit(n::CondCompare) = push(CondOp(OP_COMPARE; var = var_code(n.var), op = n.op, a = n.value))
    emit(n::CondRange) = push(CondOp(OP_RANGE; var = var_code(n.var), a = n.lo, b = n.hi))
    emit(n::CondMonths) = push(CondOp(OP_MONTHS; var = CAL_MONTH, months = sum(UInt16(1) << (m - 1) for m in unique(n.months))))
    function emit(n::CondArea)
        k = area_index(n.area)
        k === nothing && throw(ArgumentError("unknown area '$(n.area)' (not in [areas])"))
        push(CondOp(OP_AREA; var = k))
    end
    emit(n::CondNot) = (emit(n.arg); pop(CondOp(OP_NOT), 1))
    emit(n::CondAnd) = (emit(n.left); emit(n.right); pop(CondOp(OP_AND), 2))
    emit(n::CondOr) = (emit(n.left); emit(n.right); pop(CondOp(OP_OR), 2))
    emit(node)
    return prog, maxdepth[]
end

# --------------------------------------------------------- interval sets

const ISET_CAPACITY = 8

"""
Sorted, disjoint closed intervals of [0, 1] (at most `ISET_CAPACITY`).
`overflow`: intervals had to be merged (the set may be too large).
"""
struct ISet
    n :: Int
    lo :: NTuple{ISET_CAPACITY, Float64}
    hi :: NTuple{ISET_CAPACITY, Float64}
    overflow :: Bool
end

const ISET_EMPTY = ISet(0, ntuple(_ -> 0.0, ISET_CAPACITY), ntuple(_ -> 0.0, ISET_CAPACITY), false)
const ISET_FULL = ISet(1, ntuple(k -> 0.0, ISET_CAPACITY), ntuple(k -> k == 1 ? 1.0 : 0.0, ISET_CAPACITY), false)

@inline _put(t::NTuple{ISET_CAPACITY, Float64}, k, x) = ntuple(i -> i == k ? Float64(x) : t[i], Val(ISET_CAPACITY))

"""Add the interval [a, b] (clipped to [0, 1]) to a set, merging overlaps."""
@inline function iset_add(s::ISet, a, b)
    a, b = max(Float64(a), 0.0), min(Float64(b), 1.0)
    a <= b || return s
    lo, hi, n, ov = s.lo, s.hi, s.n, s.overflow
    # Merge with every interval it touches; insert in order.
    out_lo, out_hi, m = lo, hi, 0
    inserted = false
    for k in 1:ISET_CAPACITY
        k <= n || break
        if hi[k] < a                                   # entirely before
            m += 1; out_lo = _put(out_lo, m, lo[k]); out_hi = _put(out_hi, m, hi[k])
        elseif lo[k] > b                               # entirely after: insert [a, b] first
            if !inserted
                if m < ISET_CAPACITY
                    m += 1; out_lo = _put(out_lo, m, a); out_hi = _put(out_hi, m, b)
                else
                    out_hi = _put(out_hi, m, max(out_hi[m], b)); ov = true
                end
                inserted = true
            end
            if m < ISET_CAPACITY
                m += 1; out_lo = _put(out_lo, m, lo[k]); out_hi = _put(out_hi, m, hi[k])
            else
                out_hi = _put(out_hi, m, max(out_hi[m], hi[k])); ov = true
            end
        else                                           # overlapping: absorb
            a, b = min(a, lo[k]), max(b, hi[k])
        end
    end
    if !inserted
        if m < ISET_CAPACITY
            m += 1; out_lo = _put(out_lo, m, a); out_hi = _put(out_hi, m, b)
        else
            out_hi = _put(out_hi, m, max(out_hi[m], b)); ov = true
        end
    end
    return ISet(m, out_lo, out_hi, ov)
end

@inline function iset_intersect(x::ISet, y::ISet)
    r = ISet(0, x.lo, x.hi, x.overflow | y.overflow)
    i, j = 1, 1
    while i <= x.n && j <= y.n
        a, b = max(x.lo[i], y.lo[j]), min(x.hi[i], y.hi[j])
        a <= b && (r = iset_add(r, a, b))
        x.hi[i] < y.hi[j] ? (i += 1) : (j += 1)
    end
    return r
end

@inline function iset_union(x::ISet, y::ISet)
    r = ISet(x.n, x.lo, x.hi, x.overflow | y.overflow)
    for j in 1:ISET_CAPACITY
        j <= y.n || break
        r = iset_add(r, y.lo[j], y.hi[j])
    end
    return r
end

@inline function iset_complement(x::ISet)
    r = ISet(0, x.lo, x.hi, x.overflow)
    prev = 0.0
    for k in 1:ISET_CAPACITY
        k <= x.n || break
        x.lo[k] > prev && (r = iset_add(r, prev, x.lo[k]))
        prev = x.hi[k]
    end
    prev < 1.0 && (r = iset_add(r, prev, 1.0))
    x.n == 0 && (r = iset_add(r, 0.0, 1.0))
    return r
end

"""Set of s ∈ [0, 1] where v0 + s (v1 − v0) satisfies the comparison `op` with c."""
@inline function linear_compare(v0, v1, op, c)
    (isfinite(v0) && isfinite(v1)) || return ISET_EMPTY
    holds(v) = op == 1 ? v > c : op == 2 ? v >= c : op == 3 ? v < c : v <= c
    d = v1 - v0
    if d == 0
        return holds(v0) ? ISET_FULL : ISET_EMPTY
    end
    s = (c - v0) / d                                    # crossing of the threshold
    increasing_true = (d > 0) == (op <= 2)              # condition true after the crossing
    if increasing_true
        holds(v1) || return ISET_EMPTY
        return iset_add(ISET_EMPTY, max(s, 0.0), 1.0)
    else
        holds(v0) || return ISET_EMPTY
        return iset_add(ISET_EMPTY, 0.0, min(s, 1.0))
    end
end

# -------------------------------------------------------------- calendar
#
# Proleptic Gregorian calendar without dependencies (days ↔ civil date,
# H. Hinnant's algorithms), in seconds since 1970-01-01 (Unix epoch).

"""Days since 1970-01-01 of the date y-m-d (proleptic Gregorian)."""
@inline function days_from_civil(y, m, d)
    y -= m <= 2
    era = fld(y, 400)
    yoe = y - era * 400
    doy = fld(153 * (m + (m > 2 ? -3 : 9)) + 2, 5) + d - 1
    doe = yoe * 365 + fld(yoe, 4) - fld(yoe, 100) + doy
    return era * 146097 + doe - 719468
end

"""Date (y, m, d) of a day number since 1970-01-01."""
@inline function civil_from_days(z)
    z += 719468
    era = fld(z, 146097)
    doe = z - era * 146097
    yoe = fld(doe - fld(doe, 1460) + fld(doe, 36524) - fld(doe, 146096), 365)
    y = yoe + era * 400
    doy = doe - (365 * yoe + fld(yoe, 4) - fld(yoe, 100))
    mp = fld(5 * doy + 2, 153)
    d = doy - fld(153 * mp + 2, 5) + 1
    m = mp + (mp < 10 ? 3 : -9)
    return (y + (m <= 2), m, d)
end

valid_date(y, m, d) = 1 <= m <= 12 && 1 <= d <= 31 && civil_from_days(days_from_civil(y, m, d)) == (y, m, d)

"""Calendar of the time axis: the origin of "seconds since <origin>" in seconds since 1970-01-01."""
struct ConditionCalendar
    origin :: Float64
end

"""Calendar from the time units of a trajectory file (seconds since a date, Gregorian)."""
function condition_calendar(units::AbstractString)
    scale, origin = parse_time_units(units)
    scale == 1.0 || throw(ArgumentError("calendar conditions need time units in seconds (\"$units\")"))
    m = match(r"^\s*(-?\d+)-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{1,2})(?::(\d{1,2}(?:\.\d*)?))?)?\s*(?:Z|UTC)?\s*$", origin)
    m === nothing && throw(ArgumentError("cannot read the time origin '$origin' of \"$units\""))
    y, mo, d = parse.(Int, (m[1], m[2], m[3]))
    valid_date(y, mo, d) || throw(ArgumentError("invalid time origin '$origin' of \"$units\""))
    h = m[4] === nothing ? 0 : parse(Int, m[4])
    mi = m[5] === nothing ? 0 : parse(Int, m[5])
    s = m[6] === nothing ? 0.0 : parse(Float64, m[6])
    return ConditionCalendar(days_from_civil(y, mo, d) * 86400.0 + h * 3600 + mi * 60 + s)
end

"""Civil date (y, m, d) and day number of time t [s since the origin]."""
@inline function cal_date(c::ConditionCalendar, t)
    day = floor(Int, (c.origin + t) / 86400)
    return civil_from_days(day)..., day
end

"""Time [s since the origin] of 00:00 on y-m-d (month may be 13: next year)."""
@inline cal_time(c::ConditionCalendar, y, m, d) =
    days_from_civil(y + fld(m - 1, 12), mod(m - 1, 12) + 1, d) * 86400.0 - c.origin

@inline function cal_value(c::ConditionCalendar, code, t)
    y, m, d, day = cal_date(c, t)
    code == CAL_YEAR && return Float64(y)
    code == CAL_MONTH && return Float64(m)
    return Float64(day - days_from_civil(y, 1, 1) + 1)
end

@inline function cal_next(c::ConditionCalendar, code, t)    # first time after t where the value changes
    y, m, d, day = cal_date(c, t)
    code == CAL_YEAR && return cal_time(c, y + 1, 1, 1)
    code == CAL_MONTH && return cal_time(c, y, m + 1, 1)
    return (day + 1) * 86400.0 - c.origin
end

"""Set of s where the calendar test `test(value)` holds on the segment t0 → t1."""
function calendar_set(test, code, cal::ConditionCalendar, t0, t1)
    t0 == t1 && return test(cal_value(cal, code, t0)) ? ISET_FULL : ISET_EMPTY
    ta, tb = minmax(t0, t1)
    r = ISET_EMPTY
    τ = ta
    while τ < tb
        τn = min(cal_next(cal, code, τ), tb)
        if test(cal_value(cal, code, τ))
            sa, sb = (τ - t0) / (t1 - t0), (τn - t0) / (t1 - t0)
            r = iset_add(r, min(sa, sb), max(sa, sb))
        end
        τ = τn
    end
    # Closed intervals: the end point belongs to the segment (a new value may start exactly there).
    if test(cal_value(cal, code, tb))
        s = (tb - t0) / (t1 - t0)
        r = iset_add(r, s, s)
    end
    return r
end

# ------------------------------------------------------------ evaluation

"""
Data of one segment for the evaluation: values of the numeric variables
at both ends (`v0`, `v1`, indexed by slot), times, cell pieces of the
segment (`segment_pieces!`; for areas), area cell masks, calendar.
"""
struct SegmentValues{A, P}
    v0 :: A
    v1 :: A
    t0 :: Float64
    t1 :: Float64
    pieces :: P
end

"""
    condition_set(prog, stack, seg, cells, areas, cal) -> ISet

Set of s ∈ [0, 1] of the segment where the compiled condition holds.
`stack`: work vector of ISet (length ≥ stack depth of the program);
`areas`: cell masks (nx, ny) of the areas; `cells`: DestinationCells.
"""
function condition_set(prog::AbstractVector{CondOp}, stack::Vector{ISet}, seg::SegmentValues, cells, areas, cal)
    sp = 0
    @inbounds for op in prog
        k = op.kind
        if k == OP_TRUE
            sp += 1; stack[sp] = ISET_FULL
        elseif k == OP_COMPARE || k == OP_RANGE
            sp += 1
            if op.var > 0
                v0, v1 = Float64(seg.v0[op.var]), Float64(seg.v1[op.var])
                stack[sp] = k == OP_COMPARE ? linear_compare(v0, v1, op.op, op.a) :
                            iset_intersect(linear_compare(v0, v1, 2, op.a), linear_compare(v0, v1, 4, op.b))
            else
                a, b, o = op.a, op.b, op.op
                test = k == OP_COMPARE ?
                    (v -> o == 1 ? v > a : o == 2 ? v >= a : o == 3 ? v < a : v <= a) : (v -> a <= v <= b)
                stack[sp] = calendar_set(test, op.var, cal, seg.t0, seg.t1)
            end
        elseif k == OP_MONTHS
            sp += 1
            mask = op.months
            stack[sp] = calendar_set(v -> (mask >> (Int(v) - 1)) & 1 == 1, CAL_MONTH, cal, seg.t0, seg.t1)
        elseif k == OP_AREA
            sp += 1
            r = ISET_EMPTY
            m = areas[op.var]
            for (i, j, s_in, s_out) in seg.pieces
                ci, cj = checked_ocean_cell(cells, i, j)
                ci > 0 && m[ci, cj] && (r = iset_add(r, s_in, s_out))
            end
            stack[sp] = r
        elseif k == OP_NOT
            stack[sp] = iset_complement(stack[sp])
        elseif k == OP_AND
            stack[sp - 1] = iset_intersect(stack[sp - 1], stack[sp]); sp -= 1
        else
            stack[sp - 1] = iset_union(stack[sp - 1], stack[sp]); sp -= 1
        end
    end
    return stack[1]
end

# ----------------------------------------------------------------- areas

"""
    read_polygon(spec, base_dir) -> Vector{NTuple{2, Float64}}

Polygon of an area: a file name (relative to `base_dir`: one "lon lat" pair
per line, separated by spaces, tabs or a comma; '#' starts a comment), or a
list of [lon, lat] pairs. At least 3 vertices; closing is implicit.
"""
function read_polygon(spec, base_dir = ".")
    pts = NTuple{2, Float64}[]
    if spec isa AbstractString
        path = isabspath(spec) ? spec : joinpath(base_dir, spec)
        isfile(path) || throw(ArgumentError("area polygon file not found: $path"))
        for (n, line) in enumerate(eachline(path))
            line = strip(split(line, '#')[1])
            isempty(line) && continue
            f = split(line, r"[\s,]+"; keepempty = false)
            x = length(f) == 2 ? tryparse.(Float64, f) : nothing
            (x === nothing || any(isnothing, x)) && throw(ArgumentError("$path line $n: expected 'lon lat'"))
            push!(pts, (x[1], x[2]))
        end
    elseif spec isa AbstractVector
        for v in spec
            (v isa AbstractVector && length(v) == 2 && all(x -> x isa Real, v)) ||
                throw(ArgumentError("area polygon: expected a list of [lon, lat] pairs"))
            push!(pts, (Float64(v[1]), Float64(v[2])))
        end
    else
        throw(ArgumentError("area: expected a polygon file name or a list of [lon, lat] pairs"))
    end
    length(pts) >= 3 || throw(ArgumentError("area polygon: at least 3 vertices needed"))
    return pts
end

"""Point in polygon (even–odd rule), in the plane (lon, lat)."""
function inside_polygon(poly, x, y)
    inside = false
    n = length(poly)
    j = n
    for i in 1:n
        xi, yi = poly[i]
        xj, yj = poly[j]
        if (yi > y) != (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi
            inside = !inside
        end
        j = i
    end
    return inside
end

"""
    area_mask(cells, grid, poly) -> Matrix{Bool}

Ocean model cells whose T point lies inside the polygon (lon, lat).
"""
function area_mask(cells::DestinationCells, grid, poly)
    lon, lat = tpoint_lonlat(grid)
    return [cells.ocean[i, j] && inside_polygon(poly, lon[i, j], lat[i, j]) for i in 1:cells.nx, j in 1:cells.ny]
end
