# Reading gridded fields from NetCDF files (one file or a sequence of files).
#
# Time axis: CF units "<unit> since <origin>" with unit in seconds, minutes,
# hours, days. Times are converted to seconds since <origin>. Calendars are
# not interpreted: only offsets from the origin are used, so months/years
# units are rejected. All files of a field (and all fields of a run) must
# share the same origin string.
# Field values: decoded with the CF attributes (scale_factor, add_offset);
# missing values (_FillValue) and non-finite values (NaN, found on land in
# some NEMO/XIOS outputs) are replaced by 0, as on land in NEMO output.

const TIME_UNIT_SECONDS = Dict("second" => 1.0, "seconds" => 1.0, "s" => 1.0, "sec" => 1.0,
                               "minute" => 60.0, "minutes" => 60.0, "min" => 60.0,
                               "hour" => 3600.0, "hours" => 3600.0, "h" => 3600.0,
                               "day" => 86400.0, "days" => 86400.0, "d" => 86400.0)

"""
    parse_time_units(units) -> (seconds_per_unit, origin)

Parse CF time units such as "seconds since 2000-01-01 00:00:00".
"""
function parse_time_units(units::AbstractString)
    m = match(r"^\s*(\w+)\s+since\s+(.+?)\s*$"i, units)
    m === nothing && throw(ArgumentError("cannot parse time units \"$units\""))
    unit = lowercase(m.captures[1])
    haskey(TIME_UNIT_SECONDS, unit) ||
        throw(ArgumentError("unsupported time unit \"$unit\" in \"$units\" (use seconds, minutes, hours or days)"))
    return TIME_UNIT_SECONDS[unit], replace(m.captures[2], r"\s+" => " ")
end

"""
    expand_file_pattern(pattern) -> Vector{String}

Files matching `pattern`, sorted by name. `*` (any characters) is allowed in
the file name, not in directory names. Without `*`, the file must exist.
"""
function expand_file_pattern(pattern::AbstractString)
    dir, base = dirname(pattern), basename(pattern)
    occursin('*', dir) && throw(ArgumentError("'*' is only allowed in file names: $pattern"))
    if !occursin('*', base)
        isfile(pattern) || throw(ArgumentError("file not found: $pattern"))
        return [String(pattern)]
    end
    searchdir = isempty(dir) ? "." : dir
    isdir(searchdir) || throw(ArgumentError("directory not found: $searchdir"))
    regex = Regex("^" * join(c == '*' ? ".*" : c in "\\^\$.|?+()[]{}" ? "\\" * c : string(c)
                             for c in base) * "\$")
    names = sort!(filter(n -> occursin(regex, n), readdir(searchdir)))
    isempty(names) && throw(ArgumentError("no file matches $pattern"))
    return [isempty(dir) ? n : joinpath(dir, n) for n in names]
end

# Lock serialising all NetCDF/HDF5 calls made while records may be read in
# the background (src/Fields/field_window.jl): the libraries are not
# thread-safe, even for different files.
const NETCDF_LOCK = ReentrantLock()

"""Run `f()` holding NETCDF_LOCK."""
with_netcdf_lock(f) = lock(f, NETCDF_LOCK)

# File currently open for reading records (kept open between records, so that
# reading a record does not reopen the file; replaced when the next record is
# in another file of the sequence; released by `close`).
mutable struct OpenNetCDFFile
    file :: Int            # index in `files`, 0 = none open
    dataset :: Any         # NCDataset or nothing
    variable :: Any        # the variable in that dataset
end

"""
    NetCDFRecords(files, varname; time_var = "time_counter")

Record source reading `varname` (dimensions x, y, z, time in Julia order, or
x, y, time for 2-D fields, then nz = 1) from the sequence `files`, one
record at a time. The file of the last record read stays open until a
record of another file is read or `close(source)` is called.
"""
struct NetCDFRecords <: AbstractRecordSource
    files :: Vector{String}
    varname :: String
    file_index :: Vector{Int}
    local_index :: Vector{Int}
    times :: Vector{Float64}       # [s since origin]
    time_origin :: String
    size3 :: NTuple{3, Int}
    attributes :: Dict{String, Any}   # units, long_name, standard_name of the variable
    open_file :: OpenNetCDFFile
end

function NetCDFRecords(files, varname; time_var = "time_counter")
    isempty(files) && throw(ArgumentError("no file given for variable $varname"))
    file_index, local_index, times = Int[], Int[], Float64[]
    origin, size3 = "", (0, 0, 0)
    attributes = Dict{String, Any}()
    for (f, path) in enumerate(files)
        NCDataset(path) do ds
            haskey(ds, varname) || throw(ArgumentError("$path: variable '$varname' not found"))
            haskey(ds, time_var) || throw(ArgumentError("$path: time variable '$time_var' not found"))
            v = ds[varname]
            dims = dimnames(v)
            length(dims) in (3, 4) && dims[end] == dimnames(ds[time_var])[1] ||
                throw(ArgumentError("$path: '$varname' must have dimensions (x, y, z, $time_var) " *
                                    "or (x, y, $time_var) in Julia order, found $dims"))
            vsize = length(dims) == 4 ? size(v)[1:3] : (size(v)[1:2]..., 1)
            factor, o = parse_time_units(ds[time_var].attrib["units"])
            if f == 1
                origin, size3 = o, vsize
                for a in ("units", "long_name", "standard_name")
                    haskey(v.attrib, a) && (attributes[a] = v.attrib[a])
                end
            end
            o == origin || throw(ArgumentError("$path: time origin \"$o\" differs from \"$origin\""))
            vsize == size3 || throw(ArgumentError("$path: '$varname' size differs from first file"))
            raw = ds[time_var].var[:]
            for (k, t) in enumerate(raw)
                push!(file_index, f); push!(local_index, k); push!(times, factor * Float64(t))
            end
        end
    end
    k = findfirst(i -> times[i] <= times[i - 1], 2:length(times))
    k === nothing || throw(ArgumentError(
        "times of '$varname' are not strictly increasing: record $(local_index[k + 1]) of " *
        "$(files[file_index[k + 1]]) is not after record $(local_index[k]) of $(files[file_index[k]]) " *
        "(check the order of the files, or of [input] time_tags)"))
    return NetCDFRecords(collect(String, files), String(varname), file_index, local_index, times,
                         origin, size3, attributes, OpenNetCDFFile(0, nothing, nothing))
end

record_times(s::NetCDFRecords) = s.times
record_size(s::NetCDFRecords) = s.size3

function Base.close(s::NetCDFRecords)
    with_netcdf_lock() do
        h = s.open_file
        h.dataset === nothing || close(h.dataset)
        h.file, h.dataset, h.variable = 0, nothing, nothing
    end
    return nothing
end

load_record!(dest, s::NetCDFRecords, n) = with_netcdf_lock(() -> read_netcdf_record!(dest, s, n))

function read_netcdf_record!(dest, s::NetCDFRecords, n)
    h = s.open_file
    if h.file != s.file_index[n]
        close(s)
        ds = NCDataset(s.files[s.file_index[n]])
        h.file, h.dataset, h.variable = s.file_index[n], ds, ds[s.varname]
    end
    v = h.variable
    values = ndims(v) == 4 ? v[:, :, :, s.local_index[n]] : v[:, :, s.local_index[n]]
    dest .= nonfinite_to_zero.(reshape(values, size(dest)))       # fused: no temporary array
    return dest
end

"""
    load_all_records(source; eltype = Float64) -> ArrayRecords

Read every record of `source` into memory, stored as `eltype`.
"""
function load_all_records(s::AbstractRecordSource; eltype = Float64)
    times = record_times(s)
    data = zeros(eltype, record_size(s)..., length(times))
    for n in eachindex(times)
        load_record!(view(data, :, :, :, n), s, n)
    end
    close(s)
    return ArrayRecords(data, times)
end

@inline nonfinite_to_zero(x) = (x === missing || !isfinite(x)) ? 0.0 : Float64(x)
