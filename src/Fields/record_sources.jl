# Sources of field records (one 3D snapshot per time record).
#
# A source provides:
#   record_times(source)         -> Vector{Float64}, increasing [s]
#   record_size(source)          -> (nx, ny, nz)
#   load_record!(dest, source, n) copies record n into dest (nx, ny, nz)
# The time window (field_window.jl) only loads the records it needs, so a
# file-based source (to be added with the NEMO reader) reads data
# progressively in time.

abstract type AbstractRecordSource end

# Sources reading files may keep them open between records; `close` releases
# them (a closed source reopens its files when a record is requested).
Base.close(::AbstractRecordSource) = nothing

"""
    ArrayRecords(data, times)

In-memory source: `data[:, :, :, n]` is the record at time `times[n]` [s]
(Float64 or Float32 values).
"""
struct ArrayRecords{T <: AbstractFloat} <: AbstractRecordSource
    data :: Array{T, 4}
    times :: Vector{Float64}
    function ArrayRecords(data::AbstractArray{T, 4}, times) where {T}
        size(data, 4) == length(times) ||
            throw(DimensionMismatch("data has $(size(data, 4)) records, times has $(length(times))"))
        check_record_times(times)
        F = T in (Float32, Float64) ? T : Float64
        return new{F}(convert(Array{F, 4}, data), collect(Float64, times))
    end
end

"""
    ConstantRecords(field, times)

Source of a steady field: every record equals the 3D array `field`.
"""
struct ConstantRecords <: AbstractRecordSource
    field :: Array{Float64, 3}
    times :: Vector{Float64}
    function ConstantRecords(field, times)
        check_record_times(times)
        return new(field, collect(Float64, times))
    end
end

function check_record_times(times)
    isempty(times) && throw(ArgumentError("a field needs at least one time record"))
    all(isfinite, times) && issorted(times; lt = <=) ||
        throw(ArgumentError("record times must be finite and strictly increasing"))
end

record_times(s::Union{ArrayRecords, ConstantRecords}) = s.times
record_size(s::ArrayRecords) = size(s.data)[1:3]
record_size(s::ConstantRecords) = size(s.field)
load_record!(dest, s::ArrayRecords, n) = copyto!(dest, view(s.data, :, :, :, n))
load_record!(dest, s::ConstantRecords, n) = copyto!(dest, s.field)

"""
    ScaledRecords(source, factor)

Records of `source` multiplied element-wise by `factor` (an array of size
(nx, ny, nz), e.g. mask / scale factor), applied when a record is loaded.
"""
struct ScaledRecords{S <: AbstractRecordSource} <: AbstractRecordSource
    source :: S
    factor :: Array{Float64, 3}
    function ScaledRecords(source::S, factor) where {S}
        size(factor) == record_size(source) ||
            throw(DimensionMismatch("factor size $(size(factor)) ≠ record size $(record_size(source))"))
        return new{S}(source, Float64.(factor))
    end
end

Base.close(s::ScaledRecords) = close(s.source)
record_times(s::ScaledRecords) = record_times(s.source)
record_size(s::ScaledRecords) = record_size(s.source)
function load_record!(dest, s::ScaledRecords, n)
    load_record!(dest, s.source, n)
    dest .*= s.factor
    return dest
end
