# Devices: where the particles are advected.
#
# `device = nothing` (default): the CPU code of src/Advection/advect.jl,
# threaded over particles. Otherwise a device object runs the same
# per-particle functions (`step_particle!`, `release_particle!`) as
# kernels, on arrays held by the device:
#   - the grid and the particle arrays are copied to the device once per run;
#   - every time window keeps a mirror of its slots on the device, updated
#     when a record is loaded (records are read and converted on the CPU);
#   - kernels receive WindowView's (device data, record times, slot
#     contents as a tuple) instead of the windows;
#   - particles are copied back to the CPU only when needed (outputs).
# The per-particle arithmetic is the same as on the CPU; on a GPU, results
# agree with the CPU within round-off (fused multiply-add, device libm),
# they are not bit-identical.
#
# A device implements
#   device_array(device, a)            copy of the CPU array `a` on the device
#   launch!(device, f, n, args...)     f(i, args...) for i = 1..n (a kernel)
#   synchronize(device)                wait for the launched kernels
#   copy_slot!(device, dest, src, s)   copy slot s of the CPU array src (nx, ny, nz, nslots) to dest
# `SerialDevice` is the reference implementation on the CPU (one thread,
# CPU arrays): it runs the device code path where no GPU is available. GPU
# devices are defined in package extensions (ext/), loaded with the GPU
# packages: `device_from_name`.

"""
    SerialDevice()

Reference device: runs the device code path (kernels, window views,
copies) on the CPU, serially. For tests and comparisons.
"""
struct SerialDevice end

device_array(::SerialDevice, a::AbstractArray) = copy(a)
function launch!(::SerialDevice, f, n, args...)
    for i in 1:n
        f(i, args...)
    end
    return nothing
end
synchronize(::SerialDevice) = nothing

# Default slot copy: contiguous block of slot s (5-argument copyto!, which
# GPU array packages implement between CPU and device arrays).
function copy_slot!(device, dest, src, s)
    len = prod(size(src)[1:3])
    copyto!(dest, (s - 1) * len + 1, src, (s - 1) * len + 1, len)
    return dest
end

# ---------------------------------------------------------------------------
# Copies of structures with every array replaced by f(array).

"""
    map_arrays(f, x)

Copy of `x` with every array `a` it holds (recursively, through tuples,
named tuples and the structures listed in DEVICE_STRUCTS) replaced by
`f(a)`. Used to move grids and fields to a device (`f = a -> device_array(d, a)`)
and, in the GPU extensions, to convert them for kernels.
"""
map_arrays(f, a::AbstractArray) = f(a)
map_arrays(f, x::Union{Tuple, NamedTuple}) = map(y -> map_arrays(f, y), x)
map_arrays(f, x) = x                     # numbers, Bool, nothing, Val, singletons, ...

const DEVICE_STRUCTS = Union{RegularLonLatCGrid, CurvilinearCGrid, GridLocator, CrocoGrid,
                             GriddedVelocity, CrocoVelocity, CrocoFluxVelocity, NemoFluxVelocity}

map_arrays(f, x::DEVICE_STRUCTS) =
    Base.typename(typeof(x)).wrapper(map(k -> map_arrays(f, getfield(x, k)), fieldnames(typeof(x)))...)

"""Copy of the grid with its arrays on `device`."""
device_grid(device, grid) = map_arrays(a -> device_array(device, a), grid)

# ---------------------------------------------------------------------------
# Time windows on a device

"""
    WindowView(data, times, slots, steady)

What a kernel needs of a FieldWindow: the slots `data` (nx, ny, nz,
nslots), the record `times` and the record held by each slot (`slots`, a
tuple). The host has loaded the needed records before the launch.
"""
struct WindowView{A, Tm, N}
    data :: A
    times :: Tm
    slots :: NTuple{N, Int}
    steady :: Bool
end

map_arrays(f, w::WindowView) = WindowView(f(w.data), f(w.times), w.slots, w.steady)

@inline function slot_of(slots::NTuple{N, Int}, n) where {N}
    for s in 1:N
        slots[s] == n && return s
    end
    return 0
end

# Same weights as time_weights(::FieldWindow, t). A record that is not
# loaded (impossible after ensure_window!, which the host calls before
# every launch) gives a NaN weight instead of an error, which a kernel
# cannot raise: the particle then gets a non-finite position and is lost.
@inline function time_weights(w::WindowView, t)
    w.steady && return 1, 1, 0.0
    n = record_interval(w.times, t)
    s0, s1 = slot_of(w.slots, n), slot_of(w.slots, n + 1)
    (s0 == 0 || s1 == 0) && return 1, 1, NaN
    @inbounds a = (t - w.times[n]) / (w.times[n+1] - w.times[n])
    return s0, s1, clamp(a, 0.0, 1.0)
end

"""
    attach_device!(window, device)

Give the window a mirror of its slots and record times on `device` (once);
slots loaded later are copied to it as they are loaded.
"""
function attach_device!(w::FieldWindow, device)
    w.mirror !== nothing && w.mirror.device == device && return w
    w.mirror = (device = device, data = device_array(device, w.data), times = device_array(device, w.times))
    return w
end

attach_device!(x, device) = (foreach(w -> attach_device!(w, device), windows(x)); x)

function update_mirror!(w::FieldWindow, slot)
    w.mirror === nothing && return w
    copy_slot!(w.mirror.device, w.mirror.data, w.data, slot)
    return w
end

"""WindowView of the device mirror of `w` (the slots as currently loaded)."""
kernel_view(w::FieldWindow) =
    WindowView(w.mirror.data, w.mirror.times, Tuple(w.slot_record), is_steady(w))

"""Velocity for kernels: device grid and WindowView's of the windows."""
kernel_velocity(v::GriddedVelocity, grid) =
    GriddedVelocity(grid, kernel_view(v.u), kernel_view(v.v), kernel_view(v.w), v.scheme)
kernel_velocity(v::CrocoVelocity, grid) =
    CrocoVelocity(grid, kernel_view(v.u), kernel_view(v.v), kernel_view(v.w), kernel_view(v.zeta), v.scheme)
kernel_velocity(v::CrocoFluxVelocity, grid) =
    CrocoFluxVelocity(grid, kernel_view(v.u), kernel_view(v.v), kernel_view(v.w), kernel_view(v.volume),
                      kernel_view(v.zeta))
kernel_velocity(v::NemoFluxVelocity, grid) =
    NemoFluxVelocity(grid, kernel_view(v.u), kernel_view(v.v), kernel_view(v.w), kernel_view(v.volume),
                     kernel_view(v.zw), kernel_view(v.nwet))
kernel_velocity(v::AnalyticVelocity, grid) = v

# ---------------------------------------------------------------------------
# Particles on a device

const PARTICLE_FIELDS = (:id, :lon, :lat, :depth, :x, :y, :zs, :release_time, :status, :time_lost)
# Fields changed by the advection (copied back to the CPU).
const PARTICLE_STATE = (:lon, :lat, :depth, :x, :y, :zs, :status, :time_lost)

"""Named tuple of the particle arrays on `device`."""
device_particles(device, p::Particles) =
    NamedTuple{PARTICLE_FIELDS}(map(k -> device_array(device, getfield(p, k)), PARTICLE_FIELDS))

"""Copy the state of the device particles `dp` into `p` (all, or the contiguous `range`)."""
function copy_to_host!(p::Particles, dp)
    for k in PARTICLE_STATE
        copyto!(getfield(p, k), getfield(dp, k))
    end
    return p
end

function copy_to_host!(p::Particles, dp, range::AbstractUnitRange)
    isempty(range) && return p
    for k in PARTICLE_STATE
        copyto!(getfield(p, k), first(range), getfield(dp, k), first(range), length(range))
    end
    return p
end

# ---------------------------------------------------------------------------
# Selecting a device by name ([compute] device of `enoch advect`)

const DEVICE_NAMES = ("cpu", "serial", "cuda", "amdgpu", "ka_cpu")

# Packages of each KernelAbstractions device (ext/EnochKernelAbstractionsExt.jl
# loads with KernelAbstractions and Adapt; ext/EnochCUDAExt.jl and
# ext/EnochAMDGPUExt.jl also need CUDA or AMDGPU). "ka_cpu": the same kernels
# on the CPU backend of KernelAbstractions (tests the kernels without a GPU).
const GPU_PACKAGES = Dict("cuda" => (:CUDA, :KernelAbstractions, :Adapt),
                          "amdgpu" => (:AMDGPU, :KernelAbstractions, :Adapt),
                          "ka_cpu" => (:KernelAbstractions, :Adapt))

"""
    gpu_device(::Val{name})

Device object of a GPU (methods defined by the GPU extensions).
"""
gpu_device(::Val{name}) where {name} =
    throw(ArgumentError("GPU device '$name' is not available: its extension is not loaded"))

"""
    device_from_name(name) -> device or nothing

`"cpu"`: nothing (threaded CPU code); `"serial"`: SerialDevice();
`"cuda"`, `"amdgpu"`, `"ka_cpu"`: loads the GPU package with
KernelAbstractions and Adapt (they must be installed in the active
environment, see docs/src/gpu.md) and returns the device. Code using the returned
device must be called with `Base.invokelatest` (the extension was just
loaded).
"""
function device_from_name(name)
    name == "cpu" && return nothing
    name == "serial" && return SerialDevice()
    haskey(GPU_PACKAGES, name) ||
        throw(ArgumentError("unknown device '$name' (available: $(join(DEVICE_NAMES, ", ")))"))
    for pkg in GPU_PACKAGES[name]
        try
            Base.require(Main, pkg)
        catch e
            throw(ArgumentError("device \"$name\" needs the package $pkg in the active Julia " *
                                "environment (see docs/src/gpu.md): $(sprint(showerror, e))"))
        end
    end
    return Base.invokelatest(gpu_device, Val(Symbol(name)))
end
