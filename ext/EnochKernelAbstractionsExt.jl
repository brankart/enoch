# Devices running the particle kernels with KernelAbstractions.jl (GPU
# backends from ext/EnochCUDAExt.jl and ext/EnochAMDGPUExt.jl, or the CPU
# backend of KernelAbstractions). Implements the device interface of
# src/Architectures/devices.jl.
module EnochKernelAbstractionsExt

using Enoch
using KernelAbstractions
import Adapt

"""
    KADevice(backend; workgroup = 256)

Device running the kernels on the KernelAbstractions `backend`
(CUDABackend(), ROCBackend(), CPU()), with `workgroup` particles per
work group.
"""
struct KADevice{B}
    backend :: B
    workgroup :: Int
end

KADevice(backend; workgroup = 256) = KADevice(backend, workgroup)

function Enoch.device_array(d::KADevice, a::AbstractArray)
    x = KernelAbstractions.allocate(d.backend, eltype(a), size(a))
    copyto!(x, a)
    return x
end

# One work item per particle: f(i, args...) (see Enoch.launch!).
@kernel function particle_kernel!(f, n, args)
    i = @index(Global, Linear)
    if i <= n
        f(i, args...)
    end
end

function Enoch.launch!(d::KADevice, f, n, args...)
    n == 0 && return nothing
    particle_kernel!(d.backend, d.workgroup)(f, n, args; ndrange = n)
    return nothing
end

Enoch.synchronize(d::KADevice) = KernelAbstractions.synchronize(d.backend)

# Kernel arguments: the backend converts the arrays held by EnOCH structures
# (e.g. CuArray -> CuDeviceArray) through Adapt.
Adapt.adapt_structure(to, x::Enoch.DEVICE_STRUCTS) = Enoch.map_arrays(a -> Adapt.adapt(to, a), x)
Adapt.adapt_structure(to, x::Enoch.WindowView) = Enoch.map_arrays(a -> Adapt.adapt(to, a), x)
Adapt.adapt_structure(to, x::Enoch.DIFFUSION_STRUCTS) = Enoch.map_arrays(a -> Adapt.adapt(to, a), x)

Enoch.gpu_device(::Val{:ka_cpu}) = KADevice(KernelAbstractions.CPU())

end # module
