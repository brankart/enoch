# AMD GPUs (AMDGPU.jl, ROCm), e.g. MI250X on Adastra. Kernels: ext/EnochKernelAbstractionsExt.jl.
module EnochAMDGPUExt

using Enoch
using AMDGPU

function Enoch.gpu_device(::Val{:amdgpu})
    AMDGPU.functional() ||
        throw(ArgumentError("device \"amdgpu\": no usable AMD GPU or ROCm installation (AMDGPU.functional() is false)"))
    ka = Base.get_extension(Enoch, :EnochKernelAbstractionsExt)
    return ka.KADevice(AMDGPU.ROCBackend())
end

end # module
