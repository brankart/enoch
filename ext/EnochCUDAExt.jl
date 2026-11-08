# NVIDIA GPUs (CUDA.jl), e.g. V100 on Jean-Zay. Kernels: ext/EnochKernelAbstractionsExt.jl.
module EnochCUDAExt

using Enoch
using CUDA

function Enoch.gpu_device(::Val{:cuda})
    CUDA.functional() ||
        throw(ArgumentError("device \"cuda\": no usable NVIDIA GPU or driver (CUDA.functional() is false)"))
    ka = Base.get_extension(Enoch, :EnochKernelAbstractionsExt)
    return ka.KADevice(CUDA.CUDABackend())
end

end # module
