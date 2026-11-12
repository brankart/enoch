# Sub-grid diffusion as a random walk (Itô stochastic differential equation):
#
#   dX_h = u_h dt + √(2 Kh) dW_h                     horizontal [m]
#   dz   = (−w + ∂Kv/∂z) dt + √(2 Kv) dW_z           vertical [m], depth down
#
# with Kh, Kv [m² s⁻¹] and independent Wiener processes W. The drift ∂Kv/∂z
# (Visser 1997, Mar. Ecol. Prog. Ser. 158, 275–281) keeps an initially
# uniform ("well-mixed") distribution uniform when Kv varies; it is zero for
# constant Kv. (Depth z increases downward, so ∂Kv/∂z is taken with respect
# to depth: the drift is towards larger Kv.)
#
# Numerical scheme (operator splitting): after the deterministic step of
# length |Δt| (time stepper of the advection), the increments
#   ΔE = √(2 Kh |Δt|) ξ₁ (east),  ΔN = √(2 Kh |Δt|) ξ₂ (north),
#   Δz = √(2 Kv |Δt|) ξ₃ + ∂Kv/∂z |Δt|,           ξᵢ ~ N(0, 1),
# are added, with Kh, Kv evaluated at the position after the deterministic
# step. ΔE, ΔN (along the grid directions i, j) are converted to the grid
# state coordinates (horizontal_step): on a lon-lat grid
#   Δλ = (180/π) ΔE / (R cos φ),  Δφ = (180/π) ΔN / R;
# on a curvilinear grid Δi = ΔE / e1t, Δj = ΔN / e2t (orthogonal grid).
# For constant K the increments are exact in distribution; the splitting
# error with the advection is O(Δt). Backward in time, the same random walk
# is used (|Δt|): for constant K the backward diffusion has the same law.
# Boundary behaviour is applied after the random increment (see
# boundaries.jl); with Kv > 0, "reflect" at the surface preserves a
# well-mixed distribution, "clamp" does not (particles accumulate at z = 0).
#
# Diffusivity providers implement `diffusivity_at(d, lon, lat, depth, t)`
# returning (Kh, Kv, ∂Kv/∂z) (constant diffusivities). Kv read from model
# files, with sub-steps and a well-mixed treatment of strongly mixed layers:
# src/Advection/model_diffusivity.jl (its own `diffuse` method).

struct ConstantDiffusivity
    kh_m2_s :: Float64
    kv_m2_s :: Float64
end

@inline diffusivity_at(d::ConstantDiffusivity, lon, lat, depth, t) = (d.kh_m2_s, d.kv_m2_s, 0.0)

"""
    RandomWalk(diffusivity, key)

Sub-grid diffusion with random numbers from the stream `key` (see
`noise_key`).
"""
struct RandomWalk{D}
    diffusivity :: D
    key :: UInt64
end

"""
    RandomWalk(; kh_m2_s = 0, kv_m2_s = 0, seed = 1, member = 0, label = "")
"""
function RandomWalk(; kh_m2_s = 0.0, kv_m2_s = 0.0, seed = 1, member = 0, label = "")
    kh_m2_s >= 0 && kv_m2_s >= 0 || throw(ArgumentError("diffusivities must be ≥ 0"))
    return RandomWalk(ConstantDiffusivity(kh_m2_s, kv_m2_s), noise_key(seed, member, label))
end

uses_vertical_diffusion(rw::RandomWalk{ConstantDiffusivity}) = rw.diffusivity.kv_m2_s > 0
uses_vertical_diffusion(::Nothing) = false

# Time windows of the diffusivity (model Kv, src/Advection/model_diffusivity.jl).
windows(::Nothing) = ()
windows(::ConstantDiffusivity) = ()
windows(rw::RandomWalk) = windows(rw.diffusivity)
ensure_window!(::Nothing, ta, tb) = nothing
ensure_window!(rw::RandomWalk, ta, tb) = (foreach(w -> ensure_window!(w, ta, tb), windows(rw)); rw)

"""
    diffuse(rw, grid, x, id, step, t, dt) -> x

Random increment of the state x = (x, y, depth) of particle `id` at time
step `step` (index of the step ending at time t).
"""
@inline diffuse(::Nothing, grid, x, id, step, t, dt) = x

@inline function diffuse(rw::RandomWalk, grid, x, id, step, t, dt)
    kh, kv, dkv = diffusivity_at(rw.diffusivity, x[1], x[2], x[3], t)
    h = abs(dt)
    ξ1, ξ2 = normal_pair(rw.key, id, step, 0)
    ξ3, _ = normal_pair(rw.key, id, step, 1)
    sh = sqrt(2 * kh * h)
    xn, yn = horizontal_step(grid, x[1], x[2], sh * ξ1, sh * ξ2)
    dz = sqrt(2 * kv * h) * ξ3 + dkv * h
    return (xn, yn, x[3] + dz)
end
