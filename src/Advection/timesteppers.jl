# Explicit time steppers for dx/dt = f(x, t), x = (λ, φ, z).
# `dt` is signed: negative for backward-in-time advection.
#
#   euler: x₁ = x₀ + dt f(x₀, t)                                  (order 1)
#   rk2:   midpoint rule                                          (order 2)
#          k₁ = f(x₀, t), k₂ = f(x₀ + dt/2 k₁, t + dt/2), x₁ = x₀ + dt k₂
#   rk4:   classical 4th-order Runge-Kutta                        (order 4)
#
# To add a time stepper: add its name to TIMESTEPPERS and a method
# `advance(::Val{:name}, f, x, t, dt)`.

const TIMESTEPPERS = ("euler", "rk2", "rk4")

@inline axpy(a, k, x) = (x[1] + a * k[1], x[2] + a * k[2], x[3] + a * k[3])

@inline advance(::Val{:euler}, f, x, t, dt) = axpy(dt, f(x, t), x)

@inline function advance(::Val{:rk2}, f, x, t, dt)
    k1 = f(x, t)
    k2 = f(axpy(dt / 2, k1, x), t + dt / 2)
    return axpy(dt, k2, x)
end

@inline function advance(::Val{:rk4}, f, x, t, dt)
    k1 = f(x, t)
    k2 = f(axpy(dt / 2, k1, x), t + dt / 2)
    k3 = f(axpy(dt / 2, k2, x), t + dt / 2)
    k4 = f(axpy(dt, k3, x), t + dt)
    k = ntuple(i -> (k1[i] + 2k2[i] + 2k3[i] + k4[i]) / 6, 3)
    return axpy(dt, k, x)
end
