# Find a real or complex zero by secant iteration, checking both step and residual.
function secant(f, x, y; xtol, ftol, maxiter=20)
    dx, dy = f(x), f(y)
    iszero(dx) && return x
    for _ in 1:maxiter
        iszero(dy) && return y
        dx == dy && error("zero secant slope")
        z = y - dy*(y-x)/(dy-dx)
        dz = f(z)
        abs(z-y) < xtol && abs(dz) < ftol && return z
        x, y, dx, dy = y, z, dy, dz
    end
    error("secant iteration did not converge")
end
