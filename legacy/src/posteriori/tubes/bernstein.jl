# Scratch for one candidate, never shared with the plan or a returned bound.
struct _BernsteinWork
    scaled::Nemo.AcbPolyRingElem
    product::Nemo.AcbPolyRingElem
    a::AcbFieldElem
    b::AcbFieldElem
    magnitude::ArbFieldElem
end

function _BernsteinWork(plan)
    sys = plan.input.system
    return _BernsteinWork(plan.ring(), plan.ring(), sys.CC(), sys.CC(), sys.RR())
end

_tube_up(x) = Float64(x, RoundUp)
_tube_down(x) = Float64(x, RoundDown)

function _tube_coeff!(out, f, k)
    ccall((:acb_poly_get_coeff_acb, Nemo.libflint), Cvoid,
          (Ref{AcbFieldElem}, Ref{Nemo.AcbPolyRingElem}, Int), out, f, k)
end

# Algorithm 5. For f(v) = sum a_j v^j, the i-th control point is
# i!/n! times [v^i] (sum a_j (n-j)! v^j) exp(v).
function _bernstein_upper(plan, f, work)
    R = plan.input.system.RR
    n = Nemo.degree(f)
    n <= 0 && return R(_tube_up(abs(Nemo.coeff(f, 0))))
    prec = precision(R)
    Nemo.zero!(work.scaled)
    for j in 0:n
        _tube_coeff!(work.a, f, j)
        Nemo.mul!(work.b, work.a, plan.factorials[n-j+1])
        Nemo.setcoeff!(work.scaled, j, work.b)
    end
    ccall((:acb_poly_mullow, Nemo.libflint), Cvoid,
          (Ref{Nemo.AcbPolyRingElem}, Ref{Nemo.AcbPolyRingElem}, Ref{Nemo.AcbPolyRingElem}, Int, Int),
          work.product, work.scaled, plan.exponential, n+1, prec)
    upper = 0.0
    for i in 0:n
        _tube_coeff!(work.a, work.product, i)
        Nemo.mul!(work.b, work.a, plan.factorials[i+1])
        Nemo.mul!(work.a, work.b, plan.inverse_factorials[n+1])
        ccall((:acb_abs, Nemo.libflint), Cvoid,
              (Ref{ArbFieldElem}, Ref{AcbFieldElem}, Int), work.magnitude, work.a, prec)
        upper = max(upper, _tube_up(work.magnitude))
    end
    return R(upper)
end
