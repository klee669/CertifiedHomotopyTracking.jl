# Both predictor samples and node Newton steps may have a singular Jacobian.
# Failure to find a numerical inverse is a rejection, not a programming error.
function _tube_inverse(J, C)
    n = _assert_square_matrix(J, "path preconditioner")
    ok, M = Nemo.is_invertible_with_inverse(Nemo.matrix(C, _as_acb_matrix(C, J, n)))
    ok || return nothing
    return [M[i,j] for i in 1:n, j in 1:n]
end

function _point_inverse(sys, x, t)
    time = t isa AcbFieldElem ? get_mid(t) : sys.CC(t)
    A = _tube_inverse(evaluate_Jac(sys, get_mid_vec(x), time), sys.CC)
    return isnothing(A) ? nothing : get_mid.(A)
end

function _direct_refine(sys,center,t,r,previous,unit)
    x=copy(center); cc=sys.CC
    A = _point_inverse(sys,x,t)
    isnothing(A) && return nothing
    for _ in 1:2
        x=get_mid.(x-A*evaluate_H(sys,x,t))
    end
    A = _point_inverse(sys,x,t)
    isnothing(A) && return nothing
    f=evaluate_H(sys,x,t)
    y=norm_inf(A*f)
    for _ in 1:60
        # A is a point matrix; a strict operator bound also proves nonsingularity.
        ok,k=krawczyk_test(sys,x,t,r,A,f;rho=0.25)
        if ok && sys.RR(y)*7 < sys.RR(r)/4
            if !isnothing(previous)
                face,oldr,rootbox=previous
                # Either the old root is in the new uniqueness box, or the new
                # root is in every possible old endpoint fiber.
                norm_inf(rootbox-x) <= r ||
                    norm_inf((x .+ unit*cc(r))-face) <= oldr ||
                    sys.RR(norm_inf(x-face)) + sys.RR(r)*sys.RR(k) < sys.RR(oldr) ||
                    return nothing
            end
            return (;x,A,r)
        end
        sys.RR(y)*7 >= sys.RR(r)/4 && return nothing
        r*=0.5
    end
    nothing
end
