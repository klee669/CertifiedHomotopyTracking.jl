@inline function storeterm!(dest,p,c,a,first)
    if first
        Nemo.mul!(dest,c,a)
    else
        Nemo.mul!(p,c,a)
        Nemo.add!(dest,dest,p)
    end
end

@inline function dotterm!(m,p,v::Tail4,a,first,z)
    for l=1:5
        storeterm!(m[l],p,v.c[l],a,first)
    end
end

@inline function dotterm!(m,p,v,a,first,z)
    # Scalar entries use the same scalar product as the reference dot product.
    prod=v*a
    for l=1:5
        val=l==1 ? prod : z
        if first
            ccall((:acb_set,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem}),m[l],val)
        else
            Nemo.add!(m[l],m[l],val)
        end
    end
end

function row_defect(j,A,B,cc,d)
    n=size(A,1)
    make()=ntuple(_->cc(0),5)
    m=make(); p=cc(0); z=cc(0); one_cc=cc(1)
    rows=Vector{Tail4}(undef,n)
    for i=1:n
        out=make()
        for k=1:n
            for b=1:n
                dotterm!(m,p,j[b,k],A[i,b],b==1,z)
            end
            for l=1:5
                Nemo.sub!(m[l],m[l],i==k && l==1 ? one_cc : z)
                storeterm!(out[l],p,m[l],B,k==1)
            end
        end
        rows[i]=Tail4(out,d)
    end
    rows
end

# Keep the common time variable through preconditioning. When trying a
# shorter step restrict only the polynomial, never discard its interval tail.
function _validate_direct_step(sys, X, T, A, r, B, h, steps, rational)
    cc, rr = sys.CC, sys.RR
    domain = _tm_real_interval(cc, h)
    jet(q) = Tail4((q.c0, q.c1, q.c2, q.c3, cc(0)), domain)
    x, t = jet.(X), jet(T)
    n = length(x)
    f = evaluate_H(sys, x, t)
    tube = x .+ B*r
    # Differentiation can cancel a pole. Check the original expression too.
    rational && evaluate_H(sys, tube, t)
    J = evaluate_Jac(sys, tube, t)
    Y = [reduce(+, (f[b]*(A[i,b]/r) for b in 1:n)) for i in 1:n]
    K = Y + row_defect(J, A, B, cc, domain)
    for (trial, step) in enumerate(steps)
        u = _tm_real_interval(cc, rr(step))
        k = norm_inf(_tail_value.(K, Ref(u)))
        if k < 0.875
            face = [arb_range(q, cc(step)) for q in X]
            return (; step, face, rootbox=face .+ B*(cc(k)*r), k, trial, X)
        end
    end
    return nothing
end
