plan()=[(row,i,b,k,a-i,c*binomial(a,i)) for (row,k,(a,b),c) in terms36 for i=0:a]
function cachedshift(p,T,plan)
    h=Dict{Tuple{Int,Int,Int},Poly}()
    xp=[p[1]^k for k=0:DEG];tp=[T*v for v in xp]
    for (row,i,b,k,j,c) in plan
        key=(row,i,b);v=(k==0 ? xp : tp)[j+1]*c
        h[key]=haskey(h,key) ? h[key]+v : v
    end
    h,[p[2]^k for k=0:DEG]
end
struct BernWork
    g::Poly
    h::Poly
    a::AcbFieldElem
    b::AcbFieldElem
    mag::ArbFieldElem
end
BernWork()=BernWork(PR(0),PR(0),C(0),C(0),R(0))
function reusefm(f,w)
    n=max(0,Nemo.degree(f));n==0 && return fm(f)
    @assert n<length(kernels)
    prec=precision(C)
    ccall((:acb_poly_zero,Nemo.libflint),Cvoid,(Ref{Poly},),w.g)
    for i=0:n
        ccall((:acb_poly_get_coeff_acb,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{Poly},Int),w.a,f,i)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.b,w.a,fact[n-i+1],prec)
        ccall((:acb_poly_set_coeff_acb,Nemo.libflint),Cvoid,(Ref{Poly},Int,Ref{AcbFieldElem}),w.g,i,w.b)
    end
    ccall((:acb_poly_mullow,Nemo.libflint),Cvoid,(Ref{Poly},Ref{Poly},Ref{Poly},Int,Int),w.h,w.g,kernels[n+1],n+1,prec)
    hi=0.0
    for i=0:n
        ccall((:acb_poly_get_coeff_acb,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{Poly},Int),w.a,w.h,i)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.b,w.a,fact[i+1],prec)
        ccall((:acb_mul,Nemo.libflint),Cvoid,(Ref{AcbFieldElem},Ref{AcbFieldElem},Ref{AcbFieldElem},Int),w.a,w.b,ifact[n+1],prec)
        ccall((:acb_abs,Nemo.libflint),Cvoid,(Ref{ArbFieldElem},Ref{AcbFieldElem},Int),w.mag,w.a,prec)
        hi=max(hi,up(w.mag))
    end
    R(hi)
end
function mh1(h)
    w=BernWork() # private to this tube; included in the timed path
    Dict(k=>reusefm(u,w) for (k,u) in h)
end
