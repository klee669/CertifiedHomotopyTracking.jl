include("stages101.jl")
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
function runbern()
    vs=loadfrozen();P=plan();mkpath("results")
    @assert all(vs[i].nodes[end].t==vs[i+1].nodes[1].t &&
       vs[i].nodes[end].r==vs[i+1].nodes[1].r &&
       all(isequal.(vs[i].nodes[end].x,vs[i+1].nodes[1].x)) for i=1:6)
    ref=[parse(Float64,split(l,'\t')[3]) for l in readlines("archive/101-tubes.tsv")[2:end]]
    hh=[first(cachedshift(v.p,v.T,P)) for v in vs]
    stage(alt)=map(h->alt ? mh1(h) : mh0(h),hh)
    complete(alt)=map(vs) do v
        h,pow=cachedshift(v.p,v.T,P)
        rest(v,h,pow,alt ? mh1(h) : mh0(h))
    end
    z=complete(false);u=complete(true);@assert first.(z)==ref
    a=stage(false);b=stage(true)
    open("results/bounds.tsv","w") do f
        println(f,"tube\tcount\tequal\tbase\tnew\tfallback")
        for i in eachindex(z)
            @assert keys(a[i])==keys(b[i])
            println(f,join((i,length(a[i]),count(k->isequal(a[i][k],b[i][k]),keys(a[i])),z[i][1],u[i]...),'\t'))
        end
    end
    open("results/times.tsv","w") do f
        println(f,"scope\tround\talt\tsec\tbytes")
        for (scope,func) in (("full",complete),("bern",stage)), rep=1:10, alt in (isodd(rep) ? (false,true) : (true,false))
            GC.gc();m=@timed func(alt)
            if scope=="full";@assert m.value==(alt ? u : z);end
            println(f,join((scope,rep,alt,m.time,m.bytes),'\t'));flush(f)
        end
    end
end
runbern()
