include("degree_ab.jl")

function approx_witness(M,fl)
    y,d,bs,k=M;F=(up.(y),up.(d),bs,up.(k))
    r=1.001 .*fl; a,b,c=parts(F...,r);hi=maximum((a+b+c)./r)*1.01;lo=0.
    for _=1:43
        t=(lo+hi)/2;v=fp(F...,fl,t)
        if isnothing(v);lo=t;else;hi=t;r=v;end
    end
    r
end
function quick_screen(M,fl)
    h=chooser(M,fl)
    h.ok && return :undecided
    impossible(M,fl,1.) ? :excluded : :undecided
end
function run_case(S,m,a,b,i,g,detail)
    tic=time_ns()
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)]);fl=vec(maximum(bounds(p,a,b);dims=2))
    A=make_degree(S,p,T,a,b,g);f=edexpand(p,T,A,S,m)
    y=[R(controls(q,:fast,:abs)) for q in f.AF];d=[R(controls(q,:fast,:abs)) for q in f.D]
    s=time_ns()
    small=signed_model(f,(y,d,nothing,nothing);maxord=2)
    pre=quick_screen(small,fl);t=time_ns()
    full=signed_model(f,(y,d,nothing,nothing));h=chooser(full,fl);z=time_ns()
    if detail
        ids=Int[findfirst(==(b),full[3]) for b in small[3]]
        @assert up.(small[4])==up.(full[4][:,ids])
        println("CASE ",i," ",g," rho=",point_rho(d)," Y=",up.(y)," small=",pre," full=",h.ok)
        # Retained coefficients are identical majorants, not lower estimates of actual errors.
        @assert !(pre==:excluded && h.ok)
        println("QUADRAD ",i," ",g);report("quad",small,approx_witness(small,fl),1.,fl)
        println("FULLRAD ",i," ",g);r=approx_witness(full,fl);report("full",full,r,1.,fl)
        h.ok || println("FULL_IMPOSSIBLE ",i," ",g," ",impossible(full,fl,1.))
    end
    println("TIME ",i," ",g," ",(s-tic)*1e-6," ",(t-s)*1e-6," ",(z-t)*1e-6)
    full,fl
end
function only_two()
    S,x,m=edsystem("seed4-m5");ns=CH._prepare_certified_trace_nodes(S,fixedpoints(S,x,"seed4-m5")[25:27];node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    for i=25:26
        a,b=ns[i-24:i-23]
        L,fl=run_case(S,m,a,b,i,2,true);H,_=run_case(S,m,a,b,i,3,true)
        for (label,M) in (("onlyD",(L[1],H[2],L[3],L[4])),("onlyY",(H[1],L[2],L[3],L[4])),("onlyK",(L[1],L[2],L[3],H[4])))
            println("SWAP ",i," ",label," ",chooser(M,fl).ok)
        end
    end
    for rep=1:6,i=25:26,g in (isodd(rep) ? (2,3) : (3,2))
        GC.gc();run_case(S,m,ns[i-24],ns[i-23],i,g,false)
    end
end
only_two()
