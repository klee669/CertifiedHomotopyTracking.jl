include("ed22_point.jl")

function make_degree(S,p,T,a,b,deg)
    n=length(p)
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:n,j=1:n]
    at(v)=CH.compute_preconditioner(S,[evaluate(q,v) for q in p],evaluate(T,v))
    mid=C(1//2); imid=at(mid)
    Q=[A[i,j]+4V*(1-V)*(imid[i,j]-evaluate(A[i,j],mid)) for i=1:n,j=1:n]
    deg==2 && return Q
    s=C(1//4); ins=at(s); g=V*(1-V)*(V-C(1//2)); L=g*inv(evaluate(g,s))
    [Q[i,j]+L*(ins[i,j]-evaluate(Q[i,j],s)) for i=1:n,j=1:n]
end

function edge_degree(S,m,a,b,deg)
    tic=time_ns()
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    fl=vec(maximum(bounds(p,a,b);dims=2));s=time_ns()
    A=make_degree(S,p,T,a,b,deg);t=time_ns()
    f=edexpand(p,T,A,S,m)
    y=[R(controls(q,:fast,:abs)) for q in f.AF]
    d=[R(controls(q,:fast,:abs)) for q in f.D]
    M=signed_model(f,(y,d,nothing,nothing));v=time_ns()
    h=chooser(M,fl)
    @assert !h.ok || (h.q<1 && all(h.r.>fl))
    stop=time_ns()
    (;ok=h.ok,q=h.q,r=h.r,ms=(stop-tic)*1e-6,ams=(t-s)*1e-6,coeff=(v-t)*1e-6,search=(stop-v)*1e-6,d)
end

function paired()
    S,x,m=edsystem("seed4-m5");pts=fixedpoints(S,x,"seed4-m5")
    nodes()=CH._prepare_certified_trace_nodes(S,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    ns=nodes();@assert length(ns)==40
    for deg=2:3;edge_degree(S,m,ns[22],ns[23],deg);end
    open("results/per-edge.csv","w") do io
        println(io,"rep,degree,edge,ok,wall_ms,A_ms,coeff_ms,search_ms,q")
        for rep=1:8,deg in (isodd(rep) ? (2,3) : (3,2))
            GC.gc();s=time_ns();ns=nodes();t=time_ns()
            hits=[edge_degree(S,m,ns[i],ns[i+1],deg) for i=1:39]
            stop=time_ns()
            for (i,h) in enumerate(hits)
                println(io,join((rep,deg,i,h.ok,h.ms,h.ams,h.coeff,h.search,h.q),","))
                rep==1 && println("WITNESS ",deg," ",i," ",h.q," ",join(h.r,","))
            end
            bits=[h.ok for h in hits]
            println("PATH ",rep," ",deg," ",(stop-s)*1e-9," ",(t-s)*1e-9," ",count(bits)," ",count(bits[1:end-1].&bits[2:end])," fail=",join(findall(!,bits),","))
            if rep==1 && !all(bits)
                i=findfirst(!,bits);println("FIRST ",deg," ",i," linear=",point_rho(hits[i].d))
            end
            flush(io);flush(stdout)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    paired()
end
