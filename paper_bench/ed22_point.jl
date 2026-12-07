include("ed_pending.jl")

function point_rho(B)
    n=size(B,1);v=ones(n)
    for _=1:120
        w=up.(B)*v
        maximum(w)==0 && return (0.,0.)
        v=max.(1.e-100,w./maximum(w))
    end
    cw=[sum(B[i,j]*R(v[j]) for j=1:n)/R(v[i]) for i=1:n]
    minimum(down.(cw)),maximum(up.(cw))
end
function audit22()
    S,x,m=edsystem("seed4-m5"); points=fixedpoints(S,x,"seed4-m5")[22:23]
    a,b=CH._prepare_certified_trace_nodes(S,points;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    p=herm(a,b);T=PR([C(a.t),C(b.t-a.t)])
    A=[PR([a.A[i,j],b.A[i,j]-a.A[i,j]]) for i=1:4,j=1:4]
    mid=C(1//2); mx=[evaluate(q,mid) for q in p]
    invmid=CH.compute_preconditioner(S,mx,evaluate(T,mid))
    Q=[A[i,j]+4V*(1-V)*(invmid[i,j]-evaluate(A[i,j],mid)) for i=1:4,j=1:4]
    fl=vec(maximum(bounds(p,a,b);dims=2))
    for (name,mat) in (("linear",A),("quadratic",Q))
        f=edexpand(p,T,mat,S,m)
        for j=0:8
            B=[abs(evaluate(q,C(j//8))) for q in f.D]
            println("POINT ",name," ",j,"/8 rho=",point_rho(B)," xy=",point_rho(B[1:2,1:2]))
        end
        if name=="quadratic"
            y=[R(controls(q,:fast,:abs)) for q in f.AF]
            d=[R(controls(q,:fast,:abs)) for q in f.D]
            M=signed_model(f,(y,d,nothing,nothing))
            h=chooser(M,fl)
            println("QUADRATIC whole_rho=",point_rho(d)," certified=",h.ok," q=",h.q," r=",h.r," endpoints=",fl)
            if !h.ok
                diagnostic(M,fl)
            else
                report("quadratic",M,h.r,1.,fl)
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    audit22()
end
