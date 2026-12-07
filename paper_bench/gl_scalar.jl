include("degree_ab.jl")
const indir=ARGS[1]
include(joinpath(indir,"system.jl"))
include(joinpath(indir,"equation.jl"))
const roots_gl=[Core.eval(Main,Meta.parse(l)) for l in eachline(joinpath(indir,"roots.txt"))]
const at0=equation(V,0);const delta=equation(V,1)-at0
const coeffs_gl=[(coeff(at0,i),coeff(delta,i)) for i=0:length(roots_gl)]
function scalar_try(a,b,p,T,fl,g)
    line=PR([a.A[1,1],b.A[1,1]-a.A[1,1]])
    iv(s)=CH.compute_preconditioner(sys,[evaluate(p,s)],evaluate(T,s))[1,1]
    mid=C(1//2);A=line+4V*(1-V)*(iv(mid)-evaluate(line,mid))
    if g==3
        s=C(1//4);G=V*(1-V)*(V-mid);A+=G*inv(evaluate(G,s))*(iv(s)-evaluate(A,s))
    end
    pw=[PR(1)];n=length(coeffs_gl)-1
    for _=1:n;push!(pw,pw[end]*p);end
    co=[PR(x)+T*y for (x,y) in coeffs_gl]
    ck(k)=A*sum(binomial(big(j),k)*co[j+1]*pw[j-k+1] for j=k:n)
    y=controls(ck(0),:fast,:abs);d=controls(PR(1)-ck(1),:fast,:abs);k2=controls(ck(2),:fast,:abs)
    if g==3 && (d>=1 || R(4)*R(y)*R(k2)>=(1-R(d))^2)
        return false
    end
    k=[k2;[controls(ck(i),:fast,:abs) for i=3:n]]
    for target in (.999,prevfloat(1.))
        r=1.0001*fl
        for j=1:600
            z=y+r*(d+r*evalpoly(r,k))
            if z/r<=target*(1+1e-10)
                rr=R(r);acc=R(0)
                for c in Iterators.reverse(k);acc=acc*rr+R(c);end
                r>fl && R(y)+rr*(R(d)+rr*acc)<rr && return true
                break
            end
            r=max(r,z/target);(!isfinite(r)||r>1000) && break
        end
    end
    false
end
function glpath(x)
    tic=time_ns()
    hc=CH.posteriori_hc_homotopy(CH.prepare_posteriori_tracker(sys))
    x0=CH._refine_start_for_hc_trace(sys,x,0;radius=1e-8,tau=.125)
    tr=CH.collect_hc_trace(hc,ComplexF64.(x0));@assert tr.success
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    ns=CH._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    @assert first(ns).t==0 && last(ns).t==1
    leaves=Tuple[];splits=0;cubics=0
    function visit(a,b,depth)
        p=only(herm(a,b));T=PR([C(a.t),C(b.t-a.t)])
        fl=max(linkfloor([p],a,0,true),linkfloor([p],b,1,true))
        ok=scalar_try(a,b,p,T,fl,2)
        if !ok
            cubics+=1;ok=scalar_try(a,b,p,T,fl,3)
        end
        if !ok && depth<8
            m=CH._certify_trace_node(sys,(t=(a.t+b.t)/2,x=[evaluate(p,C(1//2))]);node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
            if !isnothing(m);splits+=1;visit(a,m,depth+1);visit(m,b,depth+1);return;end
        end
        push!(leaves,(a,b,ok))
    end
    for (a,b) in zip(ns,ns[2:end]);visit(a,b,0);end
    @assert all(leaves[i][2]===leaves[i+1][1] for i=1:length(leaves)-1)
    ep=ComplexF64(last(ns).x[1]);((time_ns()-tic)*1e-9,all(last,leaves),count(last,leaves),length(pts)-1,splits,cubics,real(ep),imag(ep))
end
glpath(first(roots_gl))
for rep=1:5
    GC.gc()
    for (i,x) in enumerate(roots_gl)
        println("CHT ",rep," ",i," ",join(glpath(x)," "));flush(stdout)
    end
end
