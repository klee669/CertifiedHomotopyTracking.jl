using CertifiedHomotopyTracking, LinearAlgebra, Statistics, SHA
const CHT=CertifiedHomotopyTracking
const cc=AcbField(256)
BLAS.set_num_threads(1)
include("kernels.jl")
function setup(tag)
    input=joinpath(@__DIR__,"inputs",tag*".json")
    vals=map(readlines(`python3 $(joinpath(@__DIR__,"fixture.py")) $input`)) do s
        q=parse.(Rational{BigInt},split(s))
        [cc(q[i],q[i+1]) for i=1:2:length(q)]
    end
    p,q,start=vals
    comp=nothing
    if startswith(tag,"seed")
        m=parse(Int,split(tag,"-m")[2])
        @variables x y z l a b d
        g=x^2+y^2
        F=[2*(x-a)-2m*l*g^(m-1)*x,2*(y-b)-2m*l*g^(m-1)*y,2*(z-d)+4l*z^3,z^4-g^m]
        S=make_edge_system(compile_edge_homotopy(F,[x,y,z,l],[a,b,d]),p,q)
        comp=jac_only(compile_seed4_shear(m),true,nothing)
    elseif startswith(tag,"wilkinson")
        @variables x a
        S=make_edge_system(compile_edge_homotopy([prod(x-i for i=1:20)+a*x^19],[x],[a]),p,q)
    else
        dir=joinpath(dirname(Base.active_project()),"examples","27_lines_on_symmetric_surface")
        src=read(joinpath(dir,"27_lines_symmetric.jl"),String)
        src=replace(src[first(findfirst("@variables",src)):first(findfirst("# 2. Local Helper",src))-1],
            "include(\"27_lines_sol_list.txt\")"=>"")
        Base.include_string(Main,src)
        S=Base.invokelatest(()->make_edge_system(compile_edge_homotopy(Main.f,Main.x_vars,Main.p_vars),p,q))
    end
    proto=isnothing(comp) ? S : make_edge_system(comp,[p;cc(0)],[q;cc(0)])
    pol=CHT._weighted_secant_policy(proto;cubic=true)
    (;S,start,comp,pol)
end
nodes(S,p)=CHT._prepare_certified_trace_nodes(S,p;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
function certify(P,pts,nt)
    orig=nodes(P.S,pts)
    function job(i)
        if isnothing(P.comp)
            S=P.S;ns=orig[i:i+1]
        else
            S,M=shear_edge(P.S,orig[i:i+1],P.comp;verbose=false)
            ns=nodes(S,[(t=o.t,x=M(o.x)) for o in pts[i:i+1]])
            all(node_link(P.S,S,o,n,M) for (o,n) in zip(orig[i:i+1],ns)) || error("edge node link failed: $i")
        end
        search(R,Y,Z,L,base,hi,rho;kw...)=CHT._positive_radius_search(R,Y,Z,L,base,hi,rho;growth=1.005)
        leaves=Tuple{typeof(ns[1].t),typeof(ns[1].t),Int,Bool}[]
        function visit(a,b,d)
            hit=CHT._secant_certificate(S,a,b,7//8,1e-12,.1,nothing;cubic=true,radius_policy=c->begin
                w=CHT._irred40_witness(c,P.pol.hessian;radius_search=search)
                isnothing(w) ? nothing : (w.r,w.bound)
            end)
            if isnothing(hit)
                for lp in CHT._local_parameter_candidates(S,a,b)
                    lp.name===:t && continue
                    hit=CHT._irred40_switch(S,a,b,lp,P.pol;rho=7//8,tube_radius_floor=1e-12,max_radius=.1,
                        residual_pieces=8,holomorphic_spatial=true,radius_search=search)
                    !isnothing(hit) && break
                end
            end
            if isnothing(hit) && d<8
                m=CHT._local_parameter_midpoint_point(S,a,b;midpoint_policy=:secant_first,node_refinement_radius=1e-8,tau=.125)
                if !isnothing(m);visit(a,m,d+1);visit(m,b,d+1);return;end
            end
            push!(leaves,(a.t,b.t,d,!isnothing(hit)))
        end
        visit(ns[1],ns[2],0)
        @assert first(leaves)[1]==ns[1].t && last(leaves)[2]==ns[2].t && all(leaves[j][2]==leaves[j+1][1] for j=1:length(leaves)-1)
        leaves
    end
    n=length(pts)-1
    nt==1 ? (map(job,1:n),CHT._endpoint_enclosure_x(P.S,orig[end])) :
        (CHT._run_segment_jobs_threaded(job,n,nt),CHT._endpoint_enclosure_x(P.S,orig[end]))
end
function study(tag,P)
    hc=CHT.posteriori_hc_homotopy(CHT.prepare_posteriori_tracker(P.S))
    trace()=CHT.collect_hc_trace(hc,ComplexF64.(P.start))
    firsthc=trace();firsthc.success || error("HC failure: $(firsthc.status)")
    pts=CHT._prepare_trace_points(P.S,firsthc.trace;time_map=CHT._posteriori_default_time_map(P.S.source))
    @assert first(pts).t==0 && last(pts).t==1
    ht=median([(@elapsed begin v=trace();@assert v.trace==firsthc.trace end) for _=1:5])
    ref=nothing;ep=nothing;nt=Threads.nthreads()
    for (j,t) in enumerate((1,nt,1,nt,nt,1,1,nt))
        GC.gc();m=@timed certify(P,pts,t);r,e=m.value
        isnothing(ref) || @assert isequal(ref,r) && all(isequal.(ep,e))
        ref=r;ep=e;ok=all(z->all(last,z),r)
        println("ROW\t",join((tag,j,t,ok,length(pts),sum(z->count(last,z),r),maximum(l[3] for z in r for l in z),ht,m.time,m.bytes), '\t'));flush(stdout)
        !ok && j>=2 && break
    end
    println("ENDPOINT\t",tag,"\t",ComplexF64.(CHT.get_mid_vec(ep)));flush(stdout)
end
install_pair()
for tag in ARGS
    println("BEGIN ",tag);flush(stdout)
    try
        P=setup(tag);Base.invokelatest(study,tag,P)
    catch e
        e isa InterruptException && rethrow()
        println("ERR\t",tag,"\t",sprint(showerror,e,catch_backtrace()));flush(stdout)
    end
end
