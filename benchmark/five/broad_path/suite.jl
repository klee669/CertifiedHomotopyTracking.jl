include(joinpath(@__DIR__,"..","posteriori_prepared_cost.jl"))
using Statistics, Printf
const OUTPUT=get(ENV,"BROAD_OUTPUT",@__DIR__)
mkpath(OUTPUT)
const C=AcbField(256)
function problem(F,x,a,p,q)
    make_edge_system(compile_edge_homotopy(F,x,a),C.(p),C.(q))
end
function cert(sys,pts,p,nt,shear)
    orig=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
    job=function(i)
        if isnothing(shear)
            return (;leaves=replay_edge(sys,orig[i:i+1],p,nothing),links=(true,true))
        end
        S,M=shear_edge(sys,orig[i:i+1],shear;verbose=false)
        pair=[(;t=v.t,x=M(v.x)) for v in pts[i:i+1]]
        ns=CHT._prepare_certified_trace_nodes(S,pair;node_refinement_radius=1e-8,tau=.125,diagnostics=nothing,compact=true)
        (;leaves=replay_edge(S,ns,p,nothing),links=[node_link(sys,S,o,n,M) for (o,n) in zip(orig[i:i+1],ns)])
    end
    n=length(pts)-1
    rows=nt==1 ? map(job,1:n) : CHT._run_segment_jobs_threaded(job,n,nt)
    ok=all(r->all(r.links)&&all(last,r.leaves),rows)
    @assert first(pts).t==0 && last(pts).t==1
    (;ok,rows,endpoint=ComplexF64.(orig[end].x))
end
function run_one(label,sys,start;shear=nothing)
    logf(k,v...)=open(joinpath(OUTPUT,"runs.tsv"),"a") do io
        println(io,join((label,k,v...),'\t'))
    end
    setup=@timed begin
        hc=posteriori_hc_homotopy(prepare_posteriori_tracker(sys))
        S=isnothing(shear) ? sys : make_edge_system(shear,AcbFieldElem[sys.p_start...,C(0)],AcbFieldElem[sys.p_end...,C(0)])
        (hc,CHT._weighted_secant_policy(S))
    end
    logf("setup",setup.time,setup.bytes)
    hc,p=setup.value
    track()=collect_hc_trace(hc,ComplexF64.(start))
    out=track(); out.success || (logf("hc_failed",out.status);return)
    pts=CHT._prepare_trace_points(sys,out.trace;time_map=CHT._posteriori_default_time_map(sys.source))
    ht=map(1:5) do _
        tm=@timed track();@assert tm.value.trace==out.trace
        tm.time
    end
    logf("HC",length(pts),ht...)
    base=nothing
    for (j,nt) in enumerate((1,2,1,2,2,1,1,2))
        GC.gc();m=@timed cert(sys,pts,p,nt,shear)
        r=m.value
        isnothing(base) || @assert isequal(r,base)
        base=r
        logf(j<=2 ? "warmup" : "cert",nt,r.ok,m.time,m.bytes,m.gctime,sum(z->count(last,z.leaves),r.rows),
            maximum(l[3] for z in r.rows for l in z.leaves),length(r.rows))
        r.ok || return
    end
    logf("endpoint",repr(base.endpoint))
    println(label," OK");flush(stdout)
end
function doone(label,args...;kw...)
    try
        run_one(label,args...;kw...)
    catch e
        e isa InterruptException && rethrow()
        e isa AssertionError && rethrow()
        println(stderr,label,": ",sprint(showerror,e))
        open(joinpath(OUTPUT,"runs.tsv"),"a") do io
            println(io,join((label,"error",nameof(typeof(e)),first(split(sprint(showerror,e),'\n'))),'\t'))
        end
    end
end
function run_suite()
    BLAS.set_num_threads(1);@assert Threads.nthreads()>=2
    @variables x y z a b
    family(k)=isempty(ARGS)||k in ARGS
    if family("quartic")
        for (kind,f,roots) in (("u",x^2+a+1,[im*sqrt(2),-im*sqrt(2)]),
            ("v",(a+2)*x^4+2a*x^2+a+2,[sg*sqrt((-1+q*2im*sqrt(2))/3) for sg in [-1,1] for q in [-1,1]]))
            S=problem([f],[x],[a],[1],[.3+.9im])
            for (i,v) in enumerate(roots);doone("typeIV-$kind-$i",S,[v]);end
        end
    end
    if family("coupled")
        S=problem([x^2+a*y-1,y^2+b*x-1],[x,y],[a,b],[0,0],[.5+.5im,.75-.25im])
        for (i,v) in enumerate(([1,1],[-1,1],[1,-1],[-1,-1]));doone("coupled-$i",S,v);end
    end
    if family("wilkinson")
        for d in (20,)
            S=problem([prod(x-i for i=1:d)+a*x^(d-1)],[x],[a],[0],[im*2.0^-23])
            for i in (1,d÷2,d);doone("wilkinson-$d-$i",S,[i]);end
        end
    end
    if family("lines")
        dir=joinpath(dirname(Base.active_project()),"examples","27_lines_on_symmetric_surface")
        src=read(joinpath(dir,"27_lines_symmetric.jl"),String)
        a0=findfirst("@variables",src); b0=findfirst("# 2. Local Helper",src)
        s=replace(src[first(a0):prevind(src,first(b0))],"include(\"27_lines_sol_list.txt\")"=>"include("*repr(joinpath(dir,"27_lines_sol_list.txt"))*")")
        Base.include_string(Main,s)
        Base.invokelatest() do
            S=problem(Main.f,Main.x_vars,Main.p_vars,[-500,0],[-500,-800-500im])
            for i in (1,2);doone("lines27-green-$i",S,Main.p_list[i]);end
        end
    end
    if family("surface")
        comp=jac_only(compile_seed4_shear(5),true,nothing)
        for seed in (3,4)
            S,_,_,_=seed4(5;build_mapped=false,seed)
            doone("surface5-$seed",S,[1,0,1,.25];shear=comp)
        end
    end
end
install_L(true,false;prefix_transform=s->rearrange_checks(s;first_only=true))
Base.invokelatest(run_suite)
