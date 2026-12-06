include("seed4_one_edge.jl")

function shear_path(sys,pts;verbose=true,m=5,stop_on_failure=false,progress=nothing)
    prep=@elapsed begin
        original=CHT._prepare_certified_trace_nodes(sys,pts;node_refinement_radius=1e-8,tau=.125,
            diagnostics=nothing,compact=true)
        compiled=compile_seed4_shear(m)
        firstsys,_=shear_edge(sys,original[1:2],compiled;verbose=false)
        policy=CHT._weighted_secant_policy(firstsys)
    end
    rows=NamedTuple[]; checks=0; replay=0.; setup=0.; prefix=first(pts).t
    for i in 1:length(pts)-1
        setup+=@elapsed begin
            S,M=shear_edge(sys,original[i:i+1],compiled;verbose=false)
            pair=[(t=pt.t,x=M(pt.x)) for pt in pts[i:i+1]]
            ns=CHT._prepare_certified_trace_nodes(S,pair;node_refinement_radius=1e-8,tau=.125,
                diagnostics=nothing,compact=true)
            links=[node_link(sys,S,o,n,M) for (o,n) in zip(original[i:i+1],ns)]
            checks+=count(links)
        end
        replay+=@elapsed r=qreplay(S,ns,policy,:growth;limit=8)
        ok=r.ok && all(links)
        if prefix==pts[i].t && all(links)
            prefix=ok ? pts[i+1].t : r.prefix
        end
        ok && @assert r.prefix==Float64(pts[i+1].t)
        push!(rows,(;i,ok,links,r.accepted,r.splits,r.max_depth,r.unresolved))
        verbose && (println(last(rows));flush(stdout))
        isnothing(progress) || progress(last(rows))
        stop_on_failure && !ok && break
    end
    (;ok=all(r->r.ok,rows),edges=count(r->r.ok,rows),prefix=Float64(prefix),checks,
        boxes=sum(r->r.accepted,rows),splits=sum(r->r.splits,rows),
        depth=maximum(r->r.max_depth,rows),unresolved=sum(r->r.unresolved,rows),prep,setup,replay,rows)
end

function full_shear()
    hc=Ref(0.)
    sys,_,trace,_=seed4(5;build_mapped=false,hc_seconds=hc)
    pts=CHT._prepare_trace_points(sys,trace;time_map=CHT._posteriori_default_time_map(sys.source))
    @assert length(pts)==40 && first(pts).t==0 && last(pts).t==1
    println((;hc=hc[]));flush(stdout)
    for pass in 1:2
        GC.gc()
        elapsed=@elapsed result=shear_path(sys,pts;verbose=pass==1)
        println((;pass,elapsed,Base.structdiff(result,(;result.rows))...));flush(stdout)
        @assert result.rows[34].accepted==32
        if pass==1
            global first_shear_rows=result.rows
        else
            @assert first_shear_rows==result.rows
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && full_shear()
