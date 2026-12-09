include("unified.jl")
const owner=CH.prepare_posteriori_tracker(sys)
const hom=CH.posteriori_hc_homotopy(owner)
const starts=[Core.eval(Main,Meta.parse(l)) for l in readlines(joinpath(dir,"roots.txt"))]
function trace_for(x)
    st=CH._refine_start_for_hc_trace(sys,x,0;radius=1e-8,tau=.125)
    CH.collect_hc_trace(hom,ComplexF64.(st))
end
function batch_unified()
    ids=parse(Int,ENV["FIRST"]):parse(Int,ENV["LAST"])
    @assert 1<=first(ids)<=last(ids)<=length(starts)
    tr=trace_for(starts[first(ids)]);@assert tr.success
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    a,b=[node(Rational{BigInt}(p.t),p.x) for p in pts[1:2]]
    certify_interval(a,b,(),TrialCounts(zeros(Int,6)))
    precompile(certify_from_trace,(typeof(first(starts)),TrialCounts,typeof(tr)))
    mkpath("results")
    open("results/unified-$(first(ids)).tsv","w") do io
        println(io,"id\tok\thc_s\tcert_s\ttubes\treject\tlinks\tmerged_nodes\tsplits\tbytes")
        for i in ids
            empty!(event);GC.gc()
            start=time_ns();hc=NaN;cert=NaN;c=TrialCounts(zeros(Int,6))
            try
                x=starts[i];h=@timed trace_for(x);hc=h.time
                m=@timed (h.value.success ? certify_from_trace(x,c,h.value) : nothing)
                cert=m.time;ok=!isnothing(m.value) && m.value.t==1
                w=filter(e->e.ok,event)
                if ok
                    @assert length(w)==c.v[1] && first(w).a.t==0 && last(w).b===m.value
                    @assert all(w[k].b===w[k+1].a for k=1:length(w)-1)
                    for e in w
                        p=herm(e.a,e.b)
                        @assert all(up(abs(evaluate(p[j],C((u.t-e.a.t)/(e.b.t-e.a.t)))-u.x[j])+2R(u.radius))<e.r[j]
                           for u in (e.a,e.inside...,e.b) for j in eachindex(e.r))
                    end
                end
                vals=(i,ok,hc,cert,c.v[1],c.v[2],ok ? length(w)-1 : -1,c.v[3],c.v[5],m.bytes)
                println(io,join(vals,'\t'));println("ROOT ",join(vals,' '))
            catch e
                e isa InterruptException && rethrow()
                println(stderr,"ROOT ERROR ",i," ",sprint(showerror,e,catch_backtrace()))
                println(io,join((i,false,hc,cert,c.v[1],c.v[2],-1,c.v[3],c.v[5],-1),'\t'))
            end
            flush(io);flush(stdout)
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    batch_unified()
end
