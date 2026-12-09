include("path.jl")
include("screen.jl")
const owner=CH.prepare_posteriori_tracker(sys)
const hom=CH.posteriori_hc_homotopy(owner)
const starts=[Core.eval(Main,Meta.parse(l)) for l in readlines(joinpath(dir,"roots.txt"))]
function trace_for(x)
    st=CH._refine_start_for_hc_trace(sys,x,0;radius=1e-8,tau=.125)
    CH.collect_hc_trace(hom,ComplexF64.(st))
end
function batch()
    ids=parse(Int,ENV["FIRST"]):parse(Int,ENV["LAST"])
    phase[]=:gated
    tr=trace_for(starts[first(ids)]);@assert tr.success
    pts=CH._prepare_trace_points(sys,tr.trace;time_map=CH._posteriori_default_time_map(sys.source))
    a,b=[node(Rational{BigInt}(p.t),p.x) for p in pts[1:2]]
    certify_interval(a,b,(),TrialCounts(zeros(Int,6)));screen(a,b);dense_edge(a,b)
    precompile(certify_from_trace,(typeof(first(starts)),TrialCounts,typeof(tr)))
    mkpath("results")
    open("results/gated-$(first(ids)).tsv","w") do io
      println(io,"id\tok\thc_s\tcert_s\ttubes\treject\tpruned\tfull\tlinks\tmerged_nodes\tsplits\tbytes")
      for i in ids
        empty!(history);empty!(gated_witnesses);fill!(gated_counts,0)
        GC.gc()
        try
            x=starts[i];h=@timed trace_for(x);c=TrialCounts(zeros(Int,6))
            m=@timed (h.value.success ? certify_from_trace(x,c,h.value) : nothing)
            w=gated_witnesses
            # checkededge records before the coarsener applies its interior check.
            chain=NamedTuple[]
            if !isnothing(m.value)
                t=m.value.t
                for v in Iterators.reverse(w)
                    if v.b.t==t;push!(chain,v);t=v.a.t;end
                end
                reverse!(chain)
                @assert length(chain)==c.v[1] && t==0 && last(chain).b===m.value
                @assert all(chain[k].b===chain[k+1].a for k=1:length(chain)-1)
                for (;a,b,inside,r) in chain
                    p=herm(a,b)
                    @assert all(up(abs(evaluate(p[j],C((n.t-a.t)/(b.t-a.t)))-n.x[j])+2R(n.radius))<r[j]
                      for n in (a,inside...,b) for j in eachindex(r))
                end
            end
            vals=(i,!isnothing(m.value) && m.value.t==1,h.time,m.time,c.v[1],c.v[2],gated_counts...,max(0,length(chain)-1),c.v[3],c.v[5],m.bytes)
            println(io,join(vals,'\t'));println("ROOT ",join(vals,' '));flush(io);flush(stdout)
        catch e
            e isa InterruptException && rethrow()
            println(stderr,"ROOT ERROR ",i," ",sprint(showerror,e,catch_backtrace()))
            println(io,join((i,false,NaN,NaN,-1,-1,-1,-1,-1,-1,-1,-1),'\t'));flush(io)
        end
      end
    end
end
batch()
