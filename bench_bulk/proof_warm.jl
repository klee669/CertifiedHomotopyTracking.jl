# Generation-only controls for cases compiling additional chart-specific
# Julia functions after the first root. Reuse the prior verifier timings.
include("run.jl")
BLAS.set_num_threads(1)
const warm_ids=[parse(Int,first(split(l))) for l in readlines(joinpath(dir,"starts.tsv"))]
const charts=setup("jl-on";slp_H=true)
function timed_generation(problem,m,i)
    if m==:post
        x=starts[i]
        hc=@timed trace_from_root(problem,x)
        cert=@timed certify_from_trace(problem,x,hc.value)
        @assert cert.value.ok
        return (length(cert.value.tubes),length(cert.value.attempts),hc.time+cert.time,hc.time,
                hc.bytes+cert.bytes,hc.compile_time+cert.compile_time,hc.gctime+cert.gctime)
    end
    x=charts[1].CC.(starts[i])
    recs=NamedTuple[]
    function record(chart,s,t,x,v,prev,hprev,A,r,unit,proposal,full,ans)
        push!(recs,(;chart,bits=precision(s.CC),step=ans.step,full,r,reset=isnothing(prev),x))
    end
    tm=@timed direct_path(charts,x,true;record)
    @assert tm.value.ok && tm.value.steps==length(recs)
    (tm.value.steps,tm.value.builds,tm.time,0.,tm.bytes,tm.compile_time,tm.gctime)
end
function paired_generation(problem)
    open(joinpath(dir,"generation.tsv"),"w") do io
        println(io,"id\tmode\trep\tsteps\ttrials\tgen_s\thc_s\tbytes\tcompile_s\tgc_s")
        for rep in 0:2
            for i in warm_ids
                for m in (rep==2 ? (:post,:direct) : (:direct,:post))
                    GC.gc()
                    val=timed_generation(problem,m,i)
                    println(io,join((i,m,rep,val...),'\t'));flush(io)
                end
            end
        end
    end
end
Base.invokelatest(paired_generation,setup("post"))
