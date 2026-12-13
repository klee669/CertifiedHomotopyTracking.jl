# For the integrated prototype use revision 4500f77. At the split revision
# this is an A/A control, since the stock tracker is byte-identical.
include("common.jl")
module Previous
import CertifiedHomotopyTracking as CH
include(joinpath(ENV["PRIOR_DIRECT"], "benchmark/row/tail4_row_path.jl"))
include(joinpath(ENV["PRIOR_DIRECT"], "stage8/direct/projective.jl"))
end
module Current
import CertifiedHomotopyTracking as CH
include("../benchmark/row/tail4_row_path.jl")
include("../stage8/direct/projective.jl")
end

# Record the entire accepted partition separately from timed paths.
function partition(run, sys, start)
    events=Tuple{Int,Float64,Float64,Float64}[]
    function record(chart,s,t,x,v,prev,hprev,A,r,unit,proposed,h,ans)
        push!(events,(precision(s.CC),Float64(t),ans.step,r))
    end
    p=run([sys],start,false;record)
    @assert p.ok && p.steps==length(events)
    return events,p
end

function paired(n,d)
    equations,xs,t=problem(n,d,false)
    cp=compile_homotopy(equations,xs,t)
    for bits in (53,256)
        sys=SpecializedHomotopy(cp,AcbField(bits))
        start=sys.CC.(ones(Int,n))
        old,cur=Previous.direct_path,Current.direct_path
        events,a=partition(old,sys,start)
        audit,b=partition(cur,sys,start)
        @assert events==audit && all(isequal.(a.box,b.box))
        @assert (a.steps,a.builds,a.bits)==(b.steps,b.builds,b.bits)
        for k in 0:8
            for m in (iseven(k) ? (:old,:new) : (:new,:old))
                GC.gc(true)
                q=m==:old ? (@timed old([sys],start,false)) : (@timed cur([sys],start,false))
                p=q.value
                @assert p.ok && all(isequal.(p.box,a.box))
                @assert (p.steps,p.builds,p.bits)==(a.steps,a.builds,a.bits)
                store((;n,d,bits,round=k,method=m,p.steps,p.builds,seconds=q.time,bytes=q.bytes,
                        jit=q.compile_time,gc=q.gctime,partition=true,endpoint=true))
            end
        end
        println((;n,d,bits,a.steps,a.builds,events));flush(stdout)
    end
end
eachcase(paired)
