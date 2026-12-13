include("common.jl")
# Both revisions are loaded from source in the same world, without
# favoring either copy with a precompiled workload.
module Before
include(joinpath(ENV["BEFORE"],"src","CertifiedHomotopyTracking.jl"))
end
module After
include(joinpath(@__DIR__,"..","src","CertifiedHomotopyTracking.jl"))
end
const old = Before.CertifiedHomotopyTracking
const new = After.CertifiedHomotopyTracking
function signature(q)
    res = q.result
    (res.success,res.status,res.counts,res.links,res.max_depth,res.hc_trace.trace,
     [(e.a.t,e.b.t,e.ok,e.g,e.fl,e.r) for e in res.attempts])
end

function measure(n,d)
    equations,xs,t=problem(n,d,false)
    build(M)=M.TubePlan(M.PolynomialInput(M.compile_homotopy(equations,xs,t),cc256))
    a,b = build(old),build(new)
    x0 = cc256.(ones(Int,n))
    for k in 0:8
        rows = Dict{Symbol,Any}()
        for method in (iseven(k) ? (:old,:new) : (:new,:old))
            GC.gc(true)
            rows[method]=method==:old ? timedpost(old,a,x0) : timedpost(new,b,x0)
        end
        q,r=rows[:old],rows[:new]
        match=isequal(signature(q),signature(r)) &&
              all(isequal.(q.result.endpoint_region,r.result.endpoint_region))
        for method in (:old,:new)
            h=rows[method];p=h.result;counts=p.counts
            report(n,d,k,method,h,p.success,p.status,counts.accepted,counts.trials,length(p.links),match,256)
        end
        println((;n,d,k,match,q.result.success,q.result.counts,before=q.seconds,after=r.seconds))
        flush(stdout)
    end
end
eachcase(measure)
