include("common.jl")
include("../benchmark/row/tail4_row_path.jl")
include("../stage8/direct/projective.jl")
include("../stage8/direct/circuits.jl")

# Independent endpoint check: a single small uniqueness box containing both
# proven endpoints is stronger than overlap of the two numerical enclosures.
function same_root(sys,post,q)
    post.success && q.ok || return false
    C = sys.CC
    x = CH.get_mid_vec(CH.certified_region(post))
    a = CH.certified_region(post)
    b = C.(q.box)
    A = CH.compute_preconditioner(sys,x,C(1))
    for i in -23:-8
        r = 2.0^i
        max(CH.norm_inf(a-x), CH.norm_inf(b-x)) < r || continue
        u = sys.RR("0 +/- 1") * sys.RR(r)
        all(isfinite,CH.evaluate_H(sys,x .+ C(u,u),C(1))) || continue
        ok,_ = CH.krawczyk_test(sys,x,C(1),r,A;rho=0.25)
        ok && return true
    end
    face,rad,_ = q.endpoint
    CH.norm_inf(a-C.(face)) < rad
end

function measure(n,d)
    equations,xs,t = problem(n,d,true)
    compiled = compile_homotopy(equations,xs,t)
    input = CircuitInput(compiled, cc256)
    a = CircuitInput(compiled,AcbField(53))
    b = input.system
    # No generated polynomial charts or external circuit exporter.
    x0 = cc256.(ones(Int,n))
    function direct(circuit)
        z = circuit.system.CC.(x0)
        f = @timed direct_path(circuit,z)
        (; result=f.value,seconds=f.time,hc=0.0,cert=f.time,bytes=f.bytes,
            certbytes=f.bytes,jit=f.compile_time,gc=f.gctime,N=0)
    end
    for k in 0:4
        rows = Dict{Symbol,Any}()
        for method in (iseven(k) ? (:post,:direct53,:direct256) : (:direct256,:direct53,:post))
            GC.gc(true)
            rows[method] = method == :post ? timedpost(CH,(;input),x0) :
                           direct(method == :direct53 ? a : input)
        end
        h=rows[:post]; p=h.result
        status=p.status
        counts=p.counts
        ok=p.success && p.hc_trace.success && all(p.links) && length(p.links)==counts.accepted-1
        report(n,d,k,:post,h,ok,status,counts.accepted,counts.trials,length(p.links),ok,256)
        for method in (:direct53,:direct256)
            q=rows[method]; r=q.result
            match=same_root(b,p,r)
            @assert match && ok
            report(n,d,k,method,q,r.ok,r.status,r.steps,r.builds,max(0,r.steps-1),match,r.bits)
            println((;n,d,k,method,match,ok,status,counts,h.N,h.seconds,jlok=r.ok,jlstatus=r.status,r.steps,
                      jl=q.seconds));flush(stdout)
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && eachcase(measure)
