include("rational.jl")
module Before
include("../prior_direct/src/CertifiedHomotopyTracking.jl")
end
const Old = Before.CertifiedHomotopyTracking
function paired(tag, a, b, check; rounds=6)
    x,y = a(),b()
    check(x,y)
    for k in 1:rounds
        for (side,f) in (isodd(k) ? ((:before,a),(:after,b)) : ((:after,b),(:before,a)))
            GC.gc()
            row = @timed f()
            @assert row.value.success
            println("sample ",tag," ",side," ",k," ",row.time," ",row.bytes," ",row.compile_time)
        end
    end
end
function run_case(n,d,rational)
    f,x,t = problem(n,d,rational)
    cp = compile_homotopy(f,x,t)
    input = CircuitInput(cp;precision=53)
    z = ones(Int,n)
    start = input.system.CC.(z)
    plan = prepare_tracker(input)
    a() = (r=direct_path(input,start); (;success=r.ok,r.steps,r.box,r.bits))
    b() = track_path(plan,z)
    paired("direct-$n-$d-$rational", a,b, (u,v)->begin
        @assert u.success && v.success && u.steps==v.accepted_steps && u.bits==v.final_precision
        @assert all(isequal.(u.box,v.root))
        println("direct matched steps=", u.steps)
    end)
    p = prepare_certifier(cp)
    q = Old.CircuitInput(Old.compile_homotopy(f,x,t),cc256)
    old = rational ? q : Old.TubePlan(q)
    paired("post-$n-$d-$rational", ()->Old.certify_posteriori(old,z),
           ()->certify_posteriori(p,z),(u,v)->begin
       @assert u.success && v.success && u.counts==v.counts && u.links==v.links
       @assert all(isequal.(u.endpoint_region,v.endpoint_region))
       println("post matched ", u.counts)
    end)
end
run_case(2,3,false)
run_case(4,4,false)
run_case(2,3,true)
