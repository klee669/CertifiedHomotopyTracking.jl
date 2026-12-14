using CertifiedHomotopyTracking, LinearAlgebra
import CertifiedHomotopyTracking as CH
BLAS.set_num_threads(1)
include("../legacy/reference/direct.jl")
const cc256 = AcbField(256)
function problem(n, d, rational)
    @variables t
    xs = [Symbolics.variable(Symbol("x",i)) for i in 1:n]
    e = d ÷ 2
    equations = map(1:n) do i
        y = xs[mod1(i+1,n)]
        z = 8n*(xs[i]^d-1)
        rational ? z/(3+y^e) - (i+1)*t : z - (i+1)*t*(3+y^e)
    end
    return equations,xs,t
end
module Before
include("../legacy/src/CertifiedHomotopyTracking.jl")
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

function ed_comparison()
    sys = Reuse.arb_surface(256)
    z = [1,0,1,0.25]
    src = sys.source
    compiled = Old.compile_edge_homotopy(src.equations,src.variables,src.parameters)
    base = Old.make_edge_system(compiled, collect(sys.p_start),collect(sys.p_end))
    old = Old.TubePlan(Old.CircuitInput(base))
    new = prepare_certifier(sys)
    paired("post-ED4m5", ()->Old.certify_posteriori(old,z), ()->certify_posteriori(new,z),
           (u,v)->begin
        @show u.status v.status u.counts v.counts
        @assert u.success && v.success && u.counts == v.counts && u.links == v.links
        @assert all(isequal.(u.endpoint_region,v.endpoint_region))
        println("post matched ED ",u.counts)
    end)
    input = CircuitInput(Reuse.arb_surface(53))
    tracker = prepare_tracker(input)
    x = input.system.CC.(z)
    before() = (r=direct_path(input,x); (;success=r.ok,r.steps,r.box,r.bits))
    paired("direct-ED4m5",before,()->track_path(tracker,z),(u,v)->begin
        @show u.steps v.accepted_steps u.bits v.final_precision
        @assert u.success && v.success && u.steps==v.accepted_steps && u.bits==v.final_precision
        @assert all(isequal.(u.box,v.root))
        println("direct matched ED ",u.steps)
    end; rounds=4)
end
ed_comparison()
