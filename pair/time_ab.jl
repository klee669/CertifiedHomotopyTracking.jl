using CertifiedHomotopyTracking, LinearAlgebra
import CertifiedHomotopyTracking as CH
BLAS.set_num_threads(1)
module Before
include("../timebase/src/CertifiedHomotopyTracking.jl")
end
const Old = Before.CertifiedHomotopyTracking

function compare(tag, a,b,start, rounds)
    trace = collect_hc_trace(b,start)
    @assert trace.success
    println("CASE ",tag," intervals=",length(trace.trace)-1," types=",typeof(a.input)," ",typeof(b.input))
    prev() = Old.certify_posteriori(a,start;trace,max_depth=16)
    curr() = certify_posteriori(b,start;trace,max_depth=16)
    y = curr()
    println("NEW ",y.status," ",y.counts)
    flush(stdout)
    x = prev()
    println("OLD ",x.status," ",x.counts)
    flush(stdout)
    @assert x.success && y.success && all(x.links) && all(y.links)
    @assert all(Nemo.overlaps.(x.endpoint_region,y.endpoint_region))
    if tag == "linear"
        @assert x.counts == y.counts && x.links == y.links
        @assert isequal([e.r for e in x.attempts], [e.r for e in y.attempts])
        @assert all(isequal.(x.endpoint_region,y.endpoint_region))
    end
    for i in 1:rounds
        for (side, f) in (isodd(i) ? (("before",prev),("after",curr)) : (("after",curr),("before",prev)))
            GC.gc()
            z=@timed f()
            @assert z.value.success
            println("TRIAL ",tag," ",side," ",i," ",z.time," ",z.bytes," ",z.gctime," ",z.compile_time)
            flush(stdout)
        end
    end
end

function linear_case()
    @variables x y
    F = [x^2 + 3y - 4, y^2 + 3]
    G = [x^2 - 1,y^2-1]
    old = Old.straight_line_homotopy(F,G,[x,y];gamma=0.5+0.5im)
    current = straight_line_homotopy(F,G,[x,y];gamma=0.5+0.5im)
    compare("linear", Old.prepare_certifier(old),prepare_certifier(current),[1,-1],8)
end
linear_case()

path = abspath(joinpath(@__DIR__,"..","walkthrough","vision","five_point.jl"))
Base.include_string(Main,first(split(read(path,String),"vertices = ")),path)
old = Old.compile_edge_homotopy(F,[X,Y,Z],params)
a_plan = Old.prepare_certifier(Old.make_edge_system(old,bp,first(points)))
b_plan = prepare_certifier(make_edge_system(compiled,bp,first(points)))
seed = CH._vertex_root(b_plan.input.system,first(starts),0;seed=true)
compare("camera",a_plan,b_plan,CH.get_mid_vec(seed),4)
