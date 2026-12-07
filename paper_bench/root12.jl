using CertifiedHomotopyTracking, SHA, LinearAlgebra
const CH = CertifiedHomotopyTracking
const C = AcbField(256)
BLAS.set_num_threads(1)
include("/tmp/input/system.jl")
x0=Core.eval(Main,Meta.parse(readlines("/tmp/input/roots.txt")[12]))
baseline=@timed certify_posteriori(sys,x0;threading=false,local_parameter_method=:cubic)
b=baseline.value
println("PUBLIC ",b.success," ",b.total_boxes," ",baseline.time," ",b.attempts)
@assert b.success && b.total_boxes==10626
depth=CH._posteriori_depth_schedule(nothing)[count(a->a.max_step_size==b.max_step_size,b.attempts)]
trace=b.hc_trace.trace
function tracehash(trace)
    bytes=IOBuffer()
    for p in trace
        write(bytes,Float64(p.t))
        foreach(x->write(bytes,ComplexF64(x)),p.x)
    end
    bytes2hex(sha256(take!(bytes)))
end
hash0=tracehash(trace)
println("TRACE ",length(trace)," ",depth," ",hash0)
open("results/trace.tsv","w") do io
    for q in trace
        println(io,q.t,"\t",real(q.x[1]),"\t",imag(q.x[1]))
    end
end
flush(stdout)
function replay(label)
    CH.ROOT12_SHARED_JAC[]=label==:shared
    cert=certify_hc_trace_adaptive_local_parameter(sys,trace;
        time_map=CH._posteriori_default_time_map(sys.source),max_depth=depth,
        local_parameter_method=label==:weighted ? :weighted_cubic : :cubic,
        threading=false,store_boxes=:summary,store_failures=:summary,diagnostics=:basic)
    return cert
end
for (rep,order) in enumerate(((:base,:shared,:weighted),(:weighted,:base,:shared),(:shared,:base,:weighted)))
    for label in order
        GC.gc()
        println("START ",rep," ",label);flush(stdout)
        try
            s=@timed replay(label)
            q=s.value
            @assert hash0==tracehash(trace)
            matched=q.success && all(CH.Nemo.overlaps.(q.endpoint_region,b.endpoint_region))
            consistent=label!=:base || (q.total_boxes==b.total_boxes && q.boxes_by_parent==b.boxes_by_parent)
            println("RESULT ",join((rep,label,q.success,q.total_boxes,q.max_depth,s.time,s.bytes,matched,consistent,length(q.failed_segments))," "))
            println("DIAG ",label," ",q.diagnostics)
            open("results/parents-$(label)-$(rep).tsv","w") do io
                for (i,n) in sort!(collect(q.boxes_by_parent);by=first)
                    println(io,i,"\t",n)
                end
            end
            @assert consistent && (!q.success || matched)
        catch e
            println("ERROR ",rep," ",label," ",sprint(showerror,e,catch_backtrace()))
        end
        flush(stdout)
    end
end
