include("sample.jl")

# Materialized from the pristine base commit by the workflow. Use the
# same parser, original input evaluators, precision, and Nemo in both.
module Original
using Nemo, LinearAlgebra
using CertifiedHomotopyTracking: PolynomialInput, evaluate_H, evaluate_Jac, evaluate_dt,
    get_mid_vec, get_mid, load_certificate, _PathWitness, _coefficient_value, _endpoint_enclosure_x
include("original.jl")
end

function measure(f,input,i)
    x, file = startpoint(i),filename(i)
    t = @timed f(input,x,file)
    r = t.value
    @assert r.success && r.tubes+1 == r.nodes && r.tubes-1 == r.links
    return (; result=r, sec=t.time, bytes=t.bytes, gc=t.gctime, jit=t.compile_time)
end

function rss()
    s = read("/proc/self/status", String)
    kib(name) = parse(Int, match(Regex(name * ":\\s+([0-9]+)"), s).captures[1])
    return (kib("VmRSS"),kib("VmHWM"))
end
function run_batch(f,input,order)
    total = 0
    for i in order
        result = f(input,startpoint(i),filename(i))
        @assert result.success
        total += result.tubes
    end
    return total
end
function process(f,input)
    run_batch(f,input,(14,245))
    run_batch(f,input,ids[1:1])
    # Specialize the loop on the exact six-case tuple before resetting VmHWM.
    @assert run_batch(f,input,ids) == 116
    rss()
    GC.gc(true)
    initial, setup_peak = rss()
    open(io -> write(io,"5"), "/proc/self/clear_refs","w")
    for rep in 1:3
        t = @timed run_batch(f,input,ids)
        @assert t.value == 116
        current,peak = rss()
        println(join(("RSS",ARGS[1],rep,initial,setup_peak,current,peak,t.time,t.gctime,t.bytes,t.compile_time),'\t'))
    end
end

function paired(input)
    for f in (Original.verify_certificate, CH.verify_certificate)
        measure(f,input,14)
        measure(f,input,245)
    end
    open("out/pairs.tsv","w") do io
        println(io,"round\tid\tpos\tmode\tB\tlinks\tq\tseconds\tbytes\tgc\tjit")
        for round in 1:6
            for (idx,i) in enumerate(ids)
                a,b = Original.verify_certificate, CH.verify_certificate
                oldfirst = iseven(round+idx)
                order = oldfirst ? ((:old,a),(:new,b)) : ((:new,b),(:old,a))
                prev = nothing
                for (pos,(name,f)) in enumerate(order)
                    GC.gc(true)
                    z = measure(f,input,i)
                    r = z.result
                    if prev !== nothing
                        @assert isequal(prev,r) && all(isequal.(prev.endpoint_region, r.endpoint_region))
                    end
                    prev = r
                    println(io,join((round,i,pos,name,r.tubes,r.links,r.max_q,z.sec,z.bytes,z.gc,z.jit),'\t'))
                    flush(io)
                end
            end
        end
    end
end

function compare(input)
    ARGS[1] == "old" && return process(Original.verify_certificate,input)
    ARGS[1] == "new" && return process(CH.verify_certificate,input)
    paired(input)
    include_audit(input)
end
include("audit.jl")
setup(compare)
