const script_start = time_ns()
include("sample.jl")

# Materialized from the pristine base commit by the workflow. Use the
# same parser, original input evaluators, precision, and Nemo in both.
module Original
using Nemo, LinearAlgebra
import Symbolics
using CertifiedHomotopyTracking: PolynomialInput, evaluate_H, evaluate_Jac, evaluate_dt,
    get_mid_vec, get_mid, load_certificate, _PathWitness, _coefficient_value, _endpoint_enclosure_x
include("original_jacobian.jl")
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
    x, file = startpoint(14), filename(14)
    GC.gc(true)
    before, before_hwm = rss()
    prepared = (time_ns()-script_start)/1e9
    cold = @timed Base.invokelatest(f,input,x,file)
    first_done = (time_ns()-script_start)/1e9
    @assert cold.value.success && cold.value.tubes == 4
    after, after_hwm = rss()
    println(join(("FIRST",ARGS[1],prepared,cold.time,cold.compile_time,cold.gctime,
                  cold.bytes,first_done,before,before_hwm,after,after_hwm,cold.value.max_q),'\t'))
    flush(stdout)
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
    paired(input)
    include_audit(input)
end
include("audit.jl")
if ARGS[1] == "compare"
    setup(compare)
else
    @assert ARGS[1] in ("old","new")
    # Keep the two cold processes identical until dispatch on the chosen method.
    setup(input -> Base.invokelatest(process,
        ARGS[1]=="old" ? Original.verify_certificate : CH.verify_certificate, input))
end
