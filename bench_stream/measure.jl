import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra
BLAS.set_num_threads(1)
const C = AcbField(256)
const sizes = (1, 16, 64, 256, 512, 1024)
file(i) = joinpath("witness", "$i.wit")

function rss()
    s = read("/proc/self/status", String)
    kib(field) = parse(Int, match(Regex(field * ":\\s+([0-9]+)"), s).captures[1])
    (kib("VmRSS"), kib("VmHWM"))
end

# Exact dyadic endpoint midpoints AND radii, never printed decimal midpoints.
function emit(io, i, r, expected)
    @assert r.success && r.failed_tube == 0 && r.tubes == expected[i]
    @assert r.nodes == r.tubes+1 && r.links == r.tubes-1 && length(r.endpoint_region) == 5
    print(io, i, '\t', r.status, '\t', r.tubes, '\t', r.nodes, '\t', r.links, '\t', bitstring(r.max_q))
    for z in r.endpoint_region, x in (real(z), imag(z))
        for part in (Nemo.midpoint(x), Nemo.radius(x))
            @assert Nemo.is_exact(part)
            print(io, '\t')
            CH._write_dyadic(io, part)
        end
    end
    println(io)
end

function chunk(mode, input, start, keep, ids, io, expected)
    # This baseline retains the parsed input of every completed prefix.
    # All modes emit the same endpoint record immediately, retaining no results.
    if mode === :batch
        for i in ids
            push!(keep, CH.load_certificate(input, file(i)))
        end
        for i in ids
            emit(io, i, CH.verify_certificate(input, start(i), keep[i]), expected)
        end
    elseif mode === :file
        for i in ids
            emit(io, i, CH.verify_certificate(input, start(i), file(i)), expected)
        end
    else
        jobs = ((start(i),file(i)) for i in ids)
        for (j,r) in enumerate(CH.verify_certificates(input, jobs))
            emit(io, first(ids)+j-1, r, expected)
        end
    end
    flush(io)
end

function run(input, mode)
    @assert mode in (:batch,:file,:stream)
    @assert Threads.nthreads() == BLAS.get_num_threads() == 1
    expected = [parse(Int,split(line,'\t')[2]) for line in eachline("out/files.tsv")]
    # Exact roots of x_i^4 - 1 in the archived ordering. No retained start array.
    units = [C(1), C(0,1), C(-1), C(0,-1)]
    start(i) = [units[1+(((i-1) >> (2j)) & 3)] for j in 4:-1:0]
    @assert length(expected)==1024
    function emptybatch()
        return typeof(CH.load_certificate(input,file(1)))[]
    end
    # Identical JIT warmup (including both parsers) in each fresh process.
    open(joinpath("out","$mode.warm"),"w") do io
        for m in (:batch,:file,:stream)
            chunk(m,input,start,emptybatch(),1:1,io,expected)
        end
    end
    rss()
    keep = emptybatch()
    open(joinpath("out","$mode.paths"),"w") do io
        GC.gc(true)
        initial, setup = rss()
        # Reset only this process's high-water mark after setup and warmup.
        open(f -> write(f,"5"), "/proc/self/clear_refs","w")
        println("start_kib=",initial," setup_peak_kib=",setup," reset=",rss())
        seconds, allocated, gc, jit, prev = 0.0, 0, 0.0, 0.0, 0
        for n in sizes
            z = @timed chunk(mode,input,start,keep,prev+1:n,io,expected)
            seconds += z.time
            allocated += z.bytes
            gc += z.gctime
            jit += z.compile_time
            prev = n
            current, peak = rss()
            println(join(("PREFIX",mode,n,seconds,initial,peak,current,allocated,gc,jit,setup,length(keep)), '\t'))
            flush(stdout)
        end
        GC.@preserve keep begin
            GC.gc(true)
            println("post_gc=",rss()," retained=",length(keep))
        end
    end
end
println((;julia=VERSION,nemo=pkgversion(Nemo),cpu=Sys.CPU_NAME))
sys = Base.include(Main,joinpath(@__DIR__,"system.jl"))
input = Base.invokelatest(CH.PolynomialInput,sys)
Base.invokelatest(run,input,Symbol(ARGS[1]))
