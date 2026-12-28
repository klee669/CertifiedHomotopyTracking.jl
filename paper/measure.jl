import CertifiedHomotopyTracking as CH
using Symbolics, Nemo, LinearAlgebra, SHA

BLAS.set_num_threads(1)
@assert Threads.nthreads() == BLAS.get_num_threads() == 1
const C = AcbField(256)
const methods6 = (:lazy, :eager, :jl_off, :jl_on, :arb_off, :arb_on)
const outdir = abspath("out")
const binary = get(ENV, "ALGPATH", abspath("dist/algpath"))
const columns = (:system, :root, :round, :position, :method, :status, :N, :B, :T, :C,
    :C_HC, :D, :W, :depth, :links, :builds, :switches, :bits, :hc_s, :cert_s, :total_s,
    :hc_bytes, :cert_bytes, :gc_s, :jit_s, :hc_rejected, :hc_jit_s, :hc_gc_s, :witness_bytes,
    :sha256, :endpoint, :process_peak_B, :wall_s)
note(x) = (println(x); flush(stdout))

function emit(io, key, result)
    data = merge(key, result)
    println(io, join((get(data, k, "") for k in columns), '\t'))
    flush(io)
end

function rust(tag, id, rep, mode)
    flags = mode == :arb_on ? ["--homogenize"] : String[]
    src = abspath("starts", "$tag-$id.json")
    base = joinpath(outdir,"$tag-$id-$rep-$mode")
    cmd = `$binary --jobs 1 --stats --hide-solutions --arithmetic arb $flags $src`
    if get(ENV, "CHT_GNU_TIME", "") != ""
        timer = ENV["CHT_GNU_TIME"]
        cmd = `$timer -f %M -o $base.rss $cmd`
    end
    w = @timed success(pipeline(cmd, stdout=base*".log", stderr=base*".err"))
    return (;status=w.value ? :parse : :cli_failure, wall_s=w.time)
end

function advance(plan, start)
    @timed CH.track_path(plan, start; show_display=false)
end

function sample(plan, start)
    @timed CH._tube_hc_trace(plan, start)
end

function post(plan, start, trace, policy)
    @timed CH.certify_posteriori(plan, start; trace, node_policy=policy, coarsen=true,
        certification_chart=:affine, max_depth=8, threading=false, show_display=false)
end

function record_post(z, hc, file, rep)
    r = z.value
    c = r.counts
    if r.success
        @assert length(r.links)+1 == c.accepted && all(r.links)
        @assert first(r.tubes).a.t == 0 && last(r.tubes).b.t == 1
        @assert r.discarded_trials == 0 && r.original_segments == hc.value.accepted_steps
    end
    bytes, digest = 0, ""
    if rep == 1 && r.success
        CH.save_certificate(r, file)
        bytes, digest = filesize(file), bytes2hex(sha256(read(file)))
    end
    return (;status=r.status, N=r.original_segments, B=c.accepted, T=c.trials,
        C=r.certified_hc_nodes+c.splits, C_HC=r.certified_hc_nodes,
        D=c.splits, W=c.rejected-c.splits, depth=r.max_depth, links=length(r.links), bits=r.precision,
        hc_s=hc.time, total_s=z.time+hc.time, hc_bytes=hc.bytes, hc_rejected=hc.value.rejected_steps,
        hc_jit_s=hc.compile_time, hc_gc_s=hc.gctime, witness_bytes=bytes, sha256=digest)
end

function remember_error(key, err, bt)
    open(joinpath(outdir, string(key.system,".errors")), "a") do f
        println(f, key)
        showerror(f, err, bt)
        println(f)
    end
end

function benchroot(io, tag, id, start, plans, rep)
    # Keep the two certifications adjacent. Round 2 reverses the entire block
    # order as well as the within-block order for the same start.
    order = isodd(id+rep) ? reverse(methods6) : methods6
    hc = nothing
    regions = Dict{Symbol,Vector{AcbFieldElem}}()
    records = Dict{Symbol,NamedTuple}()
    for (position, mode) in enumerate(order)
        key = (;system=tag, root=id, round=rep, position, method=mode)
        data = try
            if mode in (:arb_off, :arb_on)
                rust(tag,id,rep,mode)
            else
                GC.gc()
                if mode in (:lazy,:eager)
                    if isnothing(hc)
                        hc = sample(plans.post, start)
                        GC.gc()
                    end
                    z = post(plans.post, start, hc.value, mode)
                    row = record_post(z,hc,joinpath(outdir, "$tag-$id-$mode.wit"),rep)
                    z.value.success && (regions[mode]=z.value.endpoint_region)
                else
                    z = advance(mode == :jl_off ? plans.off : plans.on, start)
                    r = z.value
                    r.success && (regions[mode]=r.root)
                    row = (;status=r.status, B=r.accepted_steps, T=r.statistics.trials,
                           builds=r.statistics.builds, switches=r.statistics.switches,
                           bits=r.final_precision, total_s=z.time)
                end
                (;row..., cert_s=z.time, cert_bytes=z.bytes, gc_s=z.gctime,
                    jit_s=z.compile_time, process_peak_B=Sys.maxrss())
            end
        catch err
            err isa InterruptException && rethrow()
            remember_error(key, err, catch_backtrace())
            (;status=:exception)
        end
        records[mode] = (;key...,data...)
    end
    # A consistency check, not a proof that two differently computed roots agree.
    for mode in order
        match_status = ""
        if haskey(regions, :lazy) && haskey(regions, mode)
            x, y = regions[:lazy], regions[mode]
            match_status = if length(x) != length(y)
                "no_affine"
            elseif mode in (:lazy, :eager) && all(isequal.(x,y))
                "equal"
            elseif all(Nemo.overlaps.(x,C.(y)))
                "overlap"
            else
                "disjoint"
            end
        end
        emit(io, records[mode], (;endpoint=match_status))
    end
    note((;tag,id,rep,status=[r.status for r in values(records)]))
end

function benchmark(tag, firstid, lastid, sys)
    t = @timed CH.PolynomialInput(sys)
    pp = @timed CH.prepare_certifier(t.value)
    off = @timed CH.prepare_tracker(t.value; chart=:affine)
    on = @timed CH.prepare_tracker(t.value; chart=:projective)
    plans = (;post=pp.value, off=off.value, on=on.value)
    @assert plans.post isa CH.TubePlan && precision(plans.post.input.system.CC) == 256
    note((;tag, input=t.time, post=pp.time, off=off.time, on=on.time))
    lines = readlines(joinpath(@__DIR__,"inputs",tag,"roots.txt"))
    open(joinpath(outdir,tag*".tsv"),"w") do io
        println(io,join(columns,'\t'))
        for id in firstid:lastid
            start = Base.include_string(Main,lines[id])
            for rep in (id == firstid ? (0,1,2) : (1,2))
                Base.invokelatest(benchroot,io,tag,id,start,plans,rep)
            end
        end
    end
end

let tag = ARGS[1]
    note((;julia=VERSION, hc=pkgversion(CH.HomotopyContinuation), nemo=pkgversion(Nemo),
            blas=BLAS.get_num_threads(), cpu=Sys.CPU_NAME, package=pathof(CH)))
    setup = @timed Base.include(Main,joinpath(@__DIR__,"inputs",tag,"system.jl"))
    note((;tag, system_s=setup.time))
    Base.invokelatest(benchmark,tag,parse(Int,ARGS[2]),parse(Int,ARGS[3]),setup.value)
end
