include("posteriori_prefix_audit.jl")

function measure_first_piece(sys,pts,baseline)
    replay(sys,pts[1:2],true,nothing)
    GC.gc()
    run=@timed replay(sys,pts,true,nothing)
    check(run.value)
    isnothing(baseline) || @assert isequal(baseline,run.value)
    (;rows=run.value,seconds=run.time,bytes=run.bytes,gc=run.gctime)
end

function compare_first_piece()
    sys,pts=fixed_inputs()
    baseline=nothing
    # Warm both full paths before measuring, including the harder late edges.
    for early in (false,true)
        install_L(true,false;prefix_transform=early ? src->rearrange_checks(src;first_only=true) : identity)
        warm=Base.invokelatest(measure_first_piece,sys,pts,baseline)
        isnothing(baseline) && (baseline=warm.rows)
        println("warm complete: early=",early);flush(stdout)
    end
    file=joinpath(@__DIR__,"posteriori_first_piece_times.csv")
    open(file,"w") do io
        println(io,"pair,order,first_only,seconds,julia_bytes,gc_seconds")
        for pair in 1:4
            for (order,early) in enumerate(isodd(pair) ? (false,true) : (true,false))
                install_L(true,false;prefix_transform=early ? src->rearrange_checks(src;first_only=true) : identity)
                m=Base.invokelatest(measure_first_piece,sys,pts,baseline)
                row=join((pair,order,early,m.seconds,m.bytes,m.gc),",")
                println(io,row);flush(io);println(row);flush(stdout)
            end
        end
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && compare_first_piece()
