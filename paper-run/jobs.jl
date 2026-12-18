include("loadall.jl")
dir=joinpath(@__DIR__,"results")
function runpath(H,x,m)
    if m=="adaptive" || m=="hermite"
        y,k=redirect_stdout(devnull) do
            m=="adaptive" ? tracking_without_predictor(H,copy(x);iterations_count=true) : track(H,copy(x);tracking="non-truncate",iterations_count=true,show_display=false)
        end
        return isnothing(y) ? [k,"limit"] : [k]
    end
    opts=(;iterations_count=true,show_display=false,final_refine=false)
    _,s=m=="order3" ? tracking_higher_order_apriori(H,copy(x),0.1;order=3,compare_constant=false,opts...) : tracking_constant_apriori(H,copy(x),0.1;max_iterations=50000,opts...)
    s.status==:max_iterations && return [s.iterations,"limit",s.final_t]
    @assert s.status==:success && s.final_t==1
    return [s.iterations,s.min_dt,s.median_dt,s.min_radius,s.max_eta,quantile(log10.(s.dt_list),[0,.25,.5,.75,1])...]
end
assigned=Set(readlines(joinpath(@__DIR__,"shard"*ENV["SHARD"]*".txt")))
for n in 3:6, spec in benchmark_specs(;dimensions=[n])
    H,roots=make_benchmark(spec)
    for m in ARGS, j in eachindex(vec(roots))
        get(ENV,"FIRST_ONLY","0")=="1" && j!=1 && continue
        id="$(spec.family)_$(n)_$(m)_$(j)"
        id in assigned || continue
        out=joinpath(dir,id*".csv")
        isfile(out) && continue
        isdir(out*".lock") && !isfile(out*".lock/reserved") && continue
        try mkdir(out*".busy") catch; continue;end
        println("start ",id); flush(stdout)
        try
            elapsed=@elapsed vals=runpath(H,roots[j],m)
            row=join([spec.family,n,m,j,spec.seed,elapsed,vals...],",")
            println(row)
            write(out*".tmp",row*"\n")
            mv(out*".tmp",out)
        catch err
            showerror(stderr,err,catch_backtrace());println(stderr);flush(stderr)
            rethrow()
        finally
            rm(out*".busy")
        end
        flush(stdout)
    end
end
