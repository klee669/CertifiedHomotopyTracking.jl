include(joinpath(@__DIR__, "..", "common", "higher_order_predictor.jl"))
include(joinpath(@__DIR__, "..", "common", "benchmark_systems.jl"))
include(joinpath(@__DIR__, "..", "common", "csv_io.jl"))

function run_one(H, point, q, limit)
    opts = (; show_display=false, iterations_count=true, final_refine=false, max_iterations=limit)
    _, stats = q == 0 ?
        tracking_constant_apriori(H, copy(point), 0.1; opts...) :
        tracking_higher_order_apriori(H, copy(point), 0.1; order=q, opts...)
    return stats
end

function run_tradeoff(; dimensions=(3,), orders=0:6)
    output = joinpath(@__DIR__, "results", "generated", "order_tradeoff.csv")
    rows = NamedTuple[]
    for n in dimensions
        seed = 20240626 + n
        H, roots = make_benchmark(BenchmarkSpec(:random_dense, n, 3, seed))
        for q in orders
            @assert n in 3:6 && q in 0:6
            run_one(H, first(roots), q, 1)
            GC.gc()
            seconds = @elapsed s = run_one(H, first(roots), q, 50_000)
            push!(rows, (; n, degree=3^n, q, status=s.status, steps=Int(s.iterations),
                         seconds, seed, final_t=s.final_t))
            println("3^$n order $q: $(s.iterations) steps, $(round(seconds; digits=2)) s")
            write_csv(output, rows)
        end
    end
    println("Wrote $output")
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    full = get(ENV, "CHT_FULL", "0") == "1"
    dims = haskey(ENV, "CHT_ONLY_N") ? [parse(Int, ENV["CHT_ONLY_N"])] : (full ? (3:6) : (3:3))
    orders = haskey(ENV, "CHT_ONLY_Q") ? [parse(Int, ENV["CHT_ONLY_Q"])] : (0:6)
    run_tradeoff(; dimensions=dims, orders)
end
