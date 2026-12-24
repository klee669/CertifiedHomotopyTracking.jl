include(joinpath(@__DIR__, "..", "common", "higher_order_predictor.jl"))
include(joinpath(@__DIR__, "..", "common", "benchmark_systems.jl"))
include(joinpath(@__DIR__, "..", "common", "csv_io.jl"))

const METHODS = ("adaptive", "constant", "hermite", "order3")

# These five runs finished before the 50,000-step cutoff was introduced.
function step_limit(spec, method, j)
    old = (spec.family == :katsura && spec.n == 5 && method == "constant" && j == 2) ||
          (spec.family == :random_dense && method == "adaptive" &&
           ((spec.n == 3 && j == 8) || (spec.n == 4 && j in (2, 3, 7))))
    return old ? typemax(Int) : 50_000
end

function run_path(H, point, method, limit)
    empty_stats = ("", "", "", "", "", "", "", "", "")
    if method in ("adaptive", "hermite")
        y, k = method == "adaptive" ?
            tracking_without_predictor(H, copy(point); iterations_count=true, max_iterations=limit) :
            track(H, copy(point); tracking="non-truncate", iterations_count=true,
                  show_display=false, max_iterations=limit)
        return isnothing(y) ? ("limit", k, "", empty_stats) : ("success", k, 1, empty_stats)
    end
    opts = (; iterations_count=true, show_display=false, final_refine=false, max_iterations=limit)
    _, s = method == "constant" ?
        tracking_constant_apriori(H, copy(point), 0.1; opts...) :
        tracking_higher_order_apriori(H, copy(point), 0.1; order=3, compare_constant=false, opts...)
    s.status == :max_iterations && return ("limit", Int(s.iterations), s.final_t, empty_stats)
    @assert s.status == :success && s.final_t == 1
    stats = (s.min_dt, s.median_dt, s.min_radius, s.max_eta,
             quantile(log10.(s.dt_list), [0, .25, .5, .75, 1])...)
    return ("success", Int(s.iterations), 1, stats)
end

function run_benchmarks(; methods=METHODS, directory=@__DIR__)
    full = get(ENV, "CHT_FULL", "0") == "1"
    dims = haskey(ENV, "CHT_ONLY_N") ? [parse(Int, ENV["CHT_ONLY_N"])] : (full ? (3:6) : (3:3))
    family = get(ENV, "CHT_ONLY_FAMILY", "")
    start = parse(Int, get(ENV, "CHT_START_PATH", "1"))
    count = parse(Int, get(ENV, "CHT_MAX_PATHS", full ? "64" : "1"))
    mode = Symbol(get(ENV, "CHT_GAMMA_MODE", "diagonal_start"))
    selected = get(ENV, "CHT_ONLY_METHOD", "")
    @assert start >= 1 && count > 0 && all(in(3:6), dims)
    @assert isempty(selected) || selected in methods
    rows = NamedTuple[]
    output = joinpath(directory, "results", "generated", "paths.csv")
    for spec in benchmark_specs(; dimensions=dims)
        isempty(family) || family == string(spec.family) || continue
        H, roots = make_benchmark(spec; gamma_mode=mode)
        for j in start:min(length(roots), start + count - 1), method in methods
            isempty(selected) || method == selected || continue
            limit = step_limit(spec, method, j)
            seconds = @elapsed result = run_path(H, roots[j], method, limit)
            status, steps, final_t, v = result
            push!(rows, (; family=spec.family, n=spec.n, method, path=j, seed=spec.seed,
                         status, steps, seconds, final_t, min_dt=v[1], median_dt=v[2],
                         min_radius=v[3], max_eta=v[4], min_log10_dt=v[5], q1_log10_dt=v[6],
                         median_log10_dt=v[7], q3_log10_dt=v[8], max_log10_dt=v[9],
                         source="rerun_$(mode)"))
            println(system_name(spec), " path $j $method: $steps ($status)")
            write_csv(output, rows)
        end
    end
    isempty(rows) && error("No benchmarks match the selection.")
    println("Wrote $output")
    return rows
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_benchmarks()
end
