# Optional integration tests. Run all examples, or pass individual .jl paths.
# julia --project=. test/examples.jl examples/tracking/first_path.jl
using CertifiedHomotopyTracking
using LinearAlgebra
BLAS.set_num_threads(1)

function exercise(file; degree=nothing)
    println("START ", file, isnothing(degree) ? "" : " degree=$degree")
    sandbox = Module(gensym(:Example))
    Core.eval(sandbox, :(include(path) = Base.include(@__MODULE__, path)))
    if isnothing(degree)
        Base.include(sandbox, file)
    else
        code = replace(read(file,String), r"^d = [0-9]+$"m => "d = $degree")
        Base.include_string(sandbox, code, file)
    end
    # Julia 1.12: the variables introduced by include belong to a newer world.
    Base.invokelatest(inspect_outputs, sandbox, file, degree)
    println("PASS ",file)
end

function inspect_outputs(sandbox, file, degree)
    isnothing(degree) || @assert sandbox.d == degree
    count = 0
    for name in names(sandbox; all=true, imported=false)
        isdefined(sandbox,name) || continue
        val = getfield(sandbox,name)
        if val isa Union{MonodromyResult,TrackResult,PosterioriPathResult,VarietyApproximation}
            count += 1
        end
        if val isa MonodromyResult
            println("GRAPH ",file," ",val.status," ",val.diagnostics)
            @assert val.success
            @assert all(v -> length(v.solutions) == val.max_roots, val.vertices)
            @assert all(e -> length(e.correspondence12) == val.max_roots, val.edges)
            P = get_permutations(val.max_roots, val)
            @assert !isempty(P) && all(isperm,P)
            group = build_gap_group(val.max_roots,val)
            println("GROUP ", file, " ", GAP.Globals.Size(group))
            if basename(file) == "surface_optimization.jl"
                @assert GAP.Globals.Size(group) == 1152
            elseif basename(file) == "symmetric.jl"
                @assert GAP.Globals.Size(group) == 4
            end
        elseif val isa Union{TrackResult, PosterioriPathResult}
            println("PATH ",file," ",name," ",val.status," ",val.statistics.accepted)
            @assert success(val)
            val isa PosterioriPathResult && @assert all(val.links)
        elseif val isa VarietyApproximation
            @assert !isempty(val.boxes) && all(b -> b.success, val.boxes)
        end
    end
    @assert count > 0
    if basename(file) == "trace.jl"
        @assert sandbox.post.total_boxes < sandbox.unmerged.total_boxes
        @assert all(CertifiedHomotopyTracking.Nemo.overlaps.(certified_region(sandbox.post), certified_region(sandbox.unmerged)))
    end
end

function run_examples(paths)
    failures = String[]
    for file in paths
        degrees = basename(dirname(file)) == "univariate" ?
            (basename(file) == "generic.jl" ? (3:8) : (4:2:8)) : (nothing,)
        for degree in degrees
            try
                exercise(file; degree)
            catch err
                err isa InterruptException && rethrow()
                push!(failures, file)
                println("FAIL ", file)
                showerror(stdout, err, catch_backtrace())
                println()
            end
            flush(stdout)
            GC.gc()
        end
    end
    isempty(failures) || error("Failed examples: ", failures)
end

root = joinpath(@__DIR__, "..", "examples")
files = [joinpath(dir, f) for (dir, _, fs) in walkdir(root) if basename(dir) != "data"
         for f in fs if endswith(f, ".jl")]
run_examples(isempty(ARGS) ? sort!(files) : abspath.(ARGS))
