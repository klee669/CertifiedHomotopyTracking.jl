using CertifiedHomotopyTracking
using LinearAlgebra
BLAS.set_num_threads(1)

function exercise(file)
    println("START ",file)
    sandbox = Module(gensym(:Example))
    Core.eval(sandbox, :(include(path) = Base.include(@__MODULE__, path)))
    elapsed = @elapsed Base.include(sandbox, file)
    Base.invokelatest(inspect_outputs,sandbox,file)
    println("PASS ",file," ",elapsed)
end
function inspect_outputs(sandbox,file)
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
            @assert all(e -> length(e.correspondence12) == val.max_roots, val.edges)
            P = get_permutations(val.max_roots, val)
            @assert !isempty(P) && all(isperm,P)
            group = build_gap_group(val.max_roots,val)
            println("GROUP ",file," ",GAP.Globals.Size(group)," ",P)
        elseif val isa Union{TrackResult, PosterioriPathResult}
            println("PATH ",file," ",name," ",val.status," ",val.statistics.accepted)
            @assert success(val)
            val isa PosterioriPathResult && @assert all(val.links)
        elseif val isa VarietyApproximation
            @assert !isempty(val.boxes) && all(b -> b.success, val.boxes)
        end
    end
    @assert count > 0
end
function run()
    failures = String[]
    for file in ARGS
        try
            if occursin("/univariate/",file)
                for degree in (endswith(file,"generic.jl") ? (3:8) : (4:2:8))
                    println("DEGREE ",degree)
                    input = replace(read(file,String),r"^d = [0-9]+$"m => "d = $degree")
                    sandbox = Module(gensym(:Degree))
                    elapsed = @elapsed Base.include_string(sandbox,input,abspath(file))
                    Base.invokelatest(inspect_outputs,sandbox,file)
                    println("PASS ",file," d=",degree," ",elapsed)
                end
            else
                exercise(abspath(file))
            end
        catch err
            println("FAIL ",file)
            showerror(stdout,err,catch_backtrace())
            println()
            push!(failures,file)
        end
        flush(stdout)
        GC.gc()
    end
    isempty(failures) || error("Failed examples: ",failures)
end
run()
