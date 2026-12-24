# Table 2 and Figure 2 use the same paths as Table 4.
include(joinpath(@__DIR__, "..", "04_computational_efficiency", "run.jl"))

if abspath(PROGRAM_FILE) == @__FILE__
    run_benchmarks(; methods=("constant", "order3"), directory=@__DIR__)
end
