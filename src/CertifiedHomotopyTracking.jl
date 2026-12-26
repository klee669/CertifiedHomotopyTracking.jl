module CertifiedHomotopyTracking

using Reexport
@reexport using Symbolics
@reexport using Nemo
@reexport using AbstractAlgebra
@reexport using LinearAlgebra
@reexport using MultivariatePolynomials
@reexport using DynamicPolynomials 
@reexport using GAP

export straight_line_homotopy

export get_permutations, SpecializedHomotopy,
       CompiledHomotopy, HomotopySourceData, make_edge_system, MonodromyResult
export collect_hc_trace
export compile_system, AlgebraicVarietySystem, VarietyBox,
       VarietyApproximation,
       variety_system, system, evaluate_system, jacobian_system,
       certified_variety_approximation, export_variety_obj
export PathBox, PathVisualization, path_boxes, export_path_tikz, export_path_obj

export posteriori_hc_homotopy, posteriori_hc_system, prepare_posteriori_tracker

include("threading.jl")
include("arithmetic/intervals.jl")
include("arithmetic/linear_algebra.jl")
include("systems/coefficients.jl")
include("systems/types.jl")
include("systems/compiler.jl")
include("systems/homogenization.jl")
include("systems/edges.jl")
include("systems/homotopy.jl")
include("systems/charts.jl")
include("systems/input.jl")
include("arithmetic/taylor_model.jl")
include("arithmetic/tail4.jl")

include("certification/krawczyk.jl")
include("approximation/variety.jl")
include("approximation/subdivision.jl")
include("approximation/covering.jl")
include("certification/moore_box.jl")
include("certification/refinement.jl")
include("certification/nodes.jl")
include("certification/linking.jl")

include("visualization/geometry.jl")
include("visualization/tikz.jl")
include("visualization/obj.jl")
include("results.jl")
include("display/progress.jl")
include("display/trace.jl")
include("display/graph.jl")
include("tracking/predictor.jl")
include("tracking/validation.jl")
include("tracking/step.jl")
include("tracking/projective.jl")
include("tracking/path.jl")

include("interfaces/hc_trace.jl")
include("interfaces/homotopy_continuation.jl")
include("posteriori/node_evaluator.jl")
include("posteriori/tubes/plan.jl")
include("posteriori/tubes/bernstein.jl")
include("posteriori/tubes/taylor_shift.jl")
include("posteriori/tubes/radius.jl")
include("posteriori/tubes/validation.jl")
include("posteriori/nodes.jl")
include("posteriori/tubes/candidate.jl")
include("posteriori/coarsen.jl")
include("posteriori/path.jl")
include("posteriori/projective.jl")
include("certificates/format.jl")
include("certificates/jacobian.jl")
include("certificates/verify.jl")
include("posteriori/circuits/jet.jl")
include("posteriori/circuits/path.jl")
include("posteriori/api.jl")
include("visualization/paths.jl")

include("monodromy/graph.jl")
include("monodromy/solver.jl")
include("monodromy/group.jl")
include("display/results.jl")
include("precompile.jl")

end # module
