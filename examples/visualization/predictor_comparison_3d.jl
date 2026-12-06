using CertifiedHomotopyTracking

@variables x y

const CC = AcbField(128)
const T_START = 0.2
const OUTPUT_DIR = get(
    ENV,
    "CHT_VIS_OUTPUT_DIR",
    joinpath(@__DIR__, "predictor_comparison_3d_output"),
)

mkpath(OUTPUT_DIR)

# The positive path is
# (x(t), y(t)) = ((1 + 3t)^(1/8), (1 + 3t)^(3/8)).
F = [x^8 - 4, y - x^3]
G = [x^8 - 1, y - x^3]
H = straight_line_homotopy(F, G, [x, y]; CCRing=CC, gamma=CC(1))

x_start = (1 + 3T_START)^(1 / 8)
y_start = x_start^3
start = CC.([x_start, y_start])

function exact_trace(t_end; samples=121)
    return [
        begin
            xv = (1 + 3t)^(1 / 8)
            yv = xv^3
            PathBox(CC(t), CC.([xv, yv]), :exact, (; stage=:trace))
        end for t in range(T_START, t_end; length=samples)
    ]
end

function run_predictor(mode; t_end=1.0)
    return track_path(
        H,
        start;
        t_start=T_START,
        t_end=t_end,
        h_init=0.1,
        adaptive_precision=false,
        predictor=mode,
        visualize=true,
    )
end

hermite_result = run_predictor(:hermite)

accepted_boxes(result) = [
    box for box in path_boxes(result)
    if get(box.metadata, :stage, nothing) === :accepted_step
]

hermite_boxes = first(accepted_boxes(hermite_result), 3)

function time_upper(box)
    interval = real(box.t)
    return Float64(Nemo.midpoint(interval) + Nemo.radius(interval))
end

plot_t_end = time_upper(last(hermite_boxes))
constant_result = run_predictor(:constant; t_end=plot_t_end)
constant_boxes = accepted_boxes(constant_result)
trace = exact_trace(plot_t_end)
x_end = (1 + 3plot_t_end)^(1 / 8)
y_end = x_end^3
axis_limits = (
    [T_START, x_start - 0.012, y_start - 0.025],
    [plot_t_end, x_end + 0.012, y_end + 0.025],
)

for (name, result, boxes) in (
    ("constant", constant_result, constant_boxes),
    ("hermite", hermite_result, hermite_boxes),
)
    success(result) || error("$name tracking failed with status $(result.status)")
    visualization = PathVisualization(boxes, (:t, 1, 2), :track_path, (;))
    export_path_tikz(
        visualization,
        joinpath(OUTPUT_DIR, "$(name)_predictor.tikz");
        axes=(:t, 1, 2),
        width=9.0,
        depth=3.5,
        height=5.5,
        color="blue",
        standalone=false,
        show_trace=true,
        trace=trace,
        trace_color="black",
        projection=:t_horizontal,
        show_frame=false,
        show_bounds=false,
        axis_limits=axis_limits,
        show_parameter_guides=true,
    )
end

comparison_file = joinpath(OUTPUT_DIR, "predictor_comparison_3d.tex")
open(comparison_file, "w") do io
    println(io, raw"\documentclass[border=4pt,varwidth=18cm]{standalone}")
    println(io, raw"\usepackage{tikz}")
    println(io, raw"\begin{document}")
    println(io, raw"\begin{center}")
    println(io, raw"\begin{minipage}{0.49\textwidth}\centering")
    println(io, raw"\textbf{(a) Constant predictor}\par\smallskip")
    println(io, raw"\resizebox{\linewidth}{!}{\input{constant_predictor.tikz}}")
    println(io, raw"\end{minipage}\hfill")
    println(io, raw"\begin{minipage}{0.49\textwidth}\centering")
    println(io, raw"\textbf{(b) Third-order Hermite predictor}\par\smallskip")
    println(io, raw"\resizebox{\linewidth}{!}{\input{hermite_predictor.tikz}}")
    println(io, raw"\end{minipage}")
    println(io, raw"\end{center}")
    println(io, raw"\end{document}")
end

println("constant: iterations=$(constant_result.iterations), accepted=$(constant_result.accepted_steps), rejected=$(constant_result.rejected_steps)")
println("hermite:  iterations=$(hermite_result.iterations), accepted=$(hermite_result.accepted_steps), rejected=$(hermite_result.rejected_steps)")
println("wrote $comparison_file")
