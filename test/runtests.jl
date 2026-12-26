using Test
using CertifiedHomotopyTracking
import HomotopyContinuation
include("certification_guards.jl")
include("paths.jl")
include("display.jl")
include("lazy_charts.jl")
include("polynomial_input.jl")
include("polynomial_tubes.jl")
include("time_degree.jl")
include("polynomial_path.jl")
include("parallel_posteriori.jl")
include("polynomial_certificate.jl")
include("streaming.jl")
include("polynomial_projective.jl")
include("rational_circuit.jl")
@testset "Edge homotopy complex constants" begin
    @variables x a
    CC = AcbField(128)

    F = [x + a + (1 + 2im)]
    compiled = compile_edge_homotopy(F, [x], [a])
    sys = make_edge_system(compiled, [CC(0)], [CC(1)])
    start = [CC(-1, -2)]

    @test length(compiled.fixed_const_values) == 1
    @test length(sys.p_const) == 1
    @test iszero(evaluate_H(sys, start, CC(0))[1])
    @test iszero(evaluate_Jac(sys, start, CC(0))[1, 1] - CC(1))
    @test iszero(evaluate_dt(sys, start, CC(0))[1] - CC(1))

    K = krawczyk_operator(sys, start, CC(0), 1e-3)
    passed, k_norm = krawczyk_test(sys, start, CC(0), 1e-3)
    @test passed
    @test norm_inf(K) == k_norm
end

@testset "ACB inverse coercion and shape checks" begin
    CC = AcbField(128)

    mixed = Any[1 0; 0 CC(2)]
    inv_mixed = inv_acb(mixed, CC)
    @test inv_mixed isa Matrix{AcbFieldElem}
    @test iszero(inv_mixed[1, 1] - CC(1))
    @test iszero(inv_mixed[2, 2] - inv(CC(2)))

    inferred = inv_acb(Any[CC(3) 0; 0 1])
    @test abs(convert_to_double_int(inferred[1, 1]) - 1 / 3) < 1e-12
    @test abs(convert_to_double_int(inferred[2, 2]) - 1) < 1e-12

    @test_throws DimensionMismatch inv_acb(Any[CC(1) 0], CC)
    @test_throws ArgumentError inv_acb(Any[1 0; 0 1])
end

@testset "Taylor model real domain interval" begin
    RR = ArbField(128)
    CC = AcbField(128)
    h = RR(0.1)
    interval = CertifiedHomotopyTracking._tm_real_interval(CC, h)

    @test contains(real(interval), RR(0))
    @test contains(real(interval), h)
    @test contains(imag(interval), RR(0))
    @test Nemo.radius(imag(interval)) == 0
end

@testset "Static variety system wrapper" begin
    @variables x y
    CC = AcbField(128)

    compiled = compile_system([x^2 + y^2 - 1], [x, y])
    sys = SpecializedHomotopy(compiled, CC)
    p = [CC(1), CC(0)]

    @test evaluate_H(sys, p, CC(0))[1] == 0
    @test size(evaluate_Jac(sys, p, CC(0))) == (1, 2)

    curve = variety_system([x^2 + (1 + im) * y^2 - 1], [x, y]; CCRing=CC)
    @test system(curve) isa SpecializedHomotopy
    @test evaluate_system(curve, p)[1] == 0
    @test size(jacobian_system(curve, p)) == (1, 2)

    frame = CertifiedHomotopyTracking.local_tangent_normal_frame(curve, p)
    @test frame.dim == 1
    @test frame.rank == 1
    K = krawczyk_operator(curve, p, frame, 1e-3, 1e-3)
    passed, k_norm = krawczyk_test(curve, p, frame, 1e-3, 1e-3)
    @test passed
    @test norm_inf(K) == k_norm

    box = refine_moore_box(curve, [CC(1.0), CC(1e-8)], 1e-3)
    @test box.success
    @test box.frame.dim == 1
    @test box.normal_radius > 1e-3

    square = variety_system([x^2 - 1], [x]; CCRing=CC)
    root_box = refine_moore_box(square, [CC(1.01)], 0.1)
    @test root_box.success
    @test root_box.frame.dim == 0
    @test abs(convert_to_double_int(root_box.center[1]) - 1) < 1e-8

    curve_approx = certified_variety_approximation(
        variety_system([x^2 + y^2 - 1], [x, y]; CCRing=CC),
        [CC(1), CC(0)];
        tangent_radius=1e-3,
        normal_radius=1e-3,
        max_boxes=5,
    )
    @test length(curve_approx.boxes) == 5
    @test all(box -> box.success && box.frame.dim == 1, curve_approx.boxes)

    @variables z
    surface_approx = certified_variety_approximation(
        variety_system([x^2 + y^2 + z^2 - 1], [x, y, z]; CCRing=CC),
        [CC(1), CC(0), CC(0)];
        tangent_radius=1e-3,
        normal_radius=1e-3,
        max_boxes=7,
    )
    @test length(surface_approx.boxes) == 7
    @test all(box -> box.success && box.frame.dim == 2, surface_approx.boxes)
end

@testset "HomotopyContinuation numerical trace" begin
    HomotopyContinuation.@var x
    G = HomotopyContinuation.System([x^2 - 1])
    F = HomotopyContinuation.System([x^2 - 2])
    H = HomotopyContinuation.StraightLineHomotopy(G, F)
    x_start = [1.0 + 0im]

    out = collect_hc_trace(H, x_start; t_start = 1.0, t_target = 0.0)

    @test length(out.trace) >= 2
    @test isapprox(first(out.trace).t, 1.0; atol = 1e-12)
    if out.success
        @test isapprox(last(out.trace).t, 0.0; atol = 1e-12)
    end
    @test all(length(point.x) == 1 for point in out.trace)
    @test out.success == HomotopyContinuation.is_success(out.status)
    @test out.accepted_steps isa Union{Int,Missing}
    @test out.rejected_steps isa Union{Int,Missing}
end

@testset "Homogenization utilities" begin
    @variables x y h

    f = x^2 + x * y + y + 3
    F = homogenize_expr(f, [x, y], h)
    @test isequal(Symbolics.simplify(F - (x^2 + x * y + y * h + 3h^2)), Num(0))

    exprs = [x + 1, x^3 + y]
    H = homogenize_system(exprs, [x, y], h)
    @test isequal(Symbolics.simplify(H[1] - (x + h)), Num(0))
    @test isequal(Symbolics.simplify(H[2] - (x^3 + y * h^2)), Num(0))

    c = homogenize_expr(7, [x, y], h)
    @test isequal(Symbolics.simplify(c - 7), Num(0))

    complex_hom = homogenize_expr((1 + 2im) * x^2 + y, [x, y], h)
    complex_residual = Symbolics.simplify(complex_hom - ((1 + 2im) * x^2 + y * h))
    @test isequal(Symbolics.simplify(real(complex_residual)), Num(0))
    @test isequal(Symbolics.simplify(imag(complex_residual)), Num(0))

    rational_hom = homogenize_expr(1 / x + y, [x, y], h)
    @test isequal(Symbolics.simplify(rational_hom - (h^2 + x * y)), Num(0))

    cancelled_hom = homogenize_expr((x + 1) / (x + 1), [x, y], h)
    @test isequal(Symbolics.simplify(cancelled_hom - 1), Num(0))

    @test_throws ArgumentError homogenize_expr(sin(x) + y, [x, y], h)
    @test_throws ArgumentError homogenize_expr(sin(x) / y + 1, [x, y], h)
end

@testset "Affine patch utilities" begin
    a = random_patch_vector(4)
    @test length(a) == 4
    @test isapprox(norm(a), 1.0; atol=1e-12)

    b = random_patch_vector(3; normalize=false)
    @test length(b) == 3

    @variables X0 X1 X2
    patch = patch_equation((X0, X1, X2), (1, 2, 3))
    @test isequal(Symbolics.simplify(patch - (X0 + 2X1 + 3X2 - 1)), Num(0))

    x_affine = [2.0, -1.0]
    a_real = [0.5, -0.25, 0.75]
    X = lift_to_patch(x_affine, a_real)
    @test isapprox(sum(a_real .* X), 1.0; atol=1e-12)
    @test isapprox(X[2] / X[1], x_affine[1]; atol=1e-12)
    @test isapprox(X[3] / X[1], x_affine[2]; atol=1e-12)

    X0_val = [2 + im, -3 + 2im, 4 - im]
    a_complex = [1 - im, 0.25 + 0.5im, -0.5im]
    X_repatched = repatch(X0_val, a_complex)
    @test isapprox(sum(a_complex .* X_repatched), 1 + 0im; atol=1e-12)
    @test isapprox(X_repatched[2] / X_repatched[1], X0_val[2] / X0_val[1]; atol=1e-12)
    @test isapprox(X_repatched[3] / X_repatched[1], X0_val[3] / X0_val[1]; atol=1e-12)

    @test_throws ArgumentError lift_to_patch([1.0], [-1.0, 1.0])
    @test_throws ArgumentError repatch([1.0, 2.0], [2.0, -1.0])
end

@testset "Direct compiled homotopy tracking" begin
    @variables x t
    CC = AcbField(128)

    compiled = compile_homotopy([(1 - t) * (x^2 - 1) + t * (x^2 - 4)], [x], t)
    res = track_path(compiled, [CC(1)])

    @test success(res)
    @test Nemo.contains(real(only(certified_region(res))),2)

    @variables y
    constant_path = compile_homotopy(
        [
            (1 - t) * (x^2 - 1) + t * (x^2 + y - 2),
            (1 - t) * (y^2 - 1) + t * (y^2 + x - 2),
        ],
        [x, y],
        t,
    )
    constant_res = track_path(constant_path, [CC(1), CC(1)])

    @test success(constant_res)
    @test all(abs.(solution(constant_res) .- [1, 1]) .< 1e-8)

    gamma_path = compile_homotopy(
        [
            (1 - t) * (1 + im) * (x^3 - 1) + t * (x^3 + 2y - 3),
            (1 - t) * (y^2 - 1) + t * (y^2 + x - 2),
        ],
        [x, y],
        t,
    )
    gamma_res = track_path(gamma_path, [CC(1), CC(1)])

    @test success(gamma_res)
    @test all(abs.(solution(gamma_res) .- [1, 1]) .< 1e-8)
end
