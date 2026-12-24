# The paper uses the polynomial-matrix routines from the recorded rerun
# (509c2db1c686274c57e7ca0bc6b69dab80f1615b). Keep the experiment fixes
# local to this directory. No GAP or projective tracker is needed here.
using Nemo, AbstractAlgebra, LinearAlgebra
include(joinpath(@__DIR__, "..", "..", "..", "src", "internals", "linear_algebra.jl"))

function max_int_norm(interval::AcbFieldElem)
    return max(Float64(abs(real(interval)), RoundUp), Float64(abs(imag(interval)), RoundUp))
end

function max_norm(intvec::Union{Matrix{AcbFieldElem},AcbMatrix})
    sz = size(intvec);
    nr = sz[1];
    nc = sz[2];
    abs_list = [];
    for i in 1:nr
        for j in 1:nc
            push!(abs_list,max_int_norm(intvec[i,j]));
        end
    end
    maximum(abs_list)
end

#### midpoint functions for interval and interval vectors
function midpoint_complex_int(int::AcbFieldElem)
    ring = parent(int);
    ring(midpoint(real(int)),midpoint(imag(int)));
end

function midpoint_complex_box(int::Union{Vector{AcbFieldElem},AcbMatrix})
    n = length(int);
    ring = parent(int[1]);
    result = zeros(ring, n);
    for i in 1:n
        result[i]=midpoint_complex_int(int[i]);
    end
    result
end

function refine_moore_box(
    system::Union{Matrix,AbstractAlgebra.Generic.MatSpaceElem},
    point::Vector{AcbFieldElem},
    r::Number,
    A::AcbMatrix,
    ρ::Number
)
    y = point;
    CR = parent(point[1]);
    n = size(A)[1];
    while krawczyk_test(system, y, r, A, ρ) == false
        d = A * transpose(evaluate_matrix(system, y));
        if max_norm(d) <= (1/64)*ρ*r
            r = (1/2)*r;
        else
            y = midpoint_complex_box(y-d[:,1]);
        end
        A = jacobian_inverse(system, y);
    end
    while 2*r <= 1 && krawczyk_test(system, y, 2*r, A, ρ)
        r = 2*r;
    end

    [y, r, A]
end

function krawczyk_operator(
    system::Union{Matrix,AbstractAlgebra.Generic.MatSpaceElem},
    point::Vector{AcbFieldElem},
    r::Number,
    A::AcbMatrix
)

    n   = length(system)
    CC  = base_ring(system[1])
    B   = CC("+/- 1", "+/-1")  # Unit interval ball
    I   = identity_matrix(CC, n)

    # Build unit box matrix
    box = fill(B, n, 1)

    # Evaluate system and its Jacobian
    eval_sys = evaluate_matrix(system, point)
    j        = jac(system)
    eval_jac = evaluate_matrix(j, vec(point + r * box))

    # Krawczyk operator
    K = (-1 / r) * A * transpose(eval_sys) + (I - A * eval_jac) * matrix(box)
    return K
end

function krawczyk_test(
    system::Union{Matrix,AbstractAlgebra.Generic.MatSpaceElem},
    point::Vector{AcbFieldElem},
    r::Number,
    A::AcbMatrix,
    ρ::Number
)
    K = krawczyk_operator(system,point,r, A);
    max_norm(K) < ρ
end

function speed_vector(
    H::Union{Matrix, Vector},
    x::Vector{AcbFieldElem},
    tval::Number,
    A::AcbMatrix,
)
    ring = base_ring(H[1])
    n    = length(H)

    # Evaluate dH/dt symbolically at t
    result = evaluate_matrix(Matrix(transpose(hcat(H))),tval);
    for i = 1:n
        result[i]=Nemo.evaluate(derivative(H[i]),tval);
    end
    result = evaluate_matrix(result, x);

    midpoint_complex_box(-A*transpose(hcat(result)))
end

# --------------------------------------------------------------------------
# Linear predictor step: x + η·v
function linear_predictor(
    H::Union{Matrix, Vector},
    v::Vector{AcbFieldElem},
    x::Vector{AcbFieldElem},
)
    eR    = base_ring(H[1])
    η     = gens(eR)[end]
    delta = [vi * η for vi in v]

    return x + delta
end

# --------------------------------------------------------------------------
# Hermite predictor (uses previous step data)
function hermite_predictor(
    H::Union{Matrix, Vector},
    x::Vector,
    xprev::Vector,
    v::Vector,
    vprev::Vector,
    hprev::Number,
)
    eR = base_ring(H[1])
    η  = gens(eR)[end]
    n  = length(v)

    result = Vector{typeof(η)}(undef, n)

    for i in 1:n
        dη   = v[i] * η
        η²   = η^2
        η³   = η^3

        dx   = x[i] - xprev[i]
        dv   = v[i] - vprev[i]
        h²   = hprev^2
        h³   = hprev^3

        t2 = (3 * v[i] / hprev - dv / hprev - 3 * dx / h²) * η²
        t3 = (2 * v[i] / h²   - dv / h²   - 2 * dx / h³) * η³

        result[i] = dη + t2 + t3
    end

    return x + result
end

function krawczyk_operator_taylor_model_original(
    H::Union{Matrix, Vector},
    lp::Vector,
    tval::Number,
    A::AcbMatrix,
    r::Number,
)
    n   = length(H)
    eR  = base_ring(H[1])
    CC  = coefficient_ring(eR)
    η   = gens(eR)[end]
    lp  = push!(lp, η)

    eH    = evaluate_matrix(hcat(H), tval + η)
    ejac  = jac(eH)
    eHjac = zeros(eR, n, n)

    ball  = CC("+/- 1", "+/-1")
    mat   = [ball for _ in 1:n] |> x -> vcat(x, [CC(0)])

    for i in 1:n
        eH[i] = AbstractAlgebra.evaluate(eH[i], lp)
        for j in 1:n
            eHjac[i, j] = AbstractAlgebra.evaluate(ejac[i, j], lp + r * mat)
        end
    end

    I = identity_matrix(CC, n)
    (-1 / r) * A * eH + (I - A * matrix(eHjac)) * matrix(mat[1:n])
end

function proceeding_step(
    h::Number,
    CCi::AcbField,
    n::Int,
    tm::AbstractAlgebra.Generic.MatSpaceElem,
    K::AcbMatrix,
)
    while max_norm(K) > 7/8
        h /= 2
        radii = h / 2

        if h < 1e-100
            error("Step size h too small (underflow)")
        end

        T = CCi("$radii +/- $radii")
        input = zeros(CCi, n + 1)
        input[n + 1] = T

        K = evaluate_matrix(tm, input)
    end

    return h
end

# --------------------------------------------------------------------------
# Refine a point `x` at homotopy time `t`
function refine_step(
    H::Union{Matrix, Vector},
    t::Number,
    x::Vector,
    r::Number,
    A::AcbMatrix,
    h::Number;
    threshold = 1 / 8,
)
    Ft = evaluate_matrix(Matrix(transpose(hcat(H))), t)
    x, r, A = refine_moore_box(Ft, x, r, A, threshold)

    v      = speed_vector(H, x, t, A)
    h      = min(h * (5 / 4), 1 - t)
    radii  = h / 2

    return Ft, x, r, A, v, h, radii
end

# --------------------------------------------------------------------------
# First step using linear predictor
function linear_tracking(
    H::Union{Matrix, Vector},
    t::Number,
    x::Vector,
    r::Number,
    A::AcbMatrix,
    h::Number,
    n::Int,
    refinement_threshold::Number,
)
    eR  = base_ring(H[1])
    CCi = coefficient_ring(eR)

    Ft, x, r, A, v, h, radii = refine_step(H, t, x, r, A, h; threshold = refinement_threshold)
    X = linear_predictor(H, v, x)

    tm = krawczyk_operator_taylor_model_original(H, X, t, A, r)

    T = CCi("$radii +/- $radii")
    input = zeros(CCi, n + 1)
    input[n + 1] = T

    K = evaluate_matrix(tm, input)
    h = proceeding_step(h, CCi, n, tm, K)

    return x, v, h, X, r, A
end

# --------------------------------------------------------------------------
# Step using Hermite predictor (with history)
function hermite_tracking(
    H::Union{Matrix, Vector},
    max_deg_H::Vector{Int},
    t::Number,
    x::Vector,
    r::Number,
    A::AcbMatrix,
    h::Number,
    n::Int,
    xprev::Vector,
    vprev::Vector,
    hprev::Number,
    refinement_threshold::Number;
    tracking = "non-truncate",
    projective = false,
)
    eR  = base_ring(H[1])
    CCi = coefficient_ring(eR)

    Ft, x, r, A, v, h, radii = refine_step(H, t, x, r, A, h; threshold = refinement_threshold)

    X  = hermite_predictor(H, x, xprev, v, vprev, hprev)
    tracking == "non-truncate" || error("The paper uses the full Hermite polynomial.")
    tm = krawczyk_operator_taylor_model_original(H, X, t, A, r)
    T = CCi("$radii +/- $radii")
    input = zeros(CCi, n + 1)
    input[n + 1] = T

    K = evaluate_matrix(tm, input)
    h = proceeding_step(h, CCi, n, tm, K)

    return H, x, v, h, X, r, A
end

function max_degree(H::Matrix)
    HR = parent(H[1])       # R[t]
    R  = base_ring(HR)      # R
    CC = base_ring(R)       # CC (AcbField)

    rand_t = CC(rand(ComplexF64))
    generic_F = evaluate_matrix(H, rand_t)

    return map(i -> maximum(map(j -> sum(degrees(j)), AbstractAlgebra.monomials(generic_F[i]))), 1:length(generic_F))
end

function tracking_without_predictor(H, x; r = .1, iterations_count = false, max_iterations=50_000)
    try
        ring = parent(H[1]);
        coeff_ring = base_ring(H[1]);
        CCi = coefficient_ring(coeff_ring)
        t = 0;
        h = 1;
        n = length(x);
        G = evaluate_matrix(Matrix(transpose(hcat(H))), 0)
        A = jacobian_inverse(G, x)

        iter = 0;
        while t < 1
            iter == max_iterations && return (nothing, iter)
            yield()

            Ft = evaluate_matrix(Matrix(transpose(hcat(H))), t);
            x,r,A = refine_moore_box(Ft, x, r, A, 1/8);
            h = min(2*h, 1-t)
            while true
                t+h > t || error("No representable progress at t=$t.")
                T = CCi(t) + CCi("0.5 +/- 0.5") * h
                FT = evaluate_matrix(Matrix(transpose(hcat(H))), T)
                krawczyk_test(FT, x, r, A, 7/8) && break
                h /= 2
            end
            t += h
            iter = iter+1;
        end

        Ft = evaluate_matrix(Matrix(transpose(hcat(H))), 1);
        x,r,A = refine_moore_box(Ft, x, r, A, 1/8);

        if iterations_count
            return x, iter
        else
            return x
        end

    catch e
        if isa(e, InterruptException)
            println("\n[Warning] Tracking interrupted manually.")
            return nothing
        else
            rethrow(e)
        end
    end
end

"""
    track(H, x; options...)

Track a solution path. Returns `nothing` if interrupted.
"""
function track(
    H::Union{Matrix, Vector},
    x::Vector{AcbFieldElem};
    r = 0.1, # initial radius
    show_display = false,
    max_iterations = 50_000,
    refinement_threshold = 1/8,
    predictor = "hermitian",
    iterations_count = false,
    tracking = "non-truncate",
    projective = false,
)
    try
        if predictor == "without_predictor"
            return tracking_without_predictor(H, x; r, iterations_count, max_iterations)
        end

        ## --- Initialization --------------------------------------------------
        coeff_ring  = base_ring(H[1])
        CCi         = coefficient_ring(coeff_ring)
        t           = 0
        h           = 1 / 10
        iter        = 0
        tprev       = 0
        n           = length(x)
        max_deg_H   = max_degree(hcat(H))

        G = evaluate_matrix(Matrix(transpose(hcat(H))), 0)
        A = jacobian_inverse(G, x)

        ## --- First Step (Linear predictor) ----------------------------------
        x, v, h, X, r, A = linear_tracking(H, t, x, r, A, h, n, refinement_threshold)

        xprev  = x
        vprev  = v
        hprev  = h
        input = zeros(CCi, n + 1)
        input[n + 1] = CCi(h)
        x = midpoint_complex_box(Matrix(evaluate_matrix(matrix(X), input))[1:n])
        iter += 1
        t     += h

        ## --- Main Loop -------------------------------------------------------
        while t < 1
            iter == max_iterations && return (nothing, iter)
            yield()
            rt = round(t, digits = 10)

            H, x, v, h, X, r, A = hermite_tracking(
                H, max_deg_H, t, x, r, A, h, n, xprev, vprev, hprev, refinement_threshold;
                tracking, projective
            )

            xprev  = x
            vprev  = v
            hprev  = h
            t     += h

            input        = zeros(CCi, n + 1)
            input[n + 1] = CCi(h)

            x = midpoint_complex_box(Matrix(evaluate_matrix(matrix(X), input))[1:n])
            iter += 1

            show_display && print("\rprogress t: $rt")
        end

        show_display && print("\r ")

        ## --- Final Refinement ------------------------------------------------
        Ft, x, r, A, v, h, radii = refine_step(H, 1, x, r, A, h; threshold = 1 / 100)

        if iterations_count
            return x, iter
        else
            return x
        end

    catch e
        if isa(e, InterruptException)
            println("\n[Warning] Tracking interrupted manually.")
            return nothing
        else
            rethrow(e)
        end
    end
end
