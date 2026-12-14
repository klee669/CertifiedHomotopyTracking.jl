export AlgebraicVarietySystem, VarietyBox, VarietyApproximation,
       variety_system, system, evaluate_system, jacobian_system,
       certified_variety_approximation, export_variety_obj

"""
    VarietyFrame

Local tangent-normal decomposition for an [`AlgebraicVarietySystem`](@ref).

Fields:

- `tangent`: basis for the local tangent directions.
- `normal`: basis for the normal directions.
- `equation_basis`: selected equation-space basis from the Jacobian SVD.
- `preconditioner`: inverse compressed normal Jacobian used by Krawczyk tests.
- `rank`: numerical Jacobian rank.
- `dim`: local variety dimension.
"""
struct VarietyFrame
    tangent::Matrix{AcbFieldElem}
    normal::Matrix{AcbFieldElem}
    equation_basis::Matrix{AcbFieldElem}
    preconditioner::Matrix{AcbFieldElem}
    rank::Int
    dim::Int
end

"""
    VarietyBox

Certified local box for a variety.

Fields:

- `center`: center point.
- `frame`: internal local tangent-normal data used by the certification boxes.
- `tangent_radius`: radius in tangent directions.
- `normal_radius`: radius in normal directions.
- `krawczyk_norm`: final Krawczyk norm.
- `success`: whether certification/refinement succeeded.
"""
struct VarietyBox
    center::Vector{AcbFieldElem}
    frame::VarietyFrame
    tangent_radius::Float64
    normal_radius::Float64
    krawczyk_norm::Float64
    success::Bool
end

"""
    VarietyApproximation

Collection of certified variety boxes returned by
[`certified_variety_approximation`](@ref).

Fields:

- `boxes`: accepted [`VarietyBox`](@ref)s.
- `attempted`: number of candidate boxes attempted.
- `rejected`: number of failed candidates.
- `skipped_overlap`: number of candidates skipped because they overlapped existing boxes.
- `max_boxes`: requested maximum number of boxes.
"""
struct VarietyApproximation
    boxes::Vector{VarietyBox}
    attempted::Int
    rejected::Int
    skipped_overlap::Int
    max_boxes::Int
end

"""
    AlgebraicVarietySystem

Wrapper for a static polynomial system treated as an algebraic variety.

Use [`variety_system`](@ref) to build one from Symbolics expressions. The
underlying [`SpecializedHomotopy`](@ref) is available through [`system`](@ref).
"""
struct AlgebraicVarietySystem
    system::SpecializedHomotopy
    t::AcbFieldElem
end

function AlgebraicVarietySystem(sys::SpecializedHomotopy)
    return AlgebraicVarietySystem(sys, sys.CC(0))
end

"""
    system(variety::AlgebraicVarietySystem) -> SpecializedHomotopy

Return the underlying [`SpecializedHomotopy`](@ref).
"""
system(variety::AlgebraicVarietySystem) = variety.system

function Base.show(io::IO, variety::AlgebraicVarietySystem)
    print(io, "AlgebraicVarietySystem(", variety.system, ")")
end

function _as_acb_vector(CC::AcbField, x)
    return AcbFieldElem[CC(xi) for xi in x]
end

"""
    evaluate_system(variety, x)

Evaluate the defining equations of `variety` at `x`.

# Example

```julia
@variables x y z;
CC = AcbField(128);
surface = variety_system([x^2 + y^2 + z^2 - 1], [x, y, z]; CCRing=CC);
evaluate_system(surface, [CC(1), CC(0), CC(0)])
```
"""
function evaluate_system(variety::AlgebraicVarietySystem, x)
    sys = variety.system
    return evaluate_H(sys, _as_acb_vector(sys.CC, x), variety.t)
end

"""
    jacobian_system(variety, x)

Evaluate the Jacobian matrix of the defining equations of `variety` at `x`.
"""
function jacobian_system(variety::AlgebraicVarietySystem, x)
    sys = variety.system
    return evaluate_Jac(sys, _as_acb_vector(sys.CC, x), variety.t)
end

function _acb_matrix(CC::AcbField, M::AbstractMatrix)
    out = Matrix{AcbFieldElem}(undef, size(M, 1), size(M, 2))
    for j in axes(M, 2), i in axes(M, 1)
        value = M[i, j]
        out[i, j] = value isa Complex ? CC(real(value), imag(value)) : CC(value)
    end
    return out
end

function _rank_from_singular_values(s::AbstractVector; rank_tol)
    return count(σ -> σ > rank_tol, s)
end

"""
    local_tangent_normal_frame(variety, x; rank_tol=1e-10) -> VarietyFrame

Compute a numerical tangent-normal frame for `variety` near `x` using an SVD of
the Jacobian.

`rank_tol` controls the singular-value threshold used to determine the local
rank and dimension.
"""
function local_tangent_normal_frame(
    variety::AlgebraicVarietySystem,
    x;
    rank_tol=1e-10,
)
    sys = variety.system
    x_mid = get_mid_vec(_as_acb_vector(sys.CC, x))
    J = jacobian_system(variety, x_mid)
    J_double = convert_to_double_matrix(J)
    fact = svd(J_double; full=true)
    rank = _rank_from_singular_values(fact.S; rank_tol=rank_tol)
    m, n = size(J)
    rank <= min(m, n) || throw(ArgumentError("computed rank is inconsistent with the Jacobian size."))

    V = fact.V
    U = fact.U
    tangent_double = V[:, rank+1:n]
    normal_double = V[:, 1:rank]
    equation_basis_double = U[:, 1:rank]

    tangent = _acb_matrix(sys.CC, tangent_double)
    normal = _acb_matrix(sys.CC, normal_double)
    equation_basis = _acb_matrix(sys.CC, equation_basis_double)

    normal_jacobian = transpose(equation_basis) * J * normal
    preconditioner = rank == 0 ? Matrix{AcbFieldElem}(undef, 0, 0) : inv_acb(normal_jacobian)
    return VarietyFrame(tangent, normal, equation_basis, preconditioner, rank, n - rank)
end


"""
    variety_system(F_eqs, x_vars; CCRing=AcbField(256), projective=false) -> AlgebraicVarietySystem

Compile symbolic equations as a static algebraic variety system.

Complex numeric coefficients are supported and are internally parameterized as
fixed constants.

# Options

- `CCRing=AcbField(256)`: ACB field used by the underlying system.
- `projective=false`: compile a projective/homogeneous version.

# Example

```julia
CC = AcbField(128);
@variables x y z;
surface = variety_system([x^2 + y^2 + z^2 - 1], [x, y, z]; CCRing=CC);

p = [CC(1), CC(0), CC(0)];
evaluate_system(surface, p)
jacobian_system(surface, p)
```
"""
function variety_system(
    F_eqs::AbstractVector{<:Union{Num, Complex{Num}}},
    x_vars::AbstractVector{Num};
    CCRing=AcbField(256),
    projective=false,
    patch_vector=nothing,
    patch_rng=nothing,
)
    coeff_vars = Num[]
    coeff_values = Any[]
    coeff_map = Dict{Any, Num}()
    F_param = _parameterize_complex_coefficients!(F_eqs, x_vars, coeff_vars, coeff_values, coeff_map)
    compiled = compile_system(
        F_param,
        x_vars;
        projective=projective,
        patch_vector=patch_vector,
        patch_rng=patch_rng,
        const_vars=coeff_vars,
    )
    coeff_vals = [_coefficient_value(CCRing, coeff) for coeff in coeff_values]
    sys = isempty(coeff_vals) ? SpecializedHomotopy(compiled, CCRing) : SpecializedHomotopy(compiled, AcbFieldElem[], AcbFieldElem[], coeff_vals)
    return AlgebraicVarietySystem(sys)
end
