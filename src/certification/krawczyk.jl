export krawczyk_operator, krawczyk_test, compute_preconditioner

function _fill_identity!(I_mat::AbstractMatrix{AcbFieldElem}, CC::AcbField)
    n, m = size(I_mat)
    n == m || throw(DimensionMismatch("identity matrix cache must be square."))
    for j in 1:n, i in 1:n
        I_mat[i,j] = (i == j ? CC(1) : CC(0))
    end
    return I_mat
end

function _fill_unit_box!(B::AbstractVector{AcbFieldElem}, CC::AcbField, RR::ArbField)
    one_int = RR("0 +/- 1")
    b_int = CC(one_int, one_int)
    fill!(B, b_int)
    return B
end

function _acb_identity_matrix(CC::AcbField, n::Integer)
    I_mat = Matrix{AcbFieldElem}(undef, n, n)
    return _fill_identity!(I_mat, CC)
end

"""
    KrawczykWorkspace

Task-local workspace for [`krawczyk_operator`](@ref), keyed by precision and
dimension.

`B` (the unit interval box) and `I_mat` (the identity) depend only on those two
keys and are read-only operands, so they are built once instead of rebuilding
`n + n^2` ball elements per step. The remaining fields are scratch: `x_expanded`
holds the inflated evaluation point, and `acc`/`tmp`/`t1`/`t2`/`mij` accumulate
the operator row by row so that no intermediate matrix is materialized.
"""
struct KrawczykWorkspace
    prec::Int
    n::Int
    B::Vector{AcbFieldElem}
    I_mat::Matrix{AcbFieldElem}
    x_expanded::Vector{AcbFieldElem}
    acc::AcbFieldElem
    tmp::AcbFieldElem
    t1::AcbFieldElem
    t2::AcbFieldElem
    mij::AcbFieldElem
end

_acb_entry(::AcbField, v::AcbFieldElem) = v
_acb_entry(CC::AcbField, v) = CC(v)

_as_acb_matrix(::AcbField, M::AbstractMatrix{AcbFieldElem}, ::Integer) = M
_as_acb_matrix(CC::AcbField, M::AbstractMatrix, n::Integer) =
    AcbFieldElem[_acb_entry(CC, M[i, j]) for i in 1:n, j in 1:n]

function _krawczyk_workspace(CC::AcbField, RR::ArbField, n::Integer)
    store = task_local_storage()
    cached = get(store, :cht_krawczyk_workspace, nothing)
    if cached isa KrawczykWorkspace && cached.prec == precision(CC) && cached.n == n
        return cached
    end
    ws = KrawczykWorkspace(
        precision(CC),
        Int(n),
        _acb_unit_box_vector(CC, RR, n),
        _acb_identity_matrix(CC, n),
        [CC(0) for _ in 1:n],
        CC(), CC(), CC(), CC(), CC(),
    )
    store[:cht_krawczyk_workspace] = ws
    return ws
end

function _acb_unit_box_vector(CC::AcbField, RR::ArbField, n::Integer)
    B = Vector{AcbFieldElem}(undef, n)
    return _fill_unit_box!(B, CC, RR)
end


"""
    compute_preconditioner(sys::SpecializedHomotopy, x, t)

Evaluate the Jacobian at the midpoint of `(x, t)` and return its inverse as the
preconditioner used by Krawczyk tests.
"""
function compute_preconditioner(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t)
    CC = sys.CC
    x_mid = get_mid_vec(x)
    t_mid = t isa AcbFieldElem ? get_mid(t) : CC(t)
    J_val = evaluate_Jac(sys, x_mid, t_mid)
    return inv_acb(J_val, CC)
end

function _check_krawczyk_threshold(rho)
    isfinite(rho) && 0 < rho <= 1 ||
        throw(ArgumentError("Krawczyk threshold must be in (0, 1]."))
end

function _check_krawczyk_radius(r)
    isfinite(r) && r > 0 ||
        throw(ArgumentError("Krawczyk radius must be positive and finite."))
end

"""Test the outward-rounded Krawczyk norm against a strict threshold in (0, 1]."""
function krawczyk_test(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r; rho=0.7)
    _check_krawczyk_threshold(rho)
    _check_krawczyk_radius(r)
    A = compute_preconditioner(sys, x, t)
    return krawczyk_test(sys, x, t, r, A; rho=rho)
end

"""Return the normalized interval Krawczyk image for a fixed-time box."""
function krawczyk_operator(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r)
    A = compute_preconditioner(sys, x, t)
    return krawczyk_operator(sys, x, t, r, A)
end

krawczyk_operator(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r, A::AbstractMatrix{AcbFieldElem}) =
    krawczyk_operator(sys, x, t, r, A, evaluate_H(sys, x, t))

# `fx` is H(x, t). It does not depend on the radius, so callers sweeping r over
# a range (the Moore box growth loop) evaluate it once and pass it in.
function krawczyk_operator(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r, A::AbstractMatrix{AcbFieldElem}, fx::AbstractVector)
    _check_krawczyk_radius(r)
    CC = sys.CC; RR = sys.RR
    n = length(x)

    ws = _krawczyk_workspace(CC, RR, n)
    B = ws.B
    I_mat = ws.I_mat
    r_cc = CC(r)

    x_expanded = ws.x_expanded
    for i in 1:n
        Nemo.mul!(x_expanded[i], B[i], r_cc)
        Nemo.add!(x_expanded[i], x[i], x_expanded[i])
    end
    # Constant Jacobian entries come back unboxed (e.g. Int), which makes the
    # generated matrix `Matrix{Any}` and every entry a dynamic dispatch below.
    # Converting a constant to a ball at this precision is exact.
    Jx = _as_acb_matrix(CC, evaluate_Jac(sys, x_expanded, t), n)

    # K = -(A*fx)/r + (I - A*Jx)*B, accumulated one row at a time so that the
    # intermediate A*Jx and I - A*Jx matrices are never materialized. The
    # operation order matches the unfused expression exactly.
    acc = ws.acc; tmp = ws.tmp; t1 = ws.t1; t2 = ws.t2; mij = ws.mij
    K = Vector{AcbFieldElem}(undef, n)
    for i in 1:n
        Nemo.mul!(acc, A[i, 1], fx[1])
        for k in 2:n
            Nemo.mul!(tmp, A[i, k], fx[k])
            Nemo.add!(acc, acc, tmp)
        end
        Nemo.neg!(t1, acc)
        Nemo.div!(t1, t1, r_cc)

        for j in 1:n
            Nemo.mul!(acc, A[i, 1], Jx[1, j])
            for k in 2:n
                Nemo.mul!(tmp, A[i, k], Jx[k, j])
                Nemo.add!(acc, acc, tmp)
            end
            Nemo.sub!(mij, I_mat[i, j], acc)
            if j == 1
                Nemo.mul!(t2, mij, B[1])
            else
                Nemo.mul!(tmp, mij, B[j])
                Nemo.add!(t2, t2, tmp)
            end
        end

        K[i] = t1 + t2
    end
    return K
end

krawczyk_test(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r, A::AbstractMatrix{AcbFieldElem}; rho=0.7) =
    krawczyk_test(sys, x, t, r, A, evaluate_H(sys, x, t); rho=rho)

function krawczyk_test(sys::SpecializedHomotopy, x::AbstractVector{AcbFieldElem}, t, r, A::AbstractMatrix{AcbFieldElem}, fx::AbstractVector; rho=0.7)
    _check_krawczyk_threshold(rho)
    K = krawczyk_operator(sys, x, t, r, A, fx)
    k_norm = norm_inf(K)

    return k_norm < rho, k_norm
end
