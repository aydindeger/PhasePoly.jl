# Core affine phase-polynomial state representation and GF(2) linear algebra.
#
# A single affine-phase branch represents the `n`-qubit state
#
#     |φ⟩ = e^{i (π/16) gp} · 2^{-m/2} Σ_{x ∈ {0,1}^m} e^{i φ(x)} |A x ⊕ b⟩,
#
# parameterized directly by the `m` free `|+⟩` variables (`x ∈ {0,1}^m`), where:
# - `rows[q] = AffineParity(mask, flip)` encodes bit `q` of `A x ⊕ b` as
#   `⟨mask, x⟩ ⊻ flip`.
# - `phase` stores the canonical single-parity phase polynomial
#   `φ(x) = (π/8) Σ_α c_α ⟨α, x⟩` with `c_α ∈ {1, …, 15}` (mod 16); constant
#   offsets from negated parities (`1 - ⟨α, x⟩`) are folded directly into `gp`.
# - `gp ∈ {0, …, 31}` tracks the exact global phase in `π/16` units (mod 32),
#   carrying `i` from `Y = i·X·Z`, half-angle phases from QASM `rz(θ)`, and
#   constant phase shifts from negated parities.

struct AffineParity{M}
    mask::M
    flip::Bool
end

@inline xorpar(p::AffineParity{M}, r::AffineParity{M}) where {M} =
    AffineParity{M}(p.mask ⊻ r.mask, p.flip ⊻ r.flip)

mutable struct MonomialState{M}
    const n::Int
    const m::Int
    const rows::Vector{AffineParity{M}}
    const phase::Dict{M,UInt8}
    gp::Int
end

function new_monomial_state(::Type{M}, n::Int, free_qubits::Vector{Int}) where {M}
    z = zero(M)
    rows = [AffineParity{M}(z, false) for _ in 1:n]
    for (k, q) in enumerate(free_qubits)
        rows[q] = AffineParity{M}(ebit(M, k), false)
    end
    return MonomialState{M}(n, length(free_qubits), rows, Dict{M,UInt8}(), 0)
end

struct _SingleBranchEvaluator{M}
    n::Int
    m::Int
    state::MonomialState{M}
    pivot_qubits::Vector{Int}
    inv_cols::Vector{M}
    nonpivot_qubits::Vector{Int}
    even_masks::Vector{M}
    even_coeffs::Vector{UInt8}
    roott_masks::Vector{M}
end

struct _BranchSumEvaluator
    n::Int
    idx::Vector{Int}
    val::Vector{ComplexF64}
    amp::Dict{Int,ComplexF64}
end

"""
    AbstractPhasePolyState

Abstract supertype of simulator states returned by [`simulate`](@ref):
[`AffinePhaseState`](@ref), [`BranchSumState`](@ref) and [`ContractionState`](@ref).
"""
abstract type AbstractPhasePolyState end

"""
    ContractionState <: AbstractPhasePolyState

One affine phase polynomial with a fresh auxiliary bit per internal Hadamard.
Pauli queries sum over the auxiliary bits by bounded-width variable elimination.
`n` counts data qubits only. The lifted `state` and `free_qubits` include auxiliaries.
"""
struct ContractionState{M} <: AbstractPhasePolyState
    n::Int
    plus::BigInt
    final_h::BigInt
    final_h_bits::BitVector
    free_qubits::Vector{Int}
    state::MonomialState{M}
    max_width::Int
end

function Base.show(io::IO, sim::ContractionState)
    print(io, "ContractionState(n=", sim.n, ", auxiliaries=", sim.state.n - sim.n,
          ", max_width=", sim.max_width, ")")
end

"""
    AffinePhaseState{M} <: AbstractPhasePolyState

Compact representation of a single affine phase-polynomial state (with optional
trailing `final_h` layer).  Exposes `sim.n`, `sim.plus`, `sim.final_h`, and
caches its expectation evaluator on first use.
"""
mutable struct AffinePhaseState{M} <: AbstractPhasePolyState
    const n::Int
    const plus::BigInt
    const final_h::BigInt
    const final_h_bits::BitVector
    const free_qubits::Vector{Int}
    const state::MonomialState{M}
    @atomic _eval::Union{Nothing,_SingleBranchEvaluator{M}}
    const _lock::ReentrantLock
end

function AffinePhaseState(n::Int, plus::BigInt, final_h::BigInt, final_h_bits::BitVector,
                          free_qubits::Vector{Int}, state::MonomialState{M}) where {M}
    return AffinePhaseState{M}(
        n, plus, final_h, final_h_bits, free_qubits, state,
        nothing, ReentrantLock(),
    )
end

struct _PostselectedEvaluator{M}
    n::Int
    lifted::AffinePhaseState{M}
end

const _BranchEvaluator = Union{_BranchSumEvaluator,_PostselectedEvaluator}

"""
    BranchSumState{M} <: AbstractPhasePolyState

Linear combination of `2^h` affine phase-polynomial branches produced by `h`
mid-circuit Hadamard gates (`H = (X + Z)/√2`), with optional trailing `final_h`
layer.  Exposes `sim.n`, `sim.plus`, `sim.final_h`, `sim.branches`, and `sim.coeff`.
"""
mutable struct BranchSumState{M} <: AbstractPhasePolyState
    const n::Int
    const plus::BigInt
    const final_h::BigInt
    const final_h_bits::BitVector
    const free_qubits::Vector{Int}
    const branches::Vector{MonomialState{M}}
    const coeff::Float64
    @atomic _eval::Union{Nothing,_BranchEvaluator}
    const _lock::ReentrantLock
end

function BranchSumState(n::Int, plus::BigInt, final_h::BigInt, final_h_bits::BitVector,
                        free_qubits::Vector{Int}, branches::Vector{MonomialState{M}},
                        coeff::Float64,
                        eval::Union{Nothing,_BranchEvaluator} = nothing) where {M}
    return BranchSumState{M}(
        n, plus, final_h, final_h_bits, free_qubits, branches, coeff,
        eval, ReentrantLock(),
    )
end

function Base.show(io::IO, sim::AffinePhaseState)
    m = length(sim.free_qubits)
    nterms = length(sim.state.phase)
    nrt = count(isodd, values(sim.state.phase))
    nfh = count_ones(sim.final_h)
    print(io, "AffinePhaseState(n=", sim.n, ", m=", m, ", phase_terms=", nterms)
    nrt > 0 && print(io, " (", nrt, " √T)")
    nfh > 0 && print(io, ", final_h=", nfh)
    print(io, ")")
end

function Base.show(io::IO, sim::BranchSumState)
    m = length(sim.free_qubits)
    nfh = count_ones(sim.final_h)
    print(io, "BranchSumState(n=", sim.n, ", m=", m, ", branches=", length(sim.branches))
    nfh > 0 && print(io, ", final_h=", nfh)
    print(io, ")")
end

# ---------------------------------------------------------------------
#  Monomial gate application
# ---------------------------------------------------------------------

@inline function _add_parity_phase!(s::MonomialState{M}, mask::M, flip::Bool, coeff::Int) where {M}
    c = mod(coeff, 16)
    c == 0 && return
    if iszero(mask)
        flip && (s.gp = mod(s.gp + 2 * c, 32))
        return
    end
    if flip
        s.gp = mod(s.gp + 2 * c, 32)
        c = mod(-c, 16)
    end
    newc = mod(Int(get(s.phase, mask, UInt8(0))) + c, 16)
    if newc == 0
        delete!(s.phase, mask)
    else
        s.phase[mask] = UInt8(newc)
    end
    return
end

# Apply a d-qubit diagonal phase gate with per-parity base coefficient `base_coeff`
# (in π/8 units mod 16) using exact inclusion-exclusion over the active parity rows.
# Deterministic controls (mask == 0) simplify immediately: any 0-control makes the gate
# a no-op, while each 1-control reduces arity by 1 and doubles the base coefficient.
function _add_diagonal_phase!(s::MonomialState{M}, base_coeff::Int, qs::Vector{Int}) where {M}
    d = length(qs)
    if d == 1
        p = s.rows[qs[1]]
        _add_parity_phase!(s, p.mask, p.flip, base_coeff)
        return
    end

    active = AffineParity{M}[]
    sizehint!(active, d)
    for q in qs
        p = s.rows[q]
        if iszero(p.mask)
            p.flip || return   # identically 0 control => identity gate
        else
            push!(active, p)
        end
    end

    d_eff = length(active)
    if d_eff == 0
        # All controls are identically 1: full gate angle is 2^{d-1} * base_coeff * (π/8)
        # = (base_coeff << d) * (π/16).
        s.gp = mod(s.gp + (base_coeff << d), 32)
        return
    end

    u_eff = mod(base_coeff << (d - d_eff), 16)
    u_eff == 0 && return
    for sub in 1:((1 << d_eff) - 1)
        mask = zero(M)
        flip = false
        for i in 1:d_eff
            if ((sub >> (i - 1)) & 1) == 1
                mask = mask ⊻ active[i].mask
                flip = flip ⊻ active[i].flip
            end
        end
        c = isodd(count_ones(sub)) ? u_eff : mod(-u_eff, 16)
        _add_parity_phase!(s, mask, flip, c)
    end
    return
end

function apply!(s::MonomialState{M}, g::Symbol, qs::Vector{Int}) where {M}
    if g === :I
        return s
    elseif g === :X
        q = qs[1]
        r = s.rows[q]
        s.rows[q] = AffineParity{M}(r.mask, !r.flip)
    elseif g === :Y
        # Y = i · X · Z: apply Z, then X, then global phase i = e^{i 8π/16}.
        q = qs[1]
        r = s.rows[q]
        _add_parity_phase!(s, r.mask, r.flip, 8)
        s.rows[q] = AffineParity{M}(r.mask, !r.flip)
        s.gp = mod(s.gp + 8, 32)
    elseif g === :CX
        ctl, tgt = qs[1], qs[2]
        s.rows[tgt] = xorpar(s.rows[tgt], s.rows[ctl])
    elseif g === :SWAP
        i, j = qs[1], qs[2]
        s.rows[i], s.rows[j] = s.rows[j], s.rows[i]
    elseif g === :GP
        s.gp = mod(s.gp + qs[1], 32)
    else
        u = get(DIAGONAL_PHASE, g, 0)
        u != 0 || error("internal error: gate $g is not monomial and cannot be applied")
        _add_diagonal_phase!(s, u, qs)
    end
    return s
end

# Compact `s.phase` into parallel flat vectors for allocation-free inner loops.
function _compact_phase(s::MonomialState{M}) where {M}
    L = length(s.phase)
    masks = Vector{M}(undef, L)
    coeffs = Vector{UInt8}(undef, L)
    i = 1
    for (mask, c) in s.phase
        @inbounds masks[i] = mask
        @inbounds coeffs[i] = c
        i += 1
    end
    return masks, coeffs
end

# Evaluate φ(x) in π/8 units (mod 16) using pre-compacted phase vectors.
@inline function _phase_at(masks::Vector{M}, coeffs::Vector{UInt8}, x::M) where {M}
    ph = 0
    @inbounds for i in eachindex(masks)
        parity_and(masks[i], x) && (ph += Int(coeffs[i]))
    end
    return ph
end

# ---------------------------------------------------------------------
#  GF(2) linear algebra over M-bit masks
# ---------------------------------------------------------------------

# Factorize the `n × m` full-column-rank matrix `A` (rows = `rows[q].mask`) into:
# - `pivot_qubits`: `m` row indices whose submatrix `A_P` is invertible;
# - `inv_cols`: columns of `A_P^{-1}`, so `a' = A_P^{-1} a_P` is simply
#   `⊻_{j : a[pivot_qubits[j]] == 1} inv_cols[j]`;
# - `nonpivot_qubits`: the remaining `n - m` rows checked for consistency `A a' == a`.
function _gf2_pivot_factorization(rows::Vector{AffineParity{M}}, m::Int) where {M}
    n = length(rows)
    m == 0 && return Int[], M[], collect(1:n)

    if m == n
        pivot_qubits = collect(1:n)
        nonpivot_qubits = Int[]
    else
        work = M[r.mask for r in rows]
        perm = collect(1:n)
        for col in 1:m
            piv = 0
            for r in col:n
                if hasbit(work[r], col)
                    piv = r
                    break
                end
            end
            piv == 0 && error("internal error: affine map does not have full column rank $m")
            if piv != col
                work[col], work[piv] = work[piv], work[col]
                perm[col], perm[piv] = perm[piv], perm[col]
            end
            prow = work[col]
            for r in (col + 1):n
                hasbit(work[r], col) && (work[r] = work[r] ⊻ prow)
            end
        end
        pivot_qubits = perm[1:m]
        nonpivot_qubits = perm[(m + 1):n]
    end

    mat = M[rows[q].mask for q in pivot_qubits]
    inv_rows = M[ebit(M, i) for i in 1:m]
    for col in 1:m
        piv = 0
        for r in col:m
            if hasbit(mat[r], col)
                piv = r
                break
            end
        end
        piv == 0 && error("internal error: pivot submatrix is singular")
        if piv != col
            mat[col], mat[piv] = mat[piv], mat[col]
            inv_rows[col], inv_rows[piv] = inv_rows[piv], inv_rows[col]
        end
        mrow = mat[col]
        irow = inv_rows[col]
        for r in 1:m
            if r != col && hasbit(mat[r], col)
                mat[r] = mat[r] ⊻ mrow
                inv_rows[r] = inv_rows[r] ⊻ irow
            end
        end
    end

    inv_cols = fill(zero(M), m)
    for r in 1:m
        for_each_bit(inv_rows[r]) do c
            inv_cols[c] = setbit(inv_cols[c], r)
        end
    end
    return pivot_qubits, inv_cols, nonpivot_qubits
end

# Solve the GF(2) linear system `{⟨rows[i], x⟩ = rhs[i]}` for `x ∈ {0,1}^m`.
# Returns `(feasible, x0, basis)`: a particular solution `x0` and a basis of the
# homogeneous kernel, all as `M`-bit masks.
function _solve_gf2(rows::Vector{M}, rhs::Vector{Bool}, m::Int) where {M}
    nr = length(rows)
    coefs = copy(rows)
    rh = copy(rhs)
    used = falses(nr)
    pivot_row = zeros(Int, m)

    for col in 1:m
        pr = 0
        for i in 1:nr
            if !used[i] && hasbit(coefs[i], col)
                pr = i
                break
            end
        end
        pr == 0 && continue
        used[pr] = true
        pivot_row[col] = pr
        prow = coefs[pr]
        prhs = rh[pr]
        for i in 1:nr
            if i != pr && hasbit(coefs[i], col)
                coefs[i] = coefs[i] ⊻ prow
                rh[i] = rh[i] ⊻ prhs
            end
        end
    end

    for i in 1:nr
        if iszero(coefs[i]) && rh[i]
            return false, zero(M), M[]
        end
    end

    x0 = zero(M)
    for col in 1:m
        pr = pivot_row[col]
        if pr != 0 && rh[pr]
            x0 = setbit(x0, col)
        end
    end

    basis = M[]
    for f in 1:m
        pivot_row[f] != 0 && continue
        vec = ebit(M, f)
        for col in 1:m
            pr = pivot_row[col]
            if pr != 0 && hasbit(coefs[pr], f)
                vec = setbit(vec, col)
            end
        end
        push!(basis, vec)
    end
    return true, x0, basis
end
