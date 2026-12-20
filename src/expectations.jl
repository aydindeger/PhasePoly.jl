# Pauli expectations for affine-phase and branch-sum states.
#
# For a single affine-phase branch |φ⟩ = 2^{-m/2} Σ_x e^{i φ(x)} |A x ⊕ b⟩,
# a Pauli observable P = i^{#(a∧c)} X_a Z_c satisfies:
#
#     ⟨φ| X_a Z_c |φ⟩ = 2^{-m} Σ_{x ∈ {0,1}^m} e^{i (φ(x) - φ(x ⊕ a'))} (-1)^{⟨u, x⟩ ⊕ b_c}
#
# when `A a' = a` has a solution `a' ∈ {0,1}^m` (and 0 otherwise), where
# `u = Aᵀ c` and `b_c = ⟨b, c⟩`.
#
# With `φ(x) = (π/8) Σ_α (2 e_α + o_α) ⟨α, x⟩` in canonical single-parity form:
# - Every term with `⟨α, a'⟩ = 0` cancels identically.
# - Each surviving even term (`e_α ∈ 1..7`) contributes `(π/2) e_α ⟨α, x⟩ - (π/4) e_α`,
#   which is already quadratic over Z_4.
# - For many surviving terms, first try summing over binary parity relations
#   using _parity_sum, then look for pairs with a common XOR. If both fail,
#   contract 20 or more surviving parities and expand smaller sets as follows.
# - Each surviving √T term (`o_α = 1`) contributes `(π/4) ⟨α, x⟩ - π/8`, branched
#   via `e^{i (π/4) b} = (1/2) Σ_{y ∈ {0,1}} (1 + (-1)^y ζ_8) (-1)^{y b}`, which
#   shifts only the linear vector `v` (by +2 mod 4) without altering `U`.
#
# A trailing `final_h` layer is folded in by conjugating the measured Pauli
# (`X ↔ Z`, `Y ↦ -Y`) before evaluation.

const _ZETA8 = _CIS_PI4[2]               # e^{i π/4}
const _ONE_PLUS_ZETA8 = 1.0 + _ZETA8
const _ONE_MINUS_ZETA8 = 1.0 - _ZETA8

# Carry a common power of two through products, paired sectors and auxiliary
# projections. Only the complete expectation should round to a subnormal.
# Even 2^h terms of magnitude 2^512 fit in Float64 for every supported h.
const _PAULI_SCALE = 512

function _build_evaluator(sim::AffinePhaseState{M}) where {M}
    s = sim.state
    pivot_qubits, inv_cols, nonpivot_qubits = _gf2_pivot_factorization(s.rows, s.m)

    even_masks = M[]
    even_coeffs = UInt8[]
    roott_masks = M[]
    for (mask, c_u8) in s.phase
        c = Int(c_u8)
        if isodd(c)
            push!(roott_masks, mask)
            e = (c - 1) >> 1
            if e != 0
                push!(even_masks, mask)
                push!(even_coeffs, UInt8(e))
            end
        else
            e = c >> 1
            e != 0 && (push!(even_masks, mask); push!(even_coeffs, UInt8(e)))
        end
    end

    return _SingleBranchEvaluator{M}(
        sim.n, s.m, s, pivot_qubits, inv_cols, nonpivot_qubits,
        even_masks, even_coeffs, roott_masks,
    )
end

function _build_evaluator(sim::BranchSumState)
    ψ = _phi_statevector(sim)
    idx, val = findnz(ψ)
    amp = Dict{Int,ComplexF64}()
    sizehint!(amp, length(idx))
    @inbounds for k in eachindex(idx)
        amp[idx[k]] = val[k]
    end
    return _BranchSumEvaluator(sim.n, idx, val, amp)
end

function _get_evaluator(sim::AbstractPhasePolyState)
    ev = @atomic :acquire sim._eval
    ev !== nothing && return ev
    return Base.@lock sim._lock begin
        cached = @atomic :monotonic sim._eval
        if cached === nothing
            cached = _build_evaluator(sim)
            @atomic :release sim._eval = cached
        end
        cached
    end
end

# Compute `real(im^k * z)` without allocating or complex multiplication.
@inline function _real_ipow(k::Int, z::ComplexF64)
    r = k & 3
    r == 0 && return real(z)
    r == 1 && return -imag(z)
    r == 2 && return -real(z)
    return imag(z)
end

# Try to absorb the quadratic Z4 phase into the t surviving parity angles.
# Let B[i,j] be bit i of parity j. Adding i^parity_j toggles its diagonal
# and every pair in its support. Solve B diag(p) B' = U + diag(v) over GF(2).
# The leftover even linear coefficients give a single Pauli sign character.
function _fit_quadratic(B::Vector{T}, v, U, t) where {T}
    rows = T[]
    rhs = Bool[]
    for i in eachindex(B)
        if iszero(B[i])
            (isodd(v[i]) || !iszero(U[i])) && return nothing
            continue
        end
        for j in 1:i
            pair = B[i] & B[j]
            bit = i == j ? isodd(v[i]) : hasbit(U[i], j)
            if iszero(pair)
                bit && return nothing  # unmatched quadratic term: use Gauss sums
            else
                push!(rows, pair)
                push!(rhs, bit)
            end
        end
    end
    ok, p, _ = _solve_gf2(rows, rhs, t)
    return ok ? p : nothing
end

function _parity_sum(survs, v, U, k8, ::Type{T}, scale_exp::Int = 0) where {T}
    m, t = length(v), length(survs)
    # A pure sign has p=0. Only Bz=r is needed, even for wide registers.
    needs_fit = any(isodd, v) || !all(iszero, U)
    equations = needs_fit ? m * (m + 1) ÷ 2 : m
    # Allow up to 32 MiB of raw equation and kernel masks.
    (equations + t) * cld(t, 64) <= 2^22 || return nothing

    B = fill(zero(T), m)
    for (j, mask) in enumerate(sort(survs))
        for_each_bit(mask) do i
            B[i] = setbit(B[i], j)
        end
    end
    p = needs_fit ? _fit_quadratic(B, v, U, t) : zero(T)
    p === nothing && return nothing

    # For theta_j = (1 + 2p_j) pi/8, the parity contributes
    # cos(theta_j) - i sin(theta_j) (-1)^parity_j. Averaging over inputs
    # retains exactly the choices z satisfying Bz = residual sign mask.
    residual = [isodd((Int(v[i]) - count_ones(B[i] & p)) ÷ 2) for i in eachindex(B)]
    ok, offset, kernel = _solve_gf2(B, residual, t)
    ok || return 0.0 + 0.0im
    return _sum_parity_weights(p, offset, kernel, t, k8, scale_exp)
end

function _sum_parity_weights(p, offset, kernel::Vector{T}, t, k8, scale_exp) where {T}
    # Disjoint relations can be summed independently after fixing the others.
    # This includes a few global checks plus many independent local checks.
    occupied = zero(T)
    groups = Vector{Int}[]
    coupled = T[]
    for h in sort!(kernel; by=count_ones)
        if iszero(h & occupied)
            push!(groups, bitlist(h, t))
            occupied = occupied | h
        else
            push!(coupled, h)
        end
    end
    # Bound speculative work. A failed shortcut leaves the Gauss path intact.
    length(coupled) > 16 && return nothing
    singles = [j for j in 1:t if !hasbit(occupied, j)]
    angles = [_CIS_PI8[hasbit(p, j) ? 4 : 2] for j in 1:t]
    weight(j, b) = b ? complex(0.0, -imag(angles[j])) : complex(real(angles[j]))
    total = 0.0 + 0.0im
    for y in 0:((1 << length(coupled)) - 1)
        z = offset
        for (i, h) in enumerate(coupled)
            isodd(y >> (i - 1)) && (z = z ⊻ h)
        end
        term = ComplexF64(ldexp(1.0, _PAULI_SCALE))
        for j in singles
            term *= weight(j, hasbit(z, j))
        end
        for group in groups
            a = b = term
            for j in group
                bit = hasbit(z, j)
                a *= weight(j, bit)
                b *= weight(j, !bit)
            end
            term = a + b
        end
        total += term
    end
    # Absorbing i^parity shifts the constant by +pi/4 for each selected mask.
    phase = _CIS_PI4[mod(k8 + count_ones(p), 8) + 1]
    return _normalize_sum(phase * total, 2 * (_PAULI_SCALE - scale_exp))
end

function _gauss_sector!(a::Vector{UInt8}, B::Vector{M}, active::BitVector,
                        k::Int, f::M, sign::Int) where {M}
    plain = _eval_gauss_z4!(copy(a), copy(B), active, k, _PAULI_SCALE)
    _add_linear_parity!(a, B, 2, f)
    signed = _eval_gauss_z4!(a, B, active, k, _PAULI_SCALE)
    return (plain + sign * signed) / 2
end

# If translation by a nonzero mask f permutes the odd masks, they occur in
# pairs (u, u ⊻ f). Their combined factor is 1 on f(x)=1 and exp(-iπ/4)i^u
# on f(x)=0. Project onto these two sectors with (1 ± (-1)^f)/2.
function _paired_parity_sum(survs::Vector{M}, v::Vector{UInt8}, U::Vector{M},
                            k8::Int, scale_exp::Int = 0) where {M}
    isodd(length(survs)) && return nothing
    masks = Set(survs)
    for j in 2:length(survs)
        f = survs[1] ⊻ survs[j]
        all(u -> (u ⊻ f) in masks, survs) || continue

        active = BitVector(undef, length(v))
        sec1 = _gauss_sector!(copy(v), copy(U), active, k8, f, -1)
        for u in survs
            isless(u, u ⊻ f) && _add_linear_parity!(v, U, 1, u)
        end
        total = sec1 + _gauss_sector!(v, U, active, k8 - length(survs) ÷ 2, f, 1)
        return _normalize_sum(total, 2 * (_PAULI_SCALE - scale_exp))
    end
    return nothing
end

function _eval_pauli(ev::_SingleBranchEvaluator{M}, x_bits::BitVector, z_bits::BitVector,
                     n_y::Int, fh_sign::Int, scale_exp::Int = 0)::Float64 where {M}
    # Solve A a' = a on the m pivot rows, then verify consistency on non-pivot rows.
    ap = zero(M)
    @inbounds for j in 1:ev.m
        x_bits[ev.pivot_qubits[j]] && (ap = ap ⊻ ev.inv_cols[j])
    end
    @inbounds for q in ev.nonpivot_qubits
        parity_and(ev.state.rows[q].mask, ap) == x_bits[q] || return 0.0
    end

    # Compute u = Aᵀ c and b_c = ⟨b, c⟩.
    u = zero(M)
    bc = false
    @inbounds for q in 1:ev.n
        if z_bits[q]
            r = ev.state.rows[q]
            u = u ⊻ r.mask
            bc = bc ⊻ r.flip
        end
    end

    # Pure Z-type observable (a' = 0): phases cancel identically and
    # 2^{-m} Σ_x (-1)^{⟨u, x⟩ ⊕ b_c} = (-1)^{b_c} · 1[u = 0].
    if iszero(ap)
        return iszero(u) ? ldexp(Float64(fh_sign * (bc ? -1 : 1)), scale_exp) : 0.0
    end

    # Assemble the Z_4 quadratic form `(v, U, k8)` over the `m` free variables.
    v = zeros(UInt8, ev.m)
    U = fill(zero(M), ev.m)
    k8 = bc ? 4 : 0

    for_each_bit(u) do j
        @inbounds v[j] = (v[j] + UInt8(2)) & UInt8(3)
    end
    @inbounds for i in eachindex(ev.even_masks)
        α = ev.even_masks[i]
        if parity_and(α, ap)
            e = Int(ev.even_coeffs[i])
            k8 -= e
            _add_linear_parity!(v, U, e, α)
        end
    end
    k8 = mod(k8, 8)

    # Collect surviving √T parities (level 4).
    survs = M[]
    @inbounds for α in ev.roott_masks
        parity_and(α, ap) && push!(survs, α)
    end

    teff = length(survs)
    # Try the cheaper parity sums before eliminating variables.
    if teff >= 8
        result = _parity_sum(survs, v, U, k8, mask_type(teff), scale_exp)
        if result === nothing
            # A bit appearing only in (-1)^x averages to zero. This also
            # removes auxiliary X terms that cannot affect the observable.
            covered = reduce(|, survs)
            for i in eachindex(v)
                v[i] == 2 && iszero(U[i]) && !hasbit(covered, i) && return 0.0
            end
            result = _paired_parity_sum(survs, v, U, k8, scale_exp)
        end
        if result !== nothing
            return Float64(fh_sign) * _real_ipow(n_y, result) + 0.0
        end
        # Avoid a million or more explicit Gauss sums after the cheap tests.
        if teff >= 20
            return _contract_pauli(ev.state, z_bits, n_y, fh_sign, ap, M[], _DEFAULT_WIDTH, scale_exp)
        end
    end

    active = BitVector(undef, ev.m)
    if isempty(survs)
        raw = _eval_gauss_z4!(v, U, active, k8, scale_exp)
    else
        v_buf = Vector{UInt8}(undef, ev.m)
        U_buf = Vector{M}(undef, ev.m)
        acc = ComplexF64(0.0)
        # All shifts preserve U and v mod 2, hence every nonzero Gauss
        # sum has the same magnitude. Apply it once after summing phases.
        scale = 0
        for y in 0:((1 << teff) - 1)
            fac = ComplexF64(1.0)
            shift = zero(M)
            @inbounds for jj in 1:teff
                if ((y >> (jj - 1)) & 1) == 1
                    fac *= _ONE_MINUS_ZETA8
                    shift = shift ⊻ survs[jj]
                else
                    fac *= _ONE_PLUS_ZETA8
                end
            end
            copyto!(v_buf, v)
            copyto!(U_buf, U)
            for_each_bit(shift) do j
                @inbounds v_buf[j] = (v_buf[j] + UInt8(2)) & UInt8(3)
            end
            nonzero, half_pow2, phase8 = _gauss_z4_exact!(v_buf, U_buf, active, k8)
            if nonzero
                scale = half_pow2
                acc += fac * _CIS_PI4[phase8 + 1]
            end
        end
        raw = _normalize_sum(_CIS_PI8[mod(-teff, 16) + 1] * acc, scale + 2 * (teff - scale_exp))
    end

    return Float64(fh_sign) * _real_ipow(n_y, raw) + 0.0
end

# Each auxiliary |+⟩ projection contributes (I+X)/2 to the probability.
# Its success probability is 1/2, so the normalized expectation is the
# sum over all auxiliary X subsets, with no additional factor.
function _eval_pauli(ev::_PostselectedEvaluator, x_bits::BitVector, z_bits::BitVector,
                     n_y::Int, fh_sign::Int)::Float64
    lifted = _get_evaluator(ev.lifted)
    h = lifted.n - ev.n
    x = vcat(x_bits, falses(h))
    z = vcat(z_bits, falses(h))
    total = 0.0
    for subset in 0:((1 << h) - 1)
        for j in 1:h
            x[ev.n + j] = isodd(subset >> (j - 1))
        end
        total += _eval_pauli(lifted, x, z, n_y, fh_sign, _PAULI_SCALE)
    end
    return total * ldexp(1.0, -_PAULI_SCALE) + 0.0
end

function _eval_pauli(ev::_BranchSumEvaluator, x_bits::BitVector, z_bits::BitVector,
                     n_y::Int, fh_sign::Int)::Float64
    ai = 0
    ci = 0
    @inbounds for q in 1:ev.n
        x_bits[q] && (ai |= 1 << (q - 1))
        z_bits[q] && (ci |= 1 << (q - 1))
    end

    if ai == 0
        acc_z = 0.0
        @inbounds for k in eachindex(ev.idx)
            w = ev.idx[k] - 1
            sgn = isodd(count_ones(w & ci)) ? -1.0 : 1.0
            acc_z += abs2(ev.val[k]) * sgn
        end
        return Float64(fh_sign) * acc_z + 0.0
    end

    acc = ComplexF64(0.0)
    @inbounds for k in eachindex(ev.idx)
        w = ev.idx[k] - 1
        wa = w ⊻ ai
        v_other = get(ev.amp, wa + 1, ComplexF64(0.0))
        iszero(v_other) && continue
        sgn = isodd(count_ones(wa & ci)) ? -1.0 : 1.0
        acc += conj(ev.val[k]) * v_other * sgn
    end
    return Float64(fh_sign) * _real_ipow(n_y, acc) + 0.0
end

# ---------------------------------------------------------------------
#  Pauli input parsing & final-H conjugation
# ---------------------------------------------------------------------

@inline function _pauli_char(op)
    if op isa Char
        ch = uppercase(op)
    elseif op isa Union{Symbol,AbstractString}
        s = strip(string(op))
        length(s) == 1 ||
            throw(ArgumentError("bad Pauli operator '$op' (use I, X, Y or Z)"))
        ch = uppercase(first(s))
    else
        throw(ArgumentError("bad Pauli operator '$op' (use I, X, Y or Z)"))
    end
    ch in ('I', 'X', 'Y', 'Z') ||
        throw(ArgumentError("bad Pauli operator '$op' (use I, X, Y or Z)"))
    return ch
end

@inline function _record_pauli!(x_bits::BitVector, z_bits::BitVector,
                                ch::Char, q::Int, fhq::Bool)
    if ch == 'X'
        fhq ? (z_bits[q] = true) : (x_bits[q] = true)
        return 0, 1
    elseif ch == 'Z'
        fhq ? (x_bits[q] = true) : (z_bits[q] = true)
        return 0, 1
    elseif ch == 'Y'
        x_bits[q] = true
        z_bits[q] = true
        return 1, (fhq ? -1 : 1)
    end
    return 0, 1
end

"""
    expect(sim, pauli) -> Float64

Expectation value `⟨P⟩` of a Pauli observable `P` in the simulated state.

`pauli` may be a length-`n` string such as `"XIZY"` (case-insensitive), a single
term such as `("X", 1)` or `(:Y, 2)`, or an iterable of terms such as
`[("X", 1), ("Z", 3)]` (unlisted qubits act as `I`).  Each qubit may occur at most
once in a term list; the list specifies a tensor product, not a sequence of Pauli
multiplications.

For an [`AffinePhaseState`](@ref), the evaluator caches the affine factorization.
If the parity shortcuts fail, fewer than 20 surviving odd parities use explicit
Gauss sums. Larger sets use contraction with a width limit of 16.
These calculations avoid materialising a statevector.

For a [`BranchSumState`](@ref)
with `h` internal Hadamards, the evaluator normally caches the sparse sum before
`final_h`. If the register exceeds the index limit or the branches together
cover more than `2^24` distinct basis states before interference, it sums
`2^h` single-branch Pauli expectations using auxiliary qubits.

For a [`ContractionState`](@ref), each query solves the data constraints and
sums all auxiliary contributions jointly. An error reports when the greedy
elimination exceeds `max_width`. Set this limit when calling [`simulate`](@ref).
"""
function expect(sim::AbstractPhasePolyState, pauli::AbstractString)
    n = sim.n
    length(pauli) == n ||
        throw(ArgumentError("Pauli string length $(length(pauli)) != total qubits n=$n"))
    fh_bits = sim.final_h_bits
    has_fh = !iszero(sim.final_h)
    x_bits = falses(n)
    z_bits = falses(n)
    n_y = 0
    fh_sign = 1
    q = 0
    for ch_raw in pauli
        q += 1
        ch = uppercase(ch_raw)
        ch in ('I', 'X', 'Y', 'Z') ||
            throw(ArgumentError("bad Pauli character '$ch_raw' (use I, X, Y or Z)"))
        fhq = has_fh && @inbounds(fh_bits[q])
        dy, ds = _record_pauli!(x_bits, z_bits, ch, q, fhq)
        n_y += dy
        fh_sign *= ds
    end
    return _eval_pauli(_get_evaluator(sim), x_bits, z_bits, n_y, fh_sign)
end

expect(sim::AbstractPhasePolyState, term::Union{Tuple{Any,Integer},Pair{<:Any,<:Integer}}) =
    expect(sim, (term,))

function expect(sim::AbstractPhasePolyState, ops)
    n = sim.n
    fh_bits = sim.final_h_bits
    has_fh = !iszero(sim.final_h)
    x_bits = falses(n)
    z_bits = falses(n)
    seen = falses(n)
    n_y = 0
    fh_sign = 1
    for op in ops
        op isa Union{Tuple,Pair,AbstractVector} && length(op) == 2 ||
            throw(ArgumentError("each Pauli term must be (op, qubit), got: $op"))
        ch = _pauli_char(op[1])
        q = _as_int_index(op[2], "Pauli qubit index")
        1 <= q <= n ||
            throw(ArgumentError("Pauli term on qubit $q is out of range 1:$n"))
        @inbounds seen[q] &&
            throw(ArgumentError("duplicate Pauli term on qubit $q; specify at most one operator per qubit"))
        @inbounds seen[q] = true
        fhq = has_fh && @inbounds(fh_bits[q])
        dy, ds = _record_pauli!(x_bits, z_bits, ch, q, fhq)
        n_y += dy
        fh_sign *= ds
    end
    return _eval_pauli(_get_evaluator(sim), x_bits, z_bits, n_y, fh_sign)
end

"""
    single_qubit_expectations(sim) -> (X, Y, Z)

Return `⟨X_q⟩`, `⟨Y_q⟩`, and `⟨Z_q⟩` for every qubit `q = 1:sim.n` as a
`NamedTuple` of `Vector{Float64}`s. Each Pauli obeys the same limits as
[`expect`](@ref). For a [`ContractionState`](@ref) each has its own elimination order.
"""
function single_qubit_expectations(sim::AbstractPhasePolyState)
    n = sim.n
    ev = _get_evaluator(sim)
    fh_bits = sim.final_h_bits
    has_fh = !iszero(sim.final_h)
    X = Vector{Float64}(undef, n)
    Y = Vector{Float64}(undef, n)
    Z = Vector{Float64}(undef, n)
    x_bits = falses(n)
    z_bits = falses(n)
    @inbounds for q in 1:n
        fhq = has_fh && fh_bits[q]

        x_bits[q] = true
        val_x = _eval_pauli(ev, x_bits, z_bits, 0, 1)
        z_bits[q] = true
        Y[q] = _eval_pauli(ev, x_bits, z_bits, 1, fhq ? -1 : 1)
        x_bits[q] = false
        val_z = _eval_pauli(ev, x_bits, z_bits, 0, 1)
        z_bits[q] = false

        X[q], Z[q] = fhq ? (val_z, val_x) : (val_x, val_z)
    end
    return (X = X, Y = Y, Z = Z)
end
