# Single-amplitude evaluator for the post-`final_h` state without building a statevector.
#
# For a branch |φ⟩ = e^{i θ_0} 2^{-m/2} Σ_{x ∈ {0,1}^m} e^{i φ(x)} |A x ⊕ b⟩
# followed by Hadamards on `fh`, the amplitude of computational basis state `w` is:
#
#   ⟨w|H_fh|φ⟩ = e^{i θ_0} 2^{-(m + |fh|)/2} Σ_{x : (A x ⊕ b)_q = w_q ∀q ∉ fh}
#                    (-1)^{⟨w_fh, (A x ⊕ b)_fh⟩} e^{i φ(x)}.
#
# Solving the linear GF(2) pinning equations over `x ∈ {0,1}^m` restricts `x` to an
# affine subspace `x_0 ⊕ span(basis)` of dimension `k = m - rank`, and the final-H
# sign simplifies to a single parity `⟨u_w, x⟩ ⊕ f_w` where `u_w = ⊕_{q ∈ fh, w_q = 1} A_q`.

function _parse_bitstring(w::Integer, n::Int)
    w isa Bool && throw(ArgumentError("amplitude bitstring must be an integer, string, or 0/1 vector, got Bool: $w"))
    !signbit(w) && (iszero(w) || ndigits(w, base = 2) <= n) ||
        throw(ArgumentError("amplitude bitstring integer $w is out of range for n=$n"))
    bits = falses(n)
    iszero(w) && return bits
    if w isa Base.BitInteger
        lim = min(n, 8 * sizeof(w))
        @inbounds for q in 1:lim
            ((w >> (q - 1)) & 1) == 1 && (bits[q] = true)
        end
    else
        @inbounds for q in 1:n
            hasbit(w, q) && (bits[q] = true)
        end
    end
    return bits
end

function _parse_bitstring(w::AbstractString, n::Int)
    length(w) == n ||
        throw(ArgumentError("amplitude bitstring length $(length(w)) does not match n=$n"))
    bits = falses(n)
    q = 0
    for ch in w
        q += 1
        if ch == '1'
            @inbounds bits[q] = true
        elseif ch != '0'
            throw(ArgumentError("amplitude bitstring entries must be 0 or 1, got '$ch'"))
        end
    end
    return bits
end

function _parse_bitstring(w, n::Int)
    w isa Union{Number,Char} &&
        throw(ArgumentError("amplitude bitstring must be an integer, string, or 0/1 collection, got $(typeof(w)): $w"))
    length(w) == n ||
        throw(ArgumentError("amplitude bitstring length $(length(w)) does not match n=$n"))
    bits = falses(n)
    q = 0
    for bit in w
        q += 1
        if bit === true || (bit isa Integer && bit == 1) || bit === '1'
            @inbounds bits[q] = true
        elseif !(bit === false || (bit isa Integer && bit == 0) || bit === '0')
            throw(ArgumentError("amplitude bitstring entries must be 0 or 1, got $bit"))
        end
    end
    return bits
end

# All branches have the same normalization, so apply it after summing them.
function _amplitude_sum(s::MonomialState{M}, fh_bits::BitVector, w::BitVector,
                        max_terms::Integer) where {M}
    rows = M[]
    rhs = Bool[]
    u_w = zero(M)
    f_w = false

    @inbounds for q in 1:s.n
        r = s.rows[q]
        if fh_bits[q]
            if w[q]
                u_w = u_w ⊻ r.mask
                f_w = f_w ⊻ r.flip
            end
        else
            push!(rows, r.mask)
            push!(rhs, w[q] ⊻ r.flip)
        end
    end

    feasible, x0, basis = _solve_gf2(rows, rhs, s.m)
    feasible || return ComplexF64(0.0)

    k = length(basis)
    (big(1) << k) <= max_terms || error(
        "amplitude requires 2^$k terms, exceeding max_terms=$max_terms; increase max_terms to override")
    k < Sys.WORD_SIZE - 1 ||
        error("2^$k amplitude terms exceed the supported Int index range")

    masks, coeffs = _compact_phase(s)
    gp_phase = cispi(s.gp / 16)
    if k == 0
        sgn = (parity_and(u_w, x0) ⊻ f_w) ? -1.0 : 1.0
        return sgn * _CIS_PI8[(_phase_at(masks, coeffs, x0) & 15) + 1] * gp_phase
    end

    # Opposite sixteenth roots differ by a sign. Count them in integers
    # so repeated terms and cancellations are exact before conversion.
    counts = zeros(Int, 8)
    x = x0
    @inbounds for step in 0:((1 << k) - 1)
        step > 0 && (x = x ⊻ basis[trailing_zeros(step) + 1])
        phase = _phase_at(masks, coeffs, x)
        negative = parity_and(u_w, x) ⊻ f_w ⊻ isodd(phase >> 3)
        counts[(phase & 7) + 1] += negative ? -1 : 1
    end
    acc = sum(counts[i] * _CIS_PI8[i] for i in 1:8)
    return acc * gp_phase
end

_amplitude_raw(sim::AffinePhaseState, wb::BitVector, max_terms::Integer) =
    _amplitude_sum(sim.state, sim.final_h_bits, wb, max_terms)

# Project auxiliary wires onto plus. Their additional H normalizations cancel
# the lift's success amplitude, leaving just the data final_h count below.
function _amplitude_raw(sim::ContractionState, wb::BitVector, max_terms::Integer)
    h = sim.state.n - sim.n
    return _amplitude_sum(sim.state, vcat(sim.final_h_bits, trues(h)), vcat(wb, falses(h)), max_terms)
end

function _amplitude_raw(sim::BranchSumState, wb::BitVector, max_terms::Integer)
    acc = ComplexF64(0.0)
    for st in sim.branches
        acc += _amplitude_sum(st, sim.final_h_bits, wb, max_terms)
    end
    return sim.coeff * acc
end

"""
    amplitude(sim, w; max_terms = 1 << 24) -> ComplexF64

Compute the single amplitude `⟨w|ψ⟩` of the simulated state (with any `final_h`
layer applied), without materialising the full statevector.

`w` specifies the computational basis state either as a non-negative integer
(`bit q - 1` = qubit `q`) or as a length-`n` string/vector of `0`/`1` entries
(entry `q` = qubit `q`).

Let `m` count the prepared plus bits and `r` be the binary rank of the data
constraints outside `final_h`. A feasible monomial branch sums `2^(m-r)` terms.
For a [`ContractionState`](@ref) with `h` internal Hadamards the auxiliary
inputs give `2^(m+h-r)` terms. `max_terms` caps this count before enumeration.
"""
function amplitude(sim::AbstractPhasePolyState, w; max_terms::Integer = 1 << 24)
    _check_positive_int(max_terms, "max_terms")
    wb = _parse_bitstring(w, sim.n)
    acc = _amplitude_raw(sim, wb, max_terms)
    return _normalize_sum(acc, length(sim.free_qubits) + count(sim.final_h_bits))
end
