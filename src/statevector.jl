# Sparse statevector materialisation.

function _check_statevector_basis(n::Int)
    n < Sys.WORD_SIZE - 1 ||
        error("statevector length 2^$n exceeds Int; use amplitude for larger n, or expect on an AffinePhaseState")
end

function _statevector_branch(s::MonomialState{M}, max_nonzeros::Integer, n::Int = s.n) where {M}
    _check_statevector_basis(n)
    m = s.m
    (big(1) << m) <= max_nonzeros ||
        error("the statevector has 2^$m nonzero amplitudes, exceeding max_nonzeros=$max_nonzeros")

    m < Sys.WORD_SIZE - 1 || error("2^$m statevector paths exceed the supported Int index range")
    # All active input bits fit in one word, including any lifted inputs.
    row_masks = UInt64[s.rows[q].mask.c[1] for q in 1:n]
    row_flips = Bool[s.rows[q].flip for q in 1:n]
    masks, coeffs = _compact_phase(s)
    phase_masks = UInt64[mk.c[1] for mk in masks]

    nz = 1 << m
    idxs = Vector{Int}(undef, nz)
    vals = Vector{ComplexF64}(undef, nz)
    gp_phase = cispi(s.gp / 16)
    nrm = gp_phase * ldexp(isodd(m) ? _INV_SQRT2 : 1.0, -(m >> 1))

    @inbounds for i in 0:(nz - 1)
        x = UInt64(i)
        label = 0
        for q in 1:n
            bit = isodd(count_ones(row_masks[q] & x)) ⊻ row_flips[q]
            bit && (label |= 1 << (q - 1))
        end
        ph = 0
        for k in eachindex(phase_masks)
            isodd(count_ones(phase_masks[k] & x)) && (ph += Int(coeffs[k]))
        end
        idxs[i + 1] = label + 1
        vals[i + 1] = nrm * _CIS_PI8[(ph & 15) + 1]
    end
    return sparsevec(idxs, vals, 1 << n)
end

# Omitting auxiliary output bits makes sparsevec sum all paths reaching
# each data string, implementing the unnormalised plus projections.
function _phi_statevector(sim::ContractionState; max_nonzeros::Integer = 1 << 24)
    return dropzeros!(_statevector_branch(sim.state, max_nonzeros, sim.n))
end

# Pre-`final_h` statevector |φ⟩ (also used by `_BranchSumEvaluator`).
function _phi_statevector(sim::AffinePhaseState; max_nonzeros::Integer = 1 << 24)
    return _statevector_branch(sim.state, max_nonzeros)
end

function _phi_statevector(sim::BranchSumState; max_nonzeros::Integer = 1 << 24)
    _check_statevector_basis(sim.n)
    acc = spzeros(ComplexF64, 1 << sim.n)
    for st in sim.branches
        acc += sim.coeff * _statevector_branch(st, max_nonzeros)
        dropzeros!(acc)
        nnz(acc) <= max_nonzeros || error(
            "the branch-sum statevector has $(nnz(acc)) nonzero amplitudes, exceeding max_nonzeros=$max_nonzeros")
    end
    return acc
end

# Apply a trailing Hadamard layer on mask `fh` qubit-by-qubit via a sparse butterfly,
# cancelling exact zeros at each step and enforcing `max_nonzeros` throughout.
function _apply_final_h_sparse(ψ::SparseVector{ComplexF64,Int}, fh_bits::BitVector;
                               max_nonzeros::Integer = 1 << 24)
    any(fh_bits) || return ψ
    idx, val = findnz(ψ)
    cur = Dict{Int,ComplexF64}()
    sizehint!(cur, length(idx))
    @inbounds for k in eachindex(idx)
        iszero(val[k]) && continue
        cur[idx[k] - 1] = val[k]
    end

    cap_hint = Int(min(max_nonzeros, typemax(Int)))
    for q in eachindex(fh_bits)
        @inbounds fh_bits[q] || continue
        bit = 1 << (q - 1)
        nxt = Dict{Int,ComplexF64}()
        doubled = length(cur) <= (typemax(Int) >> 1) ? 2 * length(cur) : typemax(Int)
        sizehint!(nxt, min(doubled, cap_hint))
        for (w, v) in cur
            w0 = w & ~bit
            if w == w0
                v1 = get(cur, w0 | bit, ComplexF64(0.0))
                a0 = (v + v1) * _INV_SQRT2
                a1 = (v - v1) * _INV_SQRT2
                !iszero(a0) && (nxt[w0] = a0)
                !iszero(a1) && (nxt[w0 | bit] = a1)
            elseif !haskey(cur, w0)
                vr = v * _INV_SQRT2
                nxt[w0] = vr
                nxt[w] = -vr
            end
            length(nxt) <= max_nonzeros || error(
                "applying final_h expanded the statevector past max_nonzeros=$max_nonzeros")
        end
        cur = nxt
    end

    n_out = length(cur)
    out_idx = Vector{Int}(undef, n_out)
    out_val = Vector{ComplexF64}(undef, n_out)
    k = 1
    @inbounds for (w, v) in cur
        out_idx[k] = w + 1
        out_val[k] = v
        k += 1
    end
    return sparsevec(out_idx, out_val, length(ψ))
end

"""
    statevector(sim; max_nonzeros = 1 << 24) -> SparseVector{ComplexF64,Int}

Materialise the simulated state as a sparse vector of length `2^sim.n` (with
qubit 1 in the least significant bit).

A single affine-phase branch before `final_h` has exactly `2^m` nonzeros, where
`m` is the number of qubits with an odd count of leading `H` gates.  Mid-circuit
`H` branch sums and a `final_h` layer can change the support; `max_nonzeros`
guards each branch, the accumulated branch sum, and every qubit step of `final_h`.
For a [`ContractionState`](@ref) with `h` internal Hadamards, `max_nonzeros` also
limits the `2^(m+h)` paths before merging identical data outputs.

Use [`expect`](@ref) or [`single_qubit_expectations`](@ref) when you only need
Pauli expectations (single-branch states never materialise the statevector), or
[`amplitude`](@ref) to read an individual post-`final_h` amplitude `⟨w|ψ⟩`.
"""
function statevector(sim::AbstractPhasePolyState; max_nonzeros::Integer = 1 << 24)
    _check_positive_int(max_nonzeros, "max_nonzeros")
    ψ = _phi_statevector(sim; max_nonzeros = max_nonzeros)
    return _apply_final_h_sparse(ψ, sim.final_h_bits; max_nonzeros = max_nonzeros)
end
