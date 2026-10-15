# Single-amplitude reader for the post-final-H state.
#
# With a final Hadamard layer on `fh`, the amplitude of output `w` is
#   ⟨w|H_fh|φ⟩ = 2^{-(m+|fh|)/2} Σ_{x: (Ax⊕b)_q = w_q ∀q∉fh} (-1)^{w_fh·(Ax⊕b)_fh} e^{iφ(x)},
# where x ranges over the m free (|+>) variables.  The constraints from the non-H
# qubits are linear over GF(2): solving them restricts x to an affine subspace of
# dimension k = m − rank, so the sum has 2^k terms (k=0 for a fully pinned output,
# k=m for a final-H layer on every qubit).  For a degree ≤ 2 phase this subspace
# sum is a quadratic Gauss sum; here it is evaluated directly over the subspace, so
# the cost is 2^k regardless of degree.

# Output bitstring as a BigInt mask (bit q-1 = qubit q).  Accepts an integer or a
# length-n 0/1 vector / string.
function _wbits(w::Integer, n)
    wb = big(w)
    0 <= wb < (big(1) << n) ||
        error("amplitude bitstring integer $w is out of range for n=$n")
    wb
end

function _wbits(w::AbstractString, n)
    bits = collect(w)
    length(bits) == n ||
        error("amplitude bitstring length $(length(bits)) does not match n=$n")
    out = big(0)
    for q in 1:n
        bit = bits[q]
        if bit == '1'
            out |= ebit(q)
        elseif bit != '0'
            error("amplitude bitstring entries must be 0 or 1, got '$bit'")
        end
    end
    out
end

function _wbits(w, n)
    length(w) == n ||
        error("amplitude bitstring length $(length(w)) does not match n=$n")
    out = big(0)
    for q in 1:n
        bit = w[q]
        if bit === true || bit == 1 || bit == '1'
            out |= ebit(q)
        elseif !(bit === false || bit == 0 || bit == '0')
            error("amplitude bitstring entries must be 0 or 1, got $bit")
        end
    end
    out
end

# Solve the GF(2) system {⟨row, x⟩ = rhs} over the free variables (bit positions in
# `freebits`).  Returns (feasible, x0, basis): a particular solution x0 and a basis
# of the solution subspace's free directions, all as BigInt masks over free bits.
function _solve_gf2(rows, rhs, freebits)
    coefs = collect(rows)
    rh = collect(rhs)
    nr = length(coefs)
    pivotbit = Int[]
    pivotrow = Int[]
    used = falses(nr)
    for b in freebits
        pr = findfirst(i -> !used[i] && ((coefs[i] >> (b - 1)) & 1 == 1), 1:nr)
        pr === nothing && continue
        used[pr] = true
        push!(pivotbit, b)
        push!(pivotrow, pr)
        for i in 1:nr
            if i != pr && ((coefs[i] >> (b - 1)) & 1 == 1)
                coefs[i] ⊻= coefs[pr]
                rh[i] = rh[i] ⊻ rh[pr]
            end
        end
    end
    for i in 1:nr
        coefs[i] == 0 && rh[i] && return (false, big(0), BigInt[])
    end

    x0 = big(0)
    for (k, b) in enumerate(pivotbit)
        rh[pivotrow[k]] && (x0 |= ebit(b))
    end
    pivotset = Set(pivotbit)
    basis = BigInt[]
    for f in freebits
        f in pivotset && continue
        vec = ebit(f)
        for (k, b) in enumerate(pivotbit)
            ((coefs[pivotrow[k]] >> (f - 1)) & 1 == 1) && (vec |= ebit(b))
        end
        push!(basis, vec)
    end
    (true, x0, basis)
end

# φ(x) for an affine phase state, in π/8 units (mod 16).
function _phase_at(s, x)
    ph = 0
    for t in s.phase
        on = true
        for par in t.pars
            parityb(par.mask & x) ⊻ par.flip || (on = false; break)
        end
        on && (ph += t.coeff)
    end
    ph
end

function _amplitude_state(s, n, plus, fh, w; max_terms::Integer)
    free = bitlist(plus, n)
    m = length(free)
    A = amat(s)
    b = bvec(s)

    rows = BigInt[]
    rhs = Bool[]
    for q in 1:n
        (fh >> (q - 1)) & 1 == 1 && continue          # H'd qubits are not constrained
        push!(rows, A[q] & plus)                       # parity over the free variables
        push!(rhs, (((w >> (q - 1)) & 1) == 1) ⊻ (((b >> (q - 1)) & 1) == 1))
    end

    feasible, x0, basis = _solve_gf2(rows, rhs, free)
    feasible || return ComplexF64(0)

    k = length(basis)
    (big(1) << k) <= max_terms || error(
        "amplitude requires 2^$k terms, exceeding max_terms=$max_terms; increase max_terms to override")
    k < Sys.WORD_SIZE - 1 || error("2^$k amplitude terms exceed the supported Int index range")

    acc = ComplexF64(0)
    for sub in 0:(1 << k) - 1
        x = x0
        for j in 1:length(basis)
            (sub >> (j - 1)) & 1 == 1 && (x ⊻= basis[j])
        end
        label = applyA(A, x) ⊻ b
        sgn = isodd(count_ones((label & fh) & w)) ? -1.0 : 1.0
        acc += sgn * cis(2π / 16 * _phase_at(s, x))
    end
    acc * cis(2π / 32 * s.gp[]) * 2.0^(-(m + count_ones(fh)) / 2)
end

"""
    amplitude(sim, w; max_terms = 1 << 24) -> ComplexF64

Amplitude `⟨w|ψ⟩` of the simulated state, with the `final_h` layer applied last.

`w` is the output bitstring: an integer (`bit q-1` = qubit `q`), or a length-`n`
vector / string of `0`/`1`.

The non-Hadamard output bits impose GF(2) constraints on the free variables, so the
amplitude is a sum over the resulting `2^k`-element subspace (`k = #|+> qubits −
rank`).  This is cheap when the query pins down many qubits; a final-`H` layer on
*every* qubit leaves `k` at its maximum.  Does not call [`statevector`](@ref).
`max_terms` caps the number of subspace terms per monomial branch before
enumeration; increase it explicitly to allow a more expensive query.
"""
function amplitude(sim, w; max_terms::Integer = 1 << 24)
    max_terms > 0 || error("max_terms must be positive")
    n = sim.n
    wb = _wbits(w, n)
    if hasproperty(sim, :branches)
        acc = ComplexF64(0)
        for st in sim.branches
            acc += sim.coeff * _amplitude_state(st, n, sim.plus, sim.final_h, wb; max_terms)
        end
        return acc
    end
    _amplitude_state(sim.state, n, sim.plus, sim.final_h, wb; max_terms)
end
