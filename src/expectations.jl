# Pauli expectation

_has_roott(s) = any(t -> isodd(t.coeff), s.phase)
_tomask(::Type{M}, p) where {M} = (mask = M(p.mask), flip = p.flip)

# Gauss-kernel copy of a state: (even) pi/8 phase coefficients halved to pi/4 units, and
# every mask converted to the fixed-width type `M` (see `Bits`).
function _halve(s, ::Type{M}, phase = s.phase) where {M}
    P = @NamedTuple{mask::M, flip::Bool}
    (
        n = s.n,
        rows = P[_tomask(M, r) for r in s.rows],
        phase = @NamedTuple{coeff::Int, pars::Vector{P}}[
            (coeff = div(t.coeff, 2), pars = P[_tomask(M, p) for p in t.pars]) for t in phase],
    )
end

function _split_roott(s)
    agg = Dict{Vector{Tuple{BigInt,Bool}},Int}()
    keep = Dict{Vector{Tuple{BigInt,Bool}},Vector}()

    for t in s.phase
        key = sort([pkey(p) for p in t.pars])
        agg[key] = mod(get(agg, key, 0) + t.coeff, 16)
        keep[key] = t.pars
    end

    even = NamedTuple[]
    roott_pars = Any[]
    for (key, coeff0) in agg
        coeff = coeff0
        if isodd(coeff)
            length(keep[key]) == 1 || error("internal error: sqrt(T)-level term is not single-qubit")
            push!(roott_pars, keep[key][1])
            coeff -= 1
        end
        coeff != 0 && push!(even, (coeff = coeff, pars = keep[key]))
    end
    even, roott_pars
end

# `s_even` and `roott_pars` are the halved even part and the sqrt(T) parities from
# `_split_roott`, prepared once per evaluator by `_raw_evaluator`.
function expect_roott(s_even, roott_pars, a, c, plus)
    v0, U0, k8_0, ap = build_form(s_even, a, c)
    n = s_even.n
    !iszero(ap & (fullmask(typeof(plus), n) ⊻ plus)) && return ComplexF64(0)

    for j in 1:n
        hasbit(plus, j) && continue
        delete!(v0, j)
        for key in collect(keys(U0))
            (key[1] == j || key[2] == j) && delete!(U0, key)
        end
    end

    free = bitlist(plus, n)
    survs = [p for p in roott_pars if parityb(p.mask & ap)]
    teff = length(survs)
    teff < Sys.WORD_SIZE - 1 ||
        error("too many surviving sqrt(T) terms ($teff); exact branching would require 2^$teff Gauss sums")
    ζ8 = cis(π / 4)

    acc = ComplexF64(0)
    for y in 0:(1 << teff) - 1
        v = copy(v0)
        U = copy(U0)
        k8 = Ref(k8_0)
        fac = ComplexF64(1)

        for jj in 1:teff
            yj = (y >> (jj - 1)) & 1
            fac *= 1 + (yj == 1 ? -1 : 1) * ζ8
            if yj == 1
                par = (mask = survs[jj].mask & plus, flip = survs[jj].flip)
                add_lin_parity!(v, U, k8, 2, par, n)
            end
        end

        acc += fac * cis(2π / 8 * mod(k8[], 8)) * gauss_Z4(v, U, free)
    end

    cis(-π / 8 * teff) * acc / 2.0^teff
end

# The evaluator converts the state's BigInt masks to `Bits` once; each call converts only
# its own `(a, c)`, so the Gauss kernel itself never allocates a BigInt.
function _raw_evaluator(sim)
    M = Bits{cld(sim.n, 64)}
    plus = M(sim.plus)
    if _has_roott(sim.state)
        even, roott_pars = _split_roott(sim.state)
        s_even = _halve(sim.state, M, even)
        rp = @NamedTuple{mask::M, flip::Bool}[_tomask(M, p) for p in roott_pars]
        return (a, c) -> expect_roott(s_even, rp, M(a), M(c), plus)
    else
        sh = _halve(sim.state, M)
        return (a, c) -> expect_gauss(sh, M(a), M(c), plus)
    end
end

# Raw ⟨X_a Z_c⟩ read off a materialised statevector.  Used for the mid-circuit-H
# branch sum, where there is no single affine-phase state to feed the Gauss kernel.
function _expect_sv_raw(ψ, a, c)
    idx, val = findnz(ψ)
    ai = Int(a)
    ci = Int(c)
    amp = Dict{Int,ComplexF64}()
    for k in eachindex(idx)
        amp[idx[k]] = val[k]
    end
    acc = ComplexF64(0)
    for k in eachindex(idx)
        w = idx[k] - 1
        j = (w ⊻ ai) + 1
        haskey(amp, j) || continue
        sgn = isodd(count_ones((w ⊻ ai) & ci)) ? -1.0 : 1.0
        acc += conj(val[k]) * amp[j] * sgn
    end
    acc
end

# Conjugate a raw ⟨X_a Z_c⟩ evaluator through a final Hadamard layer on mask `fh`.
# H X H = Z, H Z H = X, so on each qubit in `fh` the X/Z masks swap; reordering
# Z^{a} X^{c} back to X·Z form gives the sign (-1)^{#(a∧c∧fh)} (i.e. H Y H = -Y).
function _with_final_h(base, fh, n)
    fh == 0 && return base
    comp = fullmask(n) ⊻ fh
    (a, c) -> begin
        ap = (a & comp) | (c & fh)
        cp = (c & comp) | (a & fh)
        sgn = isodd(count_ones(a & c & fh)) ? -1 : 1
        sgn * base(ap, cp)
    end
end

# Pick the Gauss-sum evaluator for a single affine-phase state, or fall back to the
# statevector for a multi-branch (mid-circuit-H) state.  A final-H layer is folded
# in by conjugating the observed Pauli; the evaluated state stays the pre-H |φ⟩.
function _evaluator(sim)
    if hasproperty(sim, :branches)
        ψ = _phi_statevector(sim)
        base = (a, c) -> _expect_sv_raw(ψ, a, c)
    else
        base = _raw_evaluator(sim)
    end
    _with_final_h(base, sim.final_h, sim.n)
end

function _pauli_real(raw, n, pauli::AbstractString)
    length(pauli) == n || error("Pauli string length $(length(pauli)) != total qubits n=$n")
    a = big(0)
    c = big(0)
    for (q, ch) in enumerate(pauli)
        ch in ('I', 'X', 'Y', 'Z') || error("bad Pauli character '$ch' (use I, X, Y or Z)")
        ch in ('X', 'Y') && (a |= ebit(q))
        ch in ('Z', 'Y') && (c |= ebit(q))
    end
    real(im^count_ones(a & c) * raw(a, c))
end

function _pauli_string(n, ops)
    chars = fill('I', n)
    seen = Set{Int}()
    for op in ops
        length(op) == 2 || error("each Pauli term must be (op, qubit), got: $op")
        ch = only(uppercase(string(op[1])))
        ch in ('I', 'X', 'Y', 'Z') || error("bad Pauli operator '$(op[1])' (use I, X, Y or Z)")
        q = Int(op[2])
        1 <= q <= n || error("Pauli term on qubit $q is out of range 1:$n")
        q in seen && error("duplicate Pauli term on qubit $q; specify at most one operator per qubit")
        push!(seen, q)
        chars[q] = ch
    end
    String(chars)
end

"""
    expect(sim, pauli) -> Float64

Expectation value `<P>` of a Pauli observable `P` in the simulated state.

`pauli` may be a length-`n` string such as `"XIZY"`, a single term such as
`("X", 1)`, or a list of terms such as `[("X", 1), ("Z", 3)]`.
Each qubit may occur at most once in a term list; the list specifies a tensor
product, not a sequence of Pauli multiplications.

For a single-branch (no mid-circuit-`H`) state, expectations are evaluated from the
phase-polynomial representation via Gauss sums and never materialise a statevector.
For a multi-branch (mid-circuit-`H`) state, the sparse branch-sum vector is built
internally (`2^m` amplitudes for `m` leading-`H` qubits, subject to the same size
guards as [`statevector`](@ref)).
"""
expect(sim, pauli::AbstractString) = _pauli_real(_evaluator(sim), sim.n, pauli)
expect(sim, term::Tuple{Any,Integer}) = expect(sim, [term])
expect(sim, ops) = expect(sim, _pauli_string(sim.n, ops))

"""
    single_qubit_expectations(sim) -> (X, Y, Z)

Return `<X_q>`, `<Y_q>`, and `<Z_q>` for every qubit as a `NamedTuple` of vectors.
The raw expectation evaluator is built once and reused for all single-qubit Paulis.
"""
function single_qubit_expectations(sim)
    n = sim.n
    raw = _evaluator(sim)
    onestr(q, P) = String([i == q ? P : 'I' for i in 1:n])
    (
        X = [_pauli_real(raw, n, onestr(q, 'X')) for q in 1:n],
        Y = [_pauli_real(raw, n, onestr(q, 'Y')) for q in 1:n],
        Z = [_pauli_real(raw, n, onestr(q, 'Z')) for q in 1:n],
    )
end
