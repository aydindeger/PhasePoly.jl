# Simulator construction from preparation (`psi`) and circuit body (`circuit`).

function _split_prep(prep::Vector{Tuple{Symbol,Vector{Int}}})
    plus = big(0)
    i = 1
    while i <= length(prep) && (prep[i][1] === :H || prep[i][1] === :I)
        prep[i][1] === :H && (plus ⊻= ebit(prep[i][2][1]))
        i += 1
    end
    rest = prep[i:end]
    any(g === :H for (g, _) in rest) &&
        throw(ArgumentError("H gates in `psi` must all appear at the front."))
    return plus, rest
end

function _clone_state(s::MonomialState{M}) where {M}
    return MonomialState{M}(s.n, s.m, copy(s.rows), copy(s.phase), s.gp)
end

function _apply_program!(s::MonomialState, prog::Vector{Tuple{Symbol,Vector{Int}}},
                         start::Int = 1, stop::Int = length(prog))
    for i in start:stop
        g, qs = prog[i]
        apply!(s, g, qs)
    end
    return s
end

"""
    simulate(psi, circuit; n = nothing, max_cccz = 4, max_ccs = 8, max_h = nothing,
             max_width = nothing, final_h = Int[])
    simulate(program; kwargs...)

Build the compact simulator state for `circuit` run after the state-preparation
program `psi`.  The one-argument form is equivalent to `simulate(program, [])`.

All `H` gates in `psi` must precede any non-identity gates. Repeated leading
Hadamards on the same qubit cancel in pairs. The default representation
depends on the number `h` of `H` gates in `circuit`.

* `h = 0` gives an [`AffinePhaseState`](@ref).
* `1 ≤ h ≤ 12` gives a [`BranchSumState`](@ref) with `2^h` branches.
* `h > 12` gives a [`ContractionState`](@ref) with `h` auxiliary bits.

Set `max_width` to a nonnegative integer to request contraction directly for
any `h`. It limits the number of remaining neighbours of each eliminated
binary variable. Automatic contraction allows 16. [`expect`](@ref) checks
this limit separately for each observable.

Setting `max_h` alone keeps explicit branch expansion for internal Hadamards.
An explicit `max_h` rejects larger counts even if `max_width` is also set.

`n` is the total number of qubits and is inferred from the largest qubit index
when omitted.  `max_cccz` and `max_ccs` cap the counts of `CCCZ` and `CCS`/`CCSdg`
gates. Each contributes up to 15 or 7 parity terms, respectively, before
aggregation. Raise the caps explicitly to override.

`final_h` names distinct qubits that receive a trailing Hadamard layer *after*
the circuit body.  This never triggers mid-circuit `H` branching: [`expect`](@ref)
and [`single_qubit_expectations`](@ref) fold `final_h` into the observable by
Pauli conjugation (`X ↔ Z`, `Y ↦ -Y`), while [`amplitude`](@ref) and
[`statevector`](@ref) evaluate the post-`final_h` state.
"""
function simulate(psi, circuit; n::Union{Integer,Nothing} = nothing,
                  max_cccz::Integer = 4, max_ccs::Integer = 8,
                  max_h::Union{Nothing,Integer} = nothing, max_width::Union{Nothing,Integer} = nothing,
                  final_h = Int[])
    _check_nonneg_int(max_cccz, "max_cccz")
    _check_nonneg_int(max_ccs, "max_ccs")
    isnothing(max_h) || _check_nonneg_int(max_h, "max_h")
    isnothing(max_width) || _check_nonneg_int(max_width, "max_width")

    p = _parse_program(psi)
    c = _parse_program(circuit)

    ncccz = count(g -> g[1] === :CCCZ, p) + count(g -> g[1] === :CCCZ, c)
    ncccz <= max_cccz || error(
        "circuit has $ncccz CCCZ gate(s) but max_cccz=$max_cccz. " *
        "Each CCCZ contributes up to 15 parity terms before aggregation. " *
        "Pass `max_cccz=$ncccz` (or higher) to override.")

    nccs = count(g -> g[1] === :CCS || g[1] === :CCSdg, p) +
           count(g -> g[1] === :CCS || g[1] === :CCSdg, c)
    nccs <= max_ccs || error(
        "circuit has $nccs CCS/CCSdg gate(s) but max_ccs=$max_ccs. " *
        "Each contributes up to 7 parity terms before aggregation. " *
        "Pass `max_ccs=$nccs` (or higher) to override.")

    mq = max(_max_qubit(p), _max_qubit(c))
    nq = n === nothing ? mq : _as_int_index(n, "n")
    nq > 0 || throw(ArgumentError("cannot determine the number of qubits; pass `n=...` for an empty program"))
    mq <= nq || throw(ArgumentError("a gate acts on qubit $mq but n=$nq"))

    fh = big(0)
    fh_bits = falses(nq)
    final_h isa Union{AbstractString,AbstractFloat,Char,Bool} &&
        throw(ArgumentError("final_h must be a collection of qubit integers, got $(typeof(final_h)): $final_h"))
    for q in final_h
        qi = _as_int_index(q, "final_h qubit")
        1 <= qi <= nq || throw(ArgumentError("final_h qubit $qi is out of range 1:$nq"))
        fh_bits[qi] && throw(ArgumentError("duplicate qubit $qi in final_h"))
        fh_bits[qi] = true
        fh |= ebit(qi)
    end

    plus, decor = _split_prep(p)
    free_qubits = bitlist(plus, nq)
    M = mask_type(length(free_qubits))

    hpos = findall(g -> g[1] === :H, c)
    h = length(hpos)
    if !isnothing(max_h) && h > max_h
        error("circuit has $h mid-circuit H gate(s) but max_h=$max_h")
    end
    if !isnothing(max_width) || (isnothing(max_h) && h > 12)
        width = _as_int_index(something(max_width, _DEFAULT_WIDTH), "max_width")
        # Up to h extra coordinates parameterise the bra's free shifts.
        free, st = _lift_hadamards(nq, free_qubits, decor, c, h, h)
        return ContractionState(nq, plus, fh, fh_bits, free, st, width)
    end
    if isempty(hpos)
        st = new_monomial_state(M, nq, free_qubits)
        _apply_program!(st, decor)
        _apply_program!(st, c)
        return AffinePhaseState(nq, plus, fh, fh_bits, free_qubits, st)
    end

    h < Sys.WORD_SIZE - 1 ||
        error("2^$h Hadamard branches exceed the supported Int index range")

    # Simulate the shared prefix (prep decoration + circuit gates before the first mid-H) once.
    first_h = hpos[1]
    prefix = new_monomial_state(M, nq, free_qubits)
    _apply_program!(prefix, decor)
    _apply_program!(prefix, c, 1, first_h - 1)

    nbranches = 1 << h
    branches = Vector{MonomialState{M}}(undef, nbranches)
    for sidx in 0:(nbranches - 1)
        st = _clone_state(prefix)
        h_idx = 0
        for i in first_h:length(c)
            g, qs = c[i]
            if g === :H
                g = ((sidx >> h_idx) & 1) == 0 ? :X : :Z
                h_idx += 1
            end
            apply!(st, g, qs)
        end
        branches[sidx + 1] = st
    end
    coeff = ldexp(isodd(h) ? _INV_SQRT2 : 1.0, -(h >> 1))
    # Keep the original branches for amplitudes. Their combined support
    # can have up to 2^(m+h) entries even when each branch fits separately.
    eval = if nq >= Sys.WORD_SIZE - 1 || min(nq, length(free_qubits) + h) > 24
        _postselected_evaluator(nq, plus, free_qubits, decor, c, h)
    else
        nothing
    end
    return BranchSumState(nq, plus, fh, fh_bits, free_qubits, branches, coeff, eval)
end

# CZ followed by SWAP with a fresh |+⟩ ancilla implements H/√2 when
# the ancilla is projected onto |+⟩. Defer all projections to readout.
function _lift_hadamards(nq, free_qubits, decor, circuit, h, extra_bits = 0)
    n = nq + h
    free = [free_qubits; (nq + 1):n]
    st = new_monomial_state(mask_type(length(free) + extra_bits), n, free)
    _apply_program!(st, decor)
    anc = nq
    for (g, qs) in circuit
        if g === :H
            anc += 1
            apply!(st, :CZ, [qs[1], anc])
            apply!(st, :SWAP, [qs[1], anc])
        else
            apply!(st, g, qs)
        end
    end
    return free, st
end

function _postselected_evaluator(nq, plus, free_qubits, decor, circuit, h)
    free, st = _lift_hadamards(nq, free_qubits, decor, circuit, h)
    n = st.n
    if nq < Sys.WORD_SIZE - 1 && length(free_qubits) <= 24
        # The data rows of the lifted map span the union of branch supports
        # before interference. Retain the sparse path when overlap makes it fit.
        rows = [st.rows[q].mask for q in 1:nq]
        _, _, kernel = _solve_gf2(rows, fill(false, nq), st.m)
        st.m - length(kernel) <= 24 && return nothing
    end
    lifted_plus = plus | (((big(1) << h) - 1) << nq)
    lifted = AffinePhaseState(n, lifted_plus, big(0), falses(n), free, st)
    return _PostselectedEvaluator(nq, lifted)
end

simulate(program; kwargs...) = simulate(program, Tuple{Symbol,Vector{Int}}[]; kwargs...)
