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
    simulate(psi, circuit; n = nothing, max_cccz = 4, max_ccs = 8, max_h = 12, final_h = Int[])
    simulate(program; kwargs...)

Build the compact simulator state for `circuit` run after the state-preparation
program `psi`.  The one-argument form is equivalent to `simulate(program, [])`.

All `H` gates in `psi` must appear at its start (before any non-identity gates);
repeated leading `H` gates on the same qubit cancel in pairs.  `H` gates in
`circuit` expand via `H = (X + Z)/√2` into a [`BranchSumState`](@ref) of `2^h`
monomial branches (capped by `max_h`).  Circuits without mid-circuit `H` return
an [`AffinePhaseState`](@ref).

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
                  max_cccz::Integer = 4, max_ccs::Integer = 8, max_h::Integer = 12,
                  final_h = Int[])
    !(max_cccz isa Bool) && max_cccz >= 0 ||
        throw(ArgumentError("max_cccz must be a non-negative integer, got $max_cccz"))
    !(max_ccs isa Bool) && max_ccs >= 0 ||
        throw(ArgumentError("max_ccs must be a non-negative integer, got $max_ccs"))
    !(max_h isa Bool) && max_h >= 0 ||
        throw(ArgumentError("max_h must be a non-negative integer, got $max_h"))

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
    (final_h isa AbstractString || final_h isa AbstractFloat || final_h isa Char || final_h isa Bool) &&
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
    if isempty(hpos)
        st = new_monomial_state(M, nq, free_qubits)
        _apply_program!(st, decor)
        _apply_program!(st, c)
        return AffinePhaseState(nq, plus, fh, fh_bits, free_qubits, st)
    end

    h = length(hpos)
    h <= max_h || error(
        "circuit has $h mid-circuit H gate(s) but max_h=$max_h; the state " *
        "becomes a sum of 2^$h branches — refusing to run. Pass `max_h=$h` (or higher) to override.")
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
    sim = BranchSumState(nq, plus, fh, fh_bits, free_qubits, branches, coeff)
    # Keep the original branches for amplitudes. Their combined support
    # can have up to 2^(m+h) entries even when each branch fits separately.
    if nq >= Sys.WORD_SIZE - 1 || min(nq, length(free_qubits) + h) > 24
        sim._eval[] = _postselected_evaluator(sim, decor, c, h)
    end
    return sim
end

# CZ followed by SWAP with a fresh |+⟩ ancilla implements H/√2 when
# the ancilla is projected onto |+⟩. Defer all projections to readout.
function _postselected_evaluator(sim, decor, circuit, h)
    n = sim.n + h
    free = [sim.free_qubits; (sim.n + 1):n]
    st = new_monomial_state(mask_type(length(free)), n, free)
    _apply_program!(st, decor)
    anc = sim.n
    for (g, qs) in circuit
        if g === :H
            anc += 1
            apply!(st, :CZ, [qs[1], anc])
            apply!(st, :SWAP, [qs[1], anc])
        else
            apply!(st, g, qs)
        end
    end
    if sim.n < Sys.WORD_SIZE - 1 && length(sim.free_qubits) <= 24
        # The data rows of the lifted map span the union of branch supports
        # before interference. Retain the sparse path when overlap makes it fit.
        rows = [st.rows[q].mask for q in 1:sim.n]
        _, _, kernel = _solve_gf2(rows, fill(false, sim.n), st.m)
        st.m - length(kernel) <= 24 && return nothing
    end
    plus = sim.plus | (((big(1) << h) - 1) << sim.n)
    lifted = AffinePhaseState(n, plus, big(0), falses(n), free, st)
    return _PostselectedEvaluator(sim.n, lifted, sim.final_h_bits, any(sim.final_h_bits))
end

simulate(program; kwargs...) = simulate(program, Tuple{Symbol,Vector{Int}}[]; kwargs...)
