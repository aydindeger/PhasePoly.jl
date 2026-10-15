# Gate normalization and simulator construction.

const NAMEMAP = Dict(
    "H" => :H,
    "X" => :X,
    "Y" => :Y,
    "Z" => :Z,
    "S" => :S,
    "SDG" => :Sdg,
    "T" => :T,
    "TDG" => :Tdg,
    "RT" => :rT,
    "ROOTT" => :rT,
    "SQRTT" => :rT,
    "RTDG" => :rTdg,
    "ROOTTDG" => :rTdg,
    "SQRTTDG" => :rTdg,
    "CX" => :CX,
    "CNOT" => :CX,
    "SWAP" => :SWAP,
    "CZ" => :CZ,
    "CS" => :CS,
    "CSDG" => :CSdg,
    "CT" => :CT,
    "CTDG" => :CTdg,
    "CCZ" => :CCZ,
    "CCS" => :CCS,
    "CCSDG" => :CCSdg,
    "CCCZ" => :CCCZ,
    "C3Z" => :CCCZ,
)

const ARITY = Dict(
    :H => 1,
    :X => 1,
    :Y => 1,
    :Z => 1,
    :S => 1,
    :Sdg => 1,
    :T => 1,
    :Tdg => 1,
    :rT => 1,
    :rTdg => 1,
    :CX => 2,
    :SWAP => 2,
    :CZ => 2,
    :CS => 2,
    :CSdg => 2,
    :CCZ => 3,
    :GP => 1,   # internal global-phase marker: (:GP, [k]) adds k π/16 units (not a qubit)
)

# √T-rung (level-4) diagonal gates and their arities.  These never apply directly:
# `_normalize_gate` expands them into single-parity √T phases (see `_sqrtt_rung`), so
# they ride the √T-count branching, contributing 2^d − 1 √T terms per gate (CT/CTdg 3,
# CCS/CCSdg 7, CCCZ 15) — the cost is 2^t for the t of those surviving each Pauli.
const SQRTT_RUNG = Dict(:CT => 2, :CTdg => 2, :CCS => 3, :CCSdg => 3, :CCCZ => 4)

_symname(g::Symbol) = g

function _symname(g::AbstractString)
    key = uppercase(strip(g))
    haskey(NAMEMAP, key) && return NAMEMAP[key]
    key in ("CCX", "TOFFOLI") &&
        error("gate \"$g\": Toffoli/CCX is not affine over GF(2) and is not supported.")
    error("gate \"$g\": unknown or unsupported gate.")
end

_qubits(q::Integer) = [Int(q)]
_qubits(q) = Int[Int(i) for i in q]

# Expand a √T-rung gate e^{±i(π/2^{4-d})·x_{q1}···x_{qd}} by inclusion-exclusion
# (xa·xb = (xa + xb − (xa⊕xb))/2, recursively) into a √T phase on every nonempty
# parity ⊕_{i∈S} x_qi with sign (−1)^{|S|+1}.  Each parity is computed onto one qubit
# by a CX network, phased with rT/rTdg, then uncomputed, so only CX and √T are emitted.
# `dag` (the Hermitian conjugate) flips every sign.
function _sqrtt_rung(qs, dag::Bool)
    d = length(qs)
    out = Tuple{Symbol,Vector{Int}}[]
    for sub in 1:(1 << d) - 1
        S = [qs[i] for i in 1:d if (sub >> (i - 1)) & 1 == 1]
        rt = (isodd(length(S)) ⊻ dag) ? :rT : :rTdg
        if length(S) == 1
            push!(out, (rt, S))
        else
            net = [(:CX, [c, S[end]]) for c in S[1:end - 1]]
            append!(out, net)
            push!(out, (rt, [S[end]]))
            append!(out, reverse(net))
        end
    end
    out
end

function _normalize_gate(gate)
    length(gate) == 2 || error("each gate must be (name, qubits), got: $gate")
    g = _symname(gate[1])
    qs = _qubits(gate[2])
    all(>(0), qs) || error("gate $(gate[1]): qubit indices must be >= 1, got $qs")
    g !== :GP && length(qs) > 1 && !allunique(qs) &&
        error("gate $(gate[1]): duplicate qubit indices $qs (multi-qubit gates need distinct qubits)")

    # Y = i·X·Z: the Z-then-X pair, plus the global phase i (8 π/16 units) so that
    # `statevector`/`amplitude` match the true Y unitary, not just up to phase.
    if g === :Y
        length(qs) == 1 || error("gate Y acts on 1 qubit, got $qs")
        return [(:Z, qs), (:X, qs), (:GP, [8])]
    end

    # √T-rung (level-4) diagonal gates (CT/CTdg, CCS/CCSdg, CCCZ) are not stored
    # directly; they expand into single-parity √T phases (see `_sqrtt_rung`),
    # which the √T-count branching handles.  CCCZ is its own inverse (dag irrelevant).
    if haskey(SQRTT_RUNG, g)
        ar = SQRTT_RUNG[g]
        length(qs) == ar ||
            error("gate $(gate[1]) acts on $ar qubit(s), got $(length(qs)): $qs")
        return _sqrtt_rung(qs, g === :CTdg || g === :CCSdg)
    end

    haskey(ARITY, g) || error("gate $(gate[1]): unknown or unsupported gate.")
    ARITY[g] == length(qs) ||
        error("gate $(gate[1]) acts on $(ARITY[g]) qubit(s), got $(length(qs)): $qs")
    [(g, qs)]
end

function _normalize(program)
    out = Tuple{Symbol,Vector{Int}}[]
    for gate in program
        append!(out, _normalize_gate(gate))
    end
    out
end

# :GP entries carry a phase payload, not a qubit index, so they don't count here.
_maxqubit(program) =
    maximum((g === :GP ? 0 : maximum(qs) for (g, qs) in program); init = 0)

# Count √T-rung gates (by canonical symbol) in a raw program, before `_normalize`
# expands them into CX + √T.  Used by `simulate`'s CCCZ / CCS cost guards.
_count_rung(program, syms) = count(g -> length(g) == 2 && _symname(g[1]) in syms, program)

function _split_prep(prep)
    plus = big(0)
    i = 1
    while i <= length(prep) && prep[i][1] === :H
        plus ⊻= ebit(prep[i][2][1])
        i += 1
    end

    rest = prep[i:end]
    any(g === :H for (g, _) in rest) &&
        error("H gates in `psi` must all be at the front.")
    plus, rest
end

# Apply a decoration layer then a monomial body onto a fresh state.
function _runstate(n, decor, body)
    s = newstate(n)
    for (g, qs) in decor
        apply!(s, g, qs)
    end
    for (g, qs) in body
        apply!(s, g, qs)
    end
    s
end

# A mid-circuit H is H = (X + Z)/√2, so a body with `h` mid-H gates is a sum of 2^h
# monomial branches.  `_branch_body` replaces each H in `c` (at positions `hpos`) by
# X or Z according to bit `i` of `sidx`.
function _branch_body(c, hpos, sidx)
    body = copy(c)
    for (i, pos) in enumerate(hpos)
        body[pos] = ((sidx >> (i - 1)) & 1 == 0 ? :X : :Z, c[pos][2])
    end
    body
end

"""
    simulate(psi, circuit; n = nothing, max_cccz = 4, max_ccs = 8, max_h = 12, final_h = [])
    simulate(program; kwargs...)

Build the compact simulator state for `circuit` run after the state-preparation
program `psi`.  The one-argument form is equivalent to `simulate(program, [])`.

All `H` gates in `psi` must appear at its start; repeated `H` gates on a qubit
cancel in pairs. `H` gates in `circuit` use a sum of `2^h` affine-phase branches,
where `h` is their number, capped by `max_h`. Other gates must be from the
supported set. `n` is the total number of qubits and is inferred when omitted.
The return value is accepted
by [`expect`](@ref), [`single_qubit_expectations`](@ref), and [`statevector`](@ref).

`max_cccz` and `max_ccs` cap the number of `CCCZ` and `CCS`/`CCSdg` gates.  Each
expands to 15 / 7 single-parity `√T` terms, so too many makes the worst-case `2^t`
Pauli branching intractable; exceeding either limit raises an error immediately
instead of attempting the computation.  They bound the *worst case* — low-weight
observables can stay cheap well above them — so raise them to override.

`final_h` names qubits that get a Hadamard *after* the whole body (do not also put
those `H` gates in `circuit`).  A final `H` layer is free for [`expect`](@ref) — it
just conjugates the observable (`X<->Z`, `Y->-Y` on those qubits) — so it never
triggers the `2^h` mid-circuit-H branching.  [`amplitude`](@ref) and [`statevector`](@ref)
then read the post-final-`H` state.
"""
function simulate(psi, circuit; n::Union{Integer,Nothing} = nothing,
                  max_cccz::Integer = 4, max_ccs::Integer = 8, max_h::Integer = 12,
                  final_h = Int[])
    ncccz = _count_rung(psi, (:CCCZ,)) + _count_rung(circuit, (:CCCZ,))
    ncccz <= max_cccz || error(
        "circuit has $ncccz CCCZ gate(s) but max_cccz=$max_cccz; each CCCZ expands to 15 √T " *
        "terms, so a worst-case Pauli needs up to 2^$(15 * ncccz) Gauss sums — refusing to run. " *
        "Pass `max_cccz=$ncccz` (or higher) to override.")
    nccs = _count_rung(psi, (:CCS, :CCSdg)) + _count_rung(circuit, (:CCS, :CCSdg))
    nccs <= max_ccs || error(
        "circuit has $nccs CCS/CCSdg gate(s) but max_ccs=$max_ccs; each expands to 7 √T terms. " *
        "Pass `max_ccs=$nccs` (or higher) to override.")

    p = _normalize(psi)
    c = _normalize(circuit)

    n = n === nothing ? max(_maxqubit(p), _maxqubit(c)) : Int(n)
    n > 0 || error("cannot determine the number of qubits; pass `n=...` for an empty program")

    mq = max(_maxqubit(p), _maxqubit(c))
    mq <= n || error("a gate acts on qubit $mq but n=$n")

    # `final_h` is a layer of Hadamards applied *after* the body, on the named qubits.
    # Unlike mid-circuit H it never triggers the 2^h branching: it costs nothing for
    # expectations (it conjugates the observed Pauli, X<->Z, evaluated on the pre-H state).
    # Amplitudes still pay the usual 2^k subspace cost (k = m - rank of the constraints the
    # non-final_h output bits impose), which is 2^m when final_h covers every qubit.
    fh = big(0)
    for q in final_h
        1 <= Int(q) <= n || error("final_h qubit $q is out of range 1:$n")
        fh |= ebit(Int(q))
    end

    plus, decor = _split_prep(p)

    hpos = findall(g -> g[1] === :H, c)
    isempty(hpos) && return (n = n, plus = plus, final_h = fh, state = _runstate(n, decor, c))

    h = length(hpos)
    h <= max_h || error("circuit has $h mid-circuit H gate(s) but max_h=$max_h; the state " *
        "becomes a sum of 2^$h branches — refusing to run. Pass `max_h=$h` (or higher) to override.")
    h < Sys.WORD_SIZE - 1 || error("2^$h Hadamard branches exceed the supported Int index range")
    branches = [_runstate(n, decor, _branch_body(c, hpos, sidx)) for sidx in 0:(1 << h) - 1]
    (n = n, plus = plus, final_h = fh, branches = branches, coeff = (1 / sqrt(2.0))^h)
end

simulate(program; kwargs...) = simulate(program, []; kwargs...)
