# Single source of truth for supported gates, aliases, arities, and phase metadata.
#
# Every supported diagonal phase gate `C^{d-1} P(θ)` decomposes over GF(2) into
# single-parity phase terms via inclusion-exclusion:
#
#     x_1 · x_2 · … · x_d  =  2^{-(d-1)} Σ_{∅ ≠ S ⊆ {1,…,d}} (-1)^{|S|+1} (⊕_{i∈S} x_i).
#
# Multiplying by `θ` gives per-parity angle `u · (π/8)`, where `u ∈ ℤ₁₆` is stored
# directly in `DIAGONAL_PHASE[gate]`.  Level-1..3 gates have even `u` (multiples of π/4);
# level-4 gates (`rT`/`rTdg`, `CT`/`CTdg`, `CCS`/`CCSdg`, `CCCZ`) have odd `u` (±π/8).

const GATE_ALIASES = Dict{String,Symbol}(
    "I" => :I,
    "ID" => :I,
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
    "T^(1/2)" => :rT,
    "RTDG" => :rTdg,
    "ROOTTDG" => :rTdg,
    "SQRTTDG" => :rTdg,
    "T^(-1/2)" => :rTdg,
    "TDG^(1/2)" => :rTdg,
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

const NONLINEAR_GATES = Dict{String,String}(
    "CCX" => "Toffoli/CCX",
    "TOFFOLI" => "Toffoli/CCX",
    "CSWAP" => "Fredkin/CSWAP",
    "FREDKIN" => "Fredkin/CSWAP",
)

# Arity of every canonical gate symbol.  `:GP` is an internal global-phase marker
# `(:GP, [k])` adding `k * π/16` (used by QASM `rz(θ) = e^{-iθ/2} p(θ)`).
const GATE_ARITY = Dict{Symbol,Int}(
    :I => 1,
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
    :CT => 2,
    :CTdg => 2,
    :CCZ => 3,
    :CCS => 3,
    :CCSdg => 3,
    :CCCZ => 4,
    :GP => 1,
)

# Base per-parity coefficient `u` in π/8 units (mod 16) for every diagonal phase gate.
# A `d`-qubit gate has full angle `2^{d-1} * u * (π/8)`.
const DIAGONAL_PHASE = Dict{Symbol,Int}(
    :Z => 8,
    :S => 4,
    :Sdg => 12,
    :T => 2,
    :Tdg => 14,
    :rT => 1,
    :rTdg => 15,
    :CZ => 4,
    :CS => 2,
    :CSdg => 14,
    :CT => 1,
    :CTdg => 15,
    :CCZ => 2,
    :CCS => 1,
    :CCSdg => 15,
    :CCCZ => 1,
)

function _canonical_gate_name(g::Symbol)
    haskey(GATE_ARITY, g) && return g
    key = uppercase(String(g))
    sym = get(GATE_ALIASES, key, nothing)
    sym !== nothing && return sym
    nl = get(NONLINEAR_GATES, key, nothing)
    nl !== nothing &&
        throw(ArgumentError("gate :$g: $nl is not affine over GF(2) and is not supported."))
    throw(ArgumentError("gate :$g: unknown or unsupported gate."))
end

function _canonical_gate_name(g::AbstractString)
    key = uppercase(strip(g))
    sym = get(GATE_ALIASES, key, nothing)
    sym !== nothing && return sym
    nl = get(NONLINEAR_GATES, key, nothing)
    nl !== nothing &&
        throw(ArgumentError("gate \"$g\": $nl is not affine over GF(2) and is not supported."))
    throw(ArgumentError("gate \"$g\": unknown or unsupported gate."))
end

_canonical_gate_name(g) =
    throw(ArgumentError("gate name must be a String or Symbol, got $(typeof(g)): $g"))

function _as_int_index(q, context::AbstractString)
    (q isa Integer && !(q isa Bool)) ||
        throw(ArgumentError("$context must be an integer, got $(typeof(q)): $q"))
    typemin(Int) <= q <= typemax(Int) ||
        throw(ArgumentError("$context out of Int range: $q"))
    return Int(q)
end

@inline function _check_nonneg_int(val::Integer, name::AbstractString)
    !(val isa Bool) && val >= 0 ||
        throw(ArgumentError("$name must be a non-negative integer, got $val"))
end

@inline function _check_positive_int(val::Integer, name::AbstractString)
    !(val isa Bool) && val > 0 ||
        throw(ArgumentError("$name must be a positive integer, got $val"))
end

function _parse_qubits(q::Integer, gate_name)
    return [_as_int_index(q, "gate $gate_name qubit index")]
end

function _parse_qubits(qs, gate_name)
    qs isa Union{AbstractString,Number,Char} &&
        throw(ArgumentError("gate $gate_name: qubits must be an integer or collection of integers, got $(typeof(qs)): $qs"))
    return Int[_as_int_index(q, "gate $gate_name qubit index") for q in qs]
end

function _parse_gate(gate)
    gate isa Union{Tuple,Pair,AbstractVector} && length(gate) == 2 ||
        throw(ArgumentError("each gate must be a (name, qubits) pair, got: $gate"))
    sym = _canonical_gate_name(gate[1])
    qs = _parse_qubits(gate[2], gate[1])
    arity = GATE_ARITY[sym]
    length(qs) == arity ||
        throw(ArgumentError("gate $(gate[1]) acts on $arity qubit(s), got $(length(qs)): $qs"))
    if sym !== :GP
        all(>(0), qs) ||
            throw(ArgumentError("gate $(gate[1]): qubit indices must be >= 1, got $qs"))
        arity > 1 && !allunique(qs) &&
            throw(ArgumentError("gate $(gate[1]): duplicate qubit indices $qs (multi-qubit gates need distinct qubits)"))
    end
    return (sym, qs)
end

function _parse_program(program)
    out = Tuple{Symbol,Vector{Int}}[]
    if Base.IteratorSize(program) isa Union{Base.HasLength,Base.HasShape}
        sizehint!(out, length(program))
    end
    for gate in program
        push!(out, _parse_gate(gate))
    end
    return out
end

# Largest qubit index referenced by a parsed program (`:GP` carries a phase payload, not a qubit).
_max_qubit(program::Vector{Tuple{Symbol,Vector{Int}}}) =
    maximum((g === :GP ? 0 : maximum(qs) for (g, qs) in program); init = 0)
