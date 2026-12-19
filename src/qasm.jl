# Minimal OpenQASM 2.0 parser for the supported affine/phase-polynomial gate subset.

# ---------------------------------------------------------------------
#  Recursive-descent arithmetic angle parser (+, -, *, /, unary ±, (), pi)
# ---------------------------------------------------------------------

mutable struct _AngleParser
    src::String
    pos::Int
    len::Int
end

_AngleParser(str::AbstractString) = (s = String(str); _AngleParser(s, 1, ncodeunits(s)))

function _skip_ws!(p::_AngleParser)
    while p.pos <= p.len && isspace(Char(codeunit(p.src, p.pos)))
        p.pos += 1
    end
end

@inline _peek(p::_AngleParser) = p.pos <= p.len ? Char(codeunit(p.src, p.pos)) : '\0'

function _parse_expr!(p::_AngleParser, raw::AbstractString)::Float64
    val = _parse_term!(p, raw)
    while true
        _skip_ws!(p)
        ch = _peek(p)
        if ch == '+'
            p.pos += 1
            val += _parse_term!(p, raw)
        elseif ch == '-'
            p.pos += 1
            val -= _parse_term!(p, raw)
        else
            return val
        end
    end
end

function _parse_term!(p::_AngleParser, raw::AbstractString)::Float64
    val = _parse_unary!(p, raw)
    while true
        _skip_ws!(p)
        ch = _peek(p)
        if ch == '*'
            p.pos += 1
            val *= _parse_unary!(p, raw)
        elseif ch == '/'
            p.pos += 1
            denom = _parse_unary!(p, raw)
            denom == 0.0 && throw(ArgumentError("division by zero in angle: $raw"))
            val /= denom
        else
            return val
        end
    end
end

function _parse_unary!(p::_AngleParser, raw::AbstractString)::Float64
    _skip_ws!(p)
    ch = _peek(p)
    if ch == '+'
        p.pos += 1
        return _parse_unary!(p, raw)
    elseif ch == '-'
        p.pos += 1
        return -_parse_unary!(p, raw)
    end
    return _parse_atom!(p, raw)
end

function _match_pi!(p::_AngleParser)
    if p.pos + 1 <= p.len
        c1 = lowercase(Char(codeunit(p.src, p.pos)))
        c2 = lowercase(Char(codeunit(p.src, p.pos + 1)))
        if c1 == 'p' && c2 == 'i'
            after = p.pos + 2
            if after > p.len || !(isletter(Char(codeunit(p.src, after))) || isdigit(Char(codeunit(p.src, after))) || Char(codeunit(p.src, after)) == '_')
                p.pos = after
                return true
            end
        end
    end
    return false
end

function _parse_atom!(p::_AngleParser, raw::AbstractString)::Float64
    _skip_ws!(p)
    ch = _peek(p)
    if ch == '('
        p.pos += 1
        val = _parse_expr!(p, raw)
        _skip_ws!(p)
        _peek(p) == ')' || throw(ArgumentError("unmatched '(' in angle: $raw"))
        p.pos += 1
        return val
    end
    _match_pi!(p) && return Float64(π)

    # Floating-point literal (digits, optional decimal point, optional exponent).
    m = match(r"^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", SubString(p.src, p.pos))
    m === nothing && throw(ArgumentError("cannot parse angle: $raw"))
    val = parse(Float64, m.match)
    p.pos += ncodeunits(m.match)

    # Allow implicit multiplication before `pi`, e.g. `2pi/3`.
    _skip_ws!(p)
    _match_pi!(p) && (val *= Float64(π))
    return val
end

function _parse_angle(str::AbstractString)::Float64
    isascii(str) || throw(ArgumentError("cannot parse angle: $str"))
    p = _AngleParser(str)
    val = _parse_expr!(p, str)
    _skip_ws!(p)
    p.pos > p.len || throw(ArgumentError("cannot parse angle: $str"))
    isfinite(val) || throw(ArgumentError("non-finite angle: $str"))
    return val
end

# ---------------------------------------------------------------------
#  Minimal canonical decompositions of parameterized phase gates
# ---------------------------------------------------------------------

# Optimal 0..2-gate decompositions of P(k·π/8) for k = 0..15.
const _PHASE1_DECOMP = (
    (),                 #  0: 0
    (:rT,),             #  1:  π/8
    (:T,),              #  2:  π/4
    (:T, :rT),          #  3: 3π/8
    (:S,),              #  4:  π/2
    (:S, :rT),          #  5: 5π/8
    (:S, :T),           #  6: 3π/4
    (:Z, :rTdg),        #  7: 7π/8
    (:Z,),              #  8:  π
    (:Z, :rT),          #  9: 9π/8
    (:Z, :T),           # 10: 5π/4
    (:Sdg, :rTdg),      # 11: 11π/8
    (:Sdg,),            # 12: -π/2
    (:Sdg, :rT),        # 13: -3π/8
    (:Tdg,),            # 14: -π/4
    (:rTdg,),           # 15: -π/8
)

# Optimal 0..2-gate decompositions of CP(k·π/4) for k = 0..7.
const _CPHASE_DECOMP = (
    (),                 # 0:  0
    (:CT,),             # 1:  π/4
    (:CS,),             # 2:  π/2
    (:CS, :CT),         # 3: 3π/4
    (:CZ,),             # 4:  π
    (:CZ, :CT),         # 5: 5π/4
    (:CSdg,),           # 6: -π/2
    (:CTdg,),           # 7: -π/4
)

# `rz(θ) = e^{-iθ/2} · p(θ)` is 4π-periodic; with `rz = true`, emit the exact
# half-angle global phase as `(:GP, [mod(-cr, 32)])` so amplitudes match standard rz.
function _phase_gates(θ::Float64, q::Int; rz::Bool = false)
    c = θ / (π / 8)
    abs(c) <= 1e15 || throw(ArgumentError("phase angle $θ on qubit $(q - 1) is too large"))
    cr = round(Int64, c)
    abs(c - cr) <= 1e-9 ||
        throw(ArgumentError("phase angle $θ on qubit $(q - 1) is not a multiple of π/8"))

    out = Tuple{Symbol,Vector{Int}}[(g, [q]) for g in _PHASE1_DECOMP[mod(cr, 16) + 1]]
    if rz
        gp = Int(mod(-cr, 32))
        gp != 0 && push!(out, (:GP, [gp]))
    end
    return out
end

function _cphase_gates(θ::Float64, qs::Vector{Int})
    c = θ / (π / 4)
    abs(c) <= 1e15 || throw(ArgumentError("controlled phase angle $θ is too large"))
    cr = round(Int64, c)
    abs(c - cr) <= 1e-9 ||
        throw(ArgumentError("controlled phase angle $θ is not a multiple of π/4"))

    return Tuple{Symbol,Vector{Int}}[(g, copy(qs)) for g in _CPHASE_DECOMP[mod(cr, 8) + 1]]
end

const _QASM_PARAM_ARITY = Dict{String,Int}(
    "rz" => 1,
    "p" => 1,
    "u1" => 1,
    "phase" => 1,
    "cp" => 2,
)

function _emit_qasm_gate(name::AbstractString, param::Union{AbstractString,Nothing}, qs::Vector{Int})
    lname = lowercase(name)
    if haskey(_QASM_PARAM_ARITY, lname)
        param === nothing && throw(ArgumentError("QASM gate $name requires an angle"))
        arity = _QASM_PARAM_ARITY[lname]
        length(qs) == arity ||
            throw(ArgumentError("QASM gate $name expects $arity qubit(s), got $(length(qs))"))
        allunique(qs) || throw(ArgumentError("QASM gate $name needs distinct qubits"))
        θ = _parse_angle(param)
        lname == "rz" && return _phase_gates(θ, qs[1]; rz = true)
        lname == "cp" && return _cphase_gates(θ, qs)
        return _phase_gates(θ, qs[1])
    end

    param !== nothing && throw(ArgumentError("QASM gate $name does not take a parameter"))

    uname = uppercase(name)
    if haskey(NONLINEAR_GATES, uname)
        throw(ArgumentError("$(NONLINEAR_GATES[uname]) ($name) is not affine over GF(2)"))
    end
    sym = get(GATE_ALIASES, uname, nothing)
    sym === nothing && throw(ArgumentError("unsupported QASM gate: $name"))

    arity = GATE_ARITY[sym]
    length(qs) == arity ||
        throw(ArgumentError("QASM gate $name expects $arity qubit(s), got $(length(qs))"))
    allunique(qs) || throw(ArgumentError("QASM gate $name needs distinct qubits"))
    sym === :I && return Tuple{Symbol,Vector{Int}}[]
    return Tuple{Symbol,Vector{Int}}[(sym, qs)]
end

# Split a gate statement `<name>[(<balanced param>)] <operands>` cleanly, supporting
# nested parentheses inside the angle expression (e.g. `rz(-(pi/2)) q[0]`).
function _split_gate_stmt(st::AbstractString)
    m = match(r"^([A-Za-z_]\w*(?:\^\([^)]*\))?)", st)
    m === nothing && throw(ArgumentError("cannot parse QASM gate: $st"))
    name = m.captures[1]
    pos = nextind(st, lastindex(m.match))
    nbytes = lastindex(st)

    while pos <= nbytes && isspace(st[pos])
        pos = nextind(st, pos)
    end
    pos <= nbytes || throw(ArgumentError("cannot parse QASM gate: $st"))

    param = nothing
    if st[pos] == '('
        depth = 0
        pstart = nextind(st, pos)
        close_pos = 0
        i = pos
        while i <= nbytes
            c = st[i]
            if c == '('
                depth += 1
            elseif c == ')'
                depth -= 1
                if depth == 0
                    close_pos = i
                    break
                end
            end
            i = nextind(st, i)
        end
        close_pos == 0 && throw(ArgumentError("unmatched '(' in QASM gate: $st"))
        param = SubString(st, pstart, prevind(st, close_pos))
        pos = nextind(st, close_pos)
        while pos <= nbytes && isspace(st[pos])
            pos = nextind(st, pos)
        end
    else
        # Without a parameter list, name must be separated from operands by whitespace.
        pos > nextind(st, lastindex(m.match)) || throw(ArgumentError("cannot parse QASM gate: $st"))
    end

    pos <= nbytes || throw(ArgumentError("cannot parse QASM gate: $st"))
    return name, param, strip(SubString(st, pos, nbytes))
end

"""
    parse_qasm(text::AbstractString) -> (n, gates)

Parse an OpenQASM 2.0 program string into `(n, gates)`, where `gates` is a
`Vector{Tuple{Symbol,Vector{Int}}}` ready for [`simulate`](@ref) (pass `n = n` to
preserve idle register qubits).  See [`load_qasm`](@ref) for supported constructs.
"""
function parse_qasm(text::AbstractString)
    cleaned = replace(text, r"//[^\r\n]*" => "")

    n = 0
    qreg = ""
    gates = Tuple{Symbol,Vector{Int}}[]

    for raw in split(cleaned, ';')
        st = strip(raw)
        isempty(st) && continue

        if occursin(r"^OPENQASM\b", st)
            occursin(r"^OPENQASM\s+2\.0$", st) ||
                throw(ArgumentError("only OpenQASM 2.0 is supported: $st"))
            continue
        elseif occursin(r"^include\b", st)
            occursin(r"^include\s+\"qelib1\.inc\"$", st) ||
                throw(ArgumentError("unsupported QASM include: $st"))
            continue
        elseif occursin(r"^creg\b", st)
            occursin(r"^creg\s+\w+\s*\[\s*[1-9]\d*\s*\]$", st) ||
                throw(ArgumentError("cannot parse creg declaration: $st"))
            continue
        elseif occursin(r"^barrier\b", st)
            n > 0 || throw(ArgumentError("qreg must be declared before a barrier"))
            operands = strip(SubString(st, nextind(st, length("barrier"))))
            isempty(operands) && throw(ArgumentError("barrier requires at least one operand"))
            for operand in split(operands, ',')
                op = strip(operand)
                op == qreg && continue
                mq = match(r"^(\w+)\s*\[\s*(\d+)\s*\]$", op)
                idx = mq === nothing ? nothing : tryparse(Int, mq.captures[2])
                mq !== nothing && mq.captures[1] == qreg && idx !== nothing && idx < n ||
                    throw(ArgumentError("invalid barrier operand: $op"))
            end
            continue
        elseif occursin(r"^gate\b", st)
            throw(ArgumentError("custom `gate` definitions are not supported: $st"))
        elseif occursin(r"^(?:measure|reset)\b", st)
            throw(ArgumentError("nonunitary QASM instructions are not supported: $st"))
        elseif occursin(r"^if\b", st)
            throw(ArgumentError("classical control (`if`) is not supported: $st"))
        elseif occursin(r"^qreg\b", st)
            m = match(r"^qreg\s+(\w+)\s*\[\s*(\d+)\s*\]$", st)
            m === nothing && throw(ArgumentError("cannot parse qreg declaration: $st"))
            isempty(qreg) || throw(ArgumentError("only one quantum register is supported"))
            qreg = String(m.captures[1])
            n_parsed = tryparse(Int, m.captures[2])
            n_parsed !== nothing && n_parsed > 0 ||
                throw(ArgumentError("qreg size must be a positive Int: $st"))
            n = n_parsed
            continue
        end

        n > 0 || throw(ArgumentError("qreg must be declared before gates"))
        name, param, rest = _split_gate_stmt(st)

        qs = Int[]
        for operand in split(rest, ',')
            op = strip(operand)
            mq = match(r"^(\w+)\s*\[\s*(\d+)\s*\]$", op)
            mq === nothing && throw(ArgumentError("invalid QASM qubit operand: $operand"))
            mq.captures[1] == qreg || throw(ArgumentError("unknown register $(mq.captures[1])"))
            q = tryparse(Int, mq.captures[2])
            q !== nothing && q < n ||
                throw(ArgumentError("QASM qubit $(mq.captures[2]) is out of range for register $qreg of size $n"))
            push!(qs, q + 1)
        end
        append!(gates, _emit_qasm_gate(name, param, qs))
    end

    n == 0 && throw(ArgumentError("no qreg declaration found in QASM input"))
    return n, gates
end

"""
    load_qasm(path) -> (n, gates)

Read and parse a supported OpenQASM 2.0 file into `(n, gates)`, where `gates` can
be passed to [`simulate`](@ref) with `n = n` to retain idle qubits.

QASM qubits are converted from 0-based `q[i]` to PhasePoly's 1-based qubit indices.
One quantum register, explicit indexed operands, and the built-in supported gates
are accepted.  `p`/`u1`/`phase`/`rz` angles must be multiples of `π/8`; `cp` angles
must be multiples of `π/4` (arbitrary arithmetic expressions over `+`, `-`, `*`, `/`,
parentheses, numbers, and `pi` are parsed).  Custom `gate` definitions, `measure`,
`reset`, and classical control (`if`) are rejected.  `creg` declarations and
`barrier`s do not affect the unitary state.  A program with non-leading `H` gates
must be passed as the second argument to `simulate` (after separating any desired
preparation layer).
"""
function load_qasm(path::AbstractString)
    isfile(path) || throw(ArgumentError("QASM file not found: $path"))
    return parse_qasm(read(path, String))
end
