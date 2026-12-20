# Minimal OpenQASM 2.0 parser for the supported affine/phase-polynomial gate subset.

# ---------------------------------------------------------------------
#  Recursive-descent arithmetic angle parser (+, -, *, /, unary ±, (), pi)
# ---------------------------------------------------------------------

mutable struct _AngleParser
    const src::String
    pos::Int
    const len::Int
end

_AngleParser(str::AbstractString) = (s = String(str); _AngleParser(s, 1, ncodeunits(s)))

function _skip_ws!(p::_AngleParser)
    while p.pos <= p.len && isspace(Char(codeunit(p.src, p.pos)))
        p.pos += 1
    end
end

@inline _peek(p::_AngleParser) = p.pos <= p.len ? Char(codeunit(p.src, p.pos)) : '\0'

const _ANGLE_TOL = 1e-12  # in units of the gate's angle step

# Keep extra precision until the angle is converted to an integer gate
# count. In Float64, for example, 1e16 + pi/4 - 1e16 loses the rotation.
function _parse_expr!(p::_AngleParser, raw::AbstractString)::BigFloat
    val = _parse_term!(p, raw)
    while true
        _skip_ws!(p)
        ch = _peek(p)
        if ch == '+' || ch == '-'
            p.pos += 1
            rhs = _parse_term!(p, raw)
            # Even BigFloat can lose a whole gate when very large terms cancel.
            max(eps(val), eps(rhs)) <= _ANGLE_TOL * (π / 8) ||
                throw(ArgumentError("insufficient precision for angle: $raw"))
            # A later multiplication can amplify even a tiny lost addend,
            # as in (1 + 1e-100 - 1) * 1e100.
            ch == '-' && (rhs = -rhs)
            result = val + rhs
            if (!iszero(rhs) && result == val) || (!iszero(val) && result == rhs)
                throw(ArgumentError("insufficient precision for angle: $raw"))
            end
            val = result
        else
            return val
        end
    end
end

function _parse_term!(p::_AngleParser, raw::AbstractString)::BigFloat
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
            iszero(denom) && throw(ArgumentError("division by zero in angle: $raw"))
            val /= denom
        else
            return val
        end
    end
end

function _parse_unary!(p::_AngleParser, raw::AbstractString)::BigFloat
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
            if after > p.len
                p.pos = after
                return true
            end
            ca = Char(codeunit(p.src, after))
            if !(isletter(ca) || isdigit(ca) || ca == '_')
                p.pos = after
                return true
            end
        end
    end
    return false
end

function _parse_atom!(p::_AngleParser, raw::AbstractString)::BigFloat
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
    _match_pi!(p) && return BigFloat(π)

    # Floating-point literal (digits, optional decimal point, optional exponent).
    m = match(r"^(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", SubString(p.src, p.pos))
    m === nothing && throw(ArgumentError("cannot parse angle: $raw"))
    val = parse(BigFloat, m.match)
    p.pos += ncodeunits(m.match)

    # Allow implicit multiplication before `pi`, e.g. `2pi/3`.
    _skip_ws!(p)
    _match_pi!(p) && (val *= π)
    return val
end

function _parse_angle(str::AbstractString, divisor::Int)
    isascii(str) || throw(ArgumentError("cannot parse angle: $str"))
    p = _AngleParser(str)
    val = _parse_expr!(p, str)
    _skip_ws!(p)
    p.pos > p.len || throw(ArgumentError("cannot parse angle: $str"))
    isfinite(val) || throw(ArgumentError("non-finite angle: $str"))
    units = val * divisor / π
    abs(units) <= 1e15 || throw(ArgumentError("phase angle is too large: $str"))
    eps(units) <= _ANGLE_TOL || throw(ArgumentError("insufficient precision for angle: $str"))
    k = round(Int64, units)
    # Allow roundoff in decimal literals exported by circuit generators.
    abs(units - k) <= _ANGLE_TOL ||
        throw(ArgumentError("phase angle $str is not a multiple of π/$divisor"))
    return k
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
function _phase_gates(cr::Int64, q::Int; rz::Bool = false)
    out = Tuple{Symbol,Vector{Int}}[(g, [q]) for g in _PHASE1_DECOMP[mod(cr, 16) + 1]]
    if rz
        gp = Int(mod(-cr, 32))
        gp != 0 && push!(out, (:GP, [gp]))
    end
    return out
end

function _cphase_gates(cr::Int64, qs::Vector{Int})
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
    arity = get(_QASM_PARAM_ARITY, lname, 0)
    if arity != 0
        param === nothing && throw(ArgumentError("QASM gate $name requires an angle"))
        length(qs) == arity ||
            throw(ArgumentError("QASM gate $name expects $arity qubit(s), got $(length(qs))"))
        allunique(qs) || throw(ArgumentError("QASM gate $name needs distinct qubits"))
        lname == "cp" && return _cphase_gates(_parse_angle(param, 4), qs)
        return _phase_gates(_parse_angle(param, 8), qs[1]; rz = lname == "rz")
    end

    param !== nothing && throw(ArgumentError("QASM gate $name does not take a parameter"))

    uname = uppercase(name)
    nl = get(NONLINEAR_GATES, uname, nothing)
    nl !== nothing && throw(ArgumentError("$nl ($name) is not affine over GF(2)"))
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
    name_end = nextind(st, lastindex(m.match))
    pos = name_end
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
        pos > name_end || throw(ArgumentError("cannot parse QASM gate: $st"))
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
    cleaned = rstrip(replace(text, r"//[^\r\n]*" => ""))
    endswith(cleaned, ';') || throw(ArgumentError("QASM statements must end with a semicolon"))

    n = 0
    qreg = ""
    registers = Set{String}()
    gates = Tuple{Symbol,Vector{Int}}[]

    for (i, raw) in enumerate(eachsplit(cleaned, ';'))
        st = strip(raw)
        isempty(st) && continue

        if occursin(r"^OPENQASM\b", st)
            i == 1 || throw(ArgumentError("OPENQASM header must be the first statement"))
            occursin(r"^OPENQASM\s+2\.0$", st) ||
                throw(ArgumentError("only OpenQASM 2.0 is supported: $st"))
            continue
        elseif occursin(r"^include\b", st)
            occursin(r"^include\s+\"qelib1\.inc\"$", st) ||
                throw(ArgumentError("unsupported QASM include: $st"))
            continue
        elseif occursin(r"^(?:qreg|creg)\b", st)
            m = match(r"^(qreg|creg)\s+([A-Za-z][A-Za-z0-9_]*)\s*\[\s*([1-9]\d*)\s*\]$", st)
            m === nothing && throw(ArgumentError("cannot parse register declaration: $st"))
            kind, name, digits = m.captures
            name in registers && throw(ArgumentError("duplicate register name: $name"))
            push!(registers, name)
            regsize = tryparse(Int, digits)
            regsize !== nothing || throw(ArgumentError("register size must fit in Int: $st"))
            if kind == "qreg"
                isempty(qreg) || throw(ArgumentError("only one quantum register is supported"))
                qreg = String(name)
                n = regsize
            end
            continue
        elseif occursin(r"^barrier\b", st)
            n > 0 || throw(ArgumentError("qreg must be declared before a barrier"))
            operands = strip(SubString(st, nextind(st, length("barrier"))))
            isempty(operands) && throw(ArgumentError("barrier requires at least one operand"))
            for operand in eachsplit(operands, ',')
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
        end

        n > 0 || throw(ArgumentError("qreg must be declared before gates"))
        name, param, rest = _split_gate_stmt(st)

        qs = Int[]
        for operand in eachsplit(rest, ',')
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
are accepted. The angle step is `π/8` for `p`/`u1`/`phase`/`rz` and `π/4` for `cp`.
Angles may use `+`, `-`, `*`, `/`, parentheses, numbers and `pi`. In step units the
magnitude must be at most `1e15` and within `1e-12` of an integer. The parser
rejects detected precision loss. Custom `gate` definitions, `measure`,
`reset`, and classical control (`if`) are rejected.  `creg` declarations and
`barrier`s do not affect the unitary state.  A program with non-leading `H` gates
must be passed as the second argument to `simulate` (after separating any desired
preparation layer).
"""
function load_qasm(path::AbstractString)
    isfile(path) || throw(ArgumentError("QASM file not found: $path"))
    return parse_qasm(read(path, String))
end
