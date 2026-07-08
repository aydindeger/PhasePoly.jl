# Minimal OpenQASM 2.0 loader for the supported monomial gate set.

function _parse_angle(str)
    s = replace(strip(str), " " => "")
    v = tryparse(Float64, s)
    v !== nothing && return v

    neg = startswith(s, "-")
    neg && (s = s[2:end])
    occursin("pi", s) || error("cannot parse angle: $str")

    pre, post = split(s, "pi"; limit = 2)
    coef = isempty(pre) ? 1.0 : parse(Float64, rstrip(pre, '*'))
    den = isempty(post) ? 1.0 :
          startswith(post, "/") ? parse(Float64, post[2:end]) :
          error("cannot parse angle: $str")
    a = coef * π / den
    neg ? -a : a
end

# `rz(θ) = e^{-iθ/2}·p(θ)` differs from `p/u1(θ) = diag(1, e^{iθ})` by a global phase
# (and is 4π-periodic, e.g. rz(2π) = -I).  With `rz = true` that phase is emitted as an
# exact (:GP, [-θ/2 in π/16 units]) term, so amplitudes match the standard convention.
function _phase_gates(θ, q; rz::Bool = false)
    c = θ / (π / 8)
    cr = round(Int, c)
    abs(c - cr) > 1e-9 &&
        error("phase angle $(θ) on qubit $(q - 1) is not a multiple of π/8")

    crm = mod(cr, 16)
    out = Tuple{Symbol,Vector{Int}}[]
    crm & 8 != 0 && push!(out, (:Z, [q]))
    crm & 4 != 0 && push!(out, (:S, [q]))
    crm & 2 != 0 && push!(out, (:T, [q]))
    crm & 1 != 0 && push!(out, (:rT, [q]))
    if rz
        gp = mod(-cr, 32)                  # -θ/2 = -cr·π/16, from the un-reduced cr
        gp != 0 && push!(out, (:GP, [gp]))
    end
    out
end

function _cphase_gates(θ, qs)
    length(qs) == 2 || error("cp(theta) expects 2 qubits")
    c = θ / (π / 4)
    cr = round(Int, c)
    abs(c - cr) > 1e-9 &&
        error("controlled phase angle $(θ) is not a multiple of π/4")

    cr = mod(cr, 8)
    out = Tuple{Symbol,Vector{Int}}[]
    cr & 4 != 0 && push!(out, (:CZ, qs))
    cr & 2 != 0 && push!(out, (:CS, qs))
    cr & 1 != 0 && push!(out, (:CT, qs))
    out
end

function _emit_gate(name, param, qs)
    name in ("cx", "cnot") && return [(:CX, qs)]
    name == "h" && return [(:H, qs)]
    name == "x" && return [(:X, qs)]
    name == "z" && return [(:Z, qs)]
    name == "s" && return [(:S, qs)]
    name == "sdg" && return [(:Sdg, qs)]
    name == "t" && return [(:T, qs)]
    name == "tdg" && return [(:Tdg, qs)]
    name in ("rt", "roott", "sqrtt", "t^(1/2)") && return [(:rT, qs)]
    name in ("rtdg", "roottdg", "sqrttdg", "t^(-1/2)", "tdg^(1/2)") && return [(:rTdg, qs)]
    name == "cz" && return [(:CZ, qs)]
    name == "cs" && return [(:CS, qs)]
    name == "csdg" && return [(:CSdg, qs)]
    name == "ct" && return [(:CT, qs)]
    name == "ctdg" && return [(:CTdg, qs)]
    name == "swap" && return [(:SWAP, qs)]
    name == "ccz" && return [(:CCZ, qs)]
    name == "ccs" && return [(:CCS, qs)]
    name == "ccsdg" && return [(:CCSdg, qs)]
    name in ("cccz", "c3z") && return [(:CCCZ, qs)]
    name == "y" && return [(:Z, qs), (:X, qs), (:GP, [8])]   # Y = i·X·Z
    name in ("id", "i") && return Tuple{Symbol,Vector{Int}}[]
    name == "rz" && return _phase_gates(_parse_angle(param), qs[1]; rz = true)
    name in ("p", "u1", "phase") && return _phase_gates(_parse_angle(param), qs[1])
    name == "cp" && return _cphase_gates(_parse_angle(param), qs)
    name in ("ccx", "toffoli") && error("Toffoli ($name) is not affine over GF(2)")
    error("unsupported QASM gate: $name")
end

"""
    load_qasm(path) -> (n, gates)

Parse a supported OpenQASM 2.0 file into `(n, gates)`, where `gates` can be
passed to [`simulate`](@ref).  QASM qubits are converted from 0-based `q[i]` to
PhasePoly's 1-based qubit indices.
"""
function load_qasm(path)
    isfile(path) || error("QASM file not found: $path")
    text = replace(read(path, String), r"//[^\n]*" => "")

    n = 0
    qreg = ""
    gates = Tuple{Symbol,Vector{Int}}[]

    for raw in split(text, ';')
        st = strip(raw)
        isempty(st) && continue
        if startswith(st, "OPENQASM") || startswith(st, "include") ||
           startswith(st, "creg") || startswith(st, "barrier")
            continue
        end
        startswith(st, "gate ") && error("custom `gate` definitions are not supported: $st")
        if startswith(st, "measure") || startswith(st, "reset")
            @warn("ignoring: $st")
            continue
        end

        if startswith(st, "qreg")
            m = match(r"qreg\s+(\w+)\s*\[\s*(\d+)\s*\]", st)
            m === nothing && error("cannot parse: $st")
            qreg != "" && error("only one quantum register is supported")
            qreg = m.captures[1]
            n = parse(Int, m.captures[2])
            continue
        end

        sp = split(st, r"\s+"; limit = 2)
        head = sp[1]
        rest = length(sp) == 2 ? sp[2] : ""
        pm = match(r"^(\w+)\(([^)]*)\)$", head)
        name = pm === nothing ? head : pm.captures[1]
        param = pm === nothing ? nothing : pm.captures[2]

        qs = Int[]
        for mq in eachmatch(r"(\w+)\s*\[\s*(\d+)\s*\]", rest)
            mq.captures[1] == qreg || error("unknown register $(mq.captures[1])")
            push!(qs, parse(Int, mq.captures[2]) + 1)
        end
        append!(gates, _emit_gate(lowercase(name), param, qs))
    end

    n == 0 && error("no qreg declaration found in $path")
    n, gates
end
