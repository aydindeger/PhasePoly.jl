```@meta
CurrentModule = PhasePoly
```

# [OpenQASM 2.0](@id manual-qasm)

```@contents
Pages = ["qasm.md"]
Depth = 3
```

`PhasePoly.jl` includes a unitary-subset OpenQASM 2.0 parser accessible via [`load_qasm`](@ref)
(for files) and [`parse_qasm`](@ref) (for strings). Both return `(n, gates)` where `n` is the
declared `qreg` size and `gates` is a `Vector{Tuple{Symbol,Vector{Int}}}` with 0-based QASM
indices `q[i]` converted to `PhasePoly`'s 1-based qubit indices `i + 1`.

## Basic Usage

```@example qasm
using PhasePoly

qasm_src = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
h q[0]; h q[1]; h q[2];
cx q[0], q[1];
ccz q[0], q[1], q[2];
p(pi/8) q[2];          // √T (level-4 phase)
"""

n, gates = parse_qasm(qasm_src)
sim = simulate(gates; n = n)     # pass `n = n` to preserve idle qubits
(n = sim.n, gates = length(gates), X1 = expect(sim, ("X", 1)), ZZZ = expect(sim, "ZZZ"))
```

To load from disk, use `load_qasm(path)`:

```julia
np, psi     = load_qasm("prep.qasm")
nc, circuit = load_qasm("body.qasm")
sim = simulate(psi, circuit; n = max(np, nc))
```

!!! tip "Circuits with interior Hadamards"
    Passing `gates` as the single argument `simulate(gates; n = n)` requires all `h` gates
    to lead (forming the preparation layer). If your QASM file contains mid-circuit `h` gates,
    split off the leading preparation into `psi` and pass the remainder as `circuit`.
    In `simulate([], gates; n = n)` every `h` counts as an internal Hadamard.
    By default, more than 12 select [bounded-width contraction](@ref contraction).

## Supported QASM Subset

### Structural Statements

End each statement with a semicolon. Register names must be distinct and begin with a letter.

- `OPENQASM 2.0;` (optional, must come first if present)
- `include "qelib1.inc";` (optional; other includes are rejected)
- Single `qreg <name>[<n>];` declaration (`n >= 1`)
- `creg <name>[<k>];` declarations (validated and ignored)
- `barrier ...;` instructions on valid register qubits (validated and ignored)
- Line comments `// ...`

### Gates & Parameterized Rotations

- **Fixed gates**: `id`/`i`, `h`, `x`, `y`, `z`, `s`, `sdg`, `t`, `tdg`, `rt`/`rtdg`,
  `cx`/`cnot`, `swap`, `cz`, `cs`, `csdg`, `ct`, `ctdg`, `ccz`, `ccs`, `ccsdg`, `cccz`/`c3z`
  (case-insensitive).
- **Root-`T` aliases**: `roott`, `sqrtt`, `t^(1/2)` and daggers `roottdg`, `sqrttdg`,
  `t^(-1/2)`, `tdg^(1/2)`.
- **Single-qubit phase gates**: `p(θ)`, `u1(θ)`, `phase(θ)`, and `rz(θ)` whenever ``\theta``
  is an integer multiple of ``\pi/8``. The phase on ``|1\rangle`` takes at most two
  canonical gates. For instance, `p(-pi/8)` emits `[(:rTdg, [q])]`. An `rz` rotation
  can also emit a global phase.
- **Controlled phase gate**: `cp(θ)` whenever ``\theta`` is an integer multiple of ``\pi/4``
  (e.g., `cp(-pi/4)` emits `[(:CTdg, qs)]`).
- **Angle expressions**: Supports `+`, `-`, `*`, `/`, unary `+`/`-`, nested parentheses,
  floating-point literals, `pi` (case-insensitive), and implicit `pi` multiplication such as
  `2pi`. The parser evaluates expressions with `BigFloat` and accepts angles within
  ``10^{-12}`` of an integer in units of the gate's step (``\pi/8`` or ``\pi/4``).
  The maximum magnitude is ``10^{15}`` steps.

Use expressions such as `pi/4` to avoid decimal rounding. Angle evaluation uses
Julia's current `BigFloat` precision. The parser rejects a sum that loses a
nonzero addend and a final step count whose floating-point spacing exceeds the
tolerance. For example, at the default precision the `1e-100` in
`(1 + 1e-100 - 1) * 1e100 * pi/4` disappears in the first addition. The parser
raises an `ArgumentError` here. Simplify the expression to `pi/4` before import.
These checks cannot detect every possible cancellation in a numerical expression.

### Global Phase of `rz(θ)` vs `p(θ)`

Since ``R_z(\theta)=e^{-i\theta/2}P(\theta)``, `rz(3*pi/8) q[0];` emits
`(:T, [1])`, `(:rT, [1])` and `(:GP, [29])`. The `:GP` payload gives the global
phase in units of ``\pi/16``, with ``-3\equiv 29\pmod{32}``. It carries no qubit index.

```@example qasm_rz
using PhasePoly

_, grz = parse_qasm("qreg q[1]; h q[0]; rz(pi/2) q[0];")
_, gp  = parse_qasm("qreg q[1]; h q[0]; p(pi/2) q[0];")

(
    rz_sv = Vector(statevector(simulate(grz; n = 1))),
    p_sv  = Vector(statevector(simulate(gp; n = 1))),
    rz_2pi = amplitude(simulate(parse_qasm("qreg q[1]; rz(2*pi) q[0];")[2]; n = 1), 0),
)
```

## Rejected Constructs

The parser rejects all unsupported or malformed inputs immediately with an `ArgumentError`:

- Non-affine gates (`ccx`/`toffoli`, `cswap`/`fredkin`)
- Sub-``\pi/8`` single-qubit phases (e.g. `p(pi/16)`) or sub-``\pi/4`` controlled phases
- Custom `gate` definitions, `measure`, `reset`, and classical control (`if`)
- Multiple `qreg` declarations, out-of-range or duplicate qubit operands, unknown registers, or
  invalid angle expressions (such as division by zero)
