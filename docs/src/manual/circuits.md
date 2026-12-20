```@meta
CurrentModule = PhasePoly
```

# Circuits & Gates

```@contents
Pages = ["circuits.md"]
Depth = 3
```

## Program Conventions

Both `psi` (state preparation) and `circuit` (circuit body) are collections of `(name, qubits)`
pairs:

- `name` is a case-insensitive `String` or `Symbol` (for example `"CCZ"`, `"ccz"`, or `:CCZ`).
- `qubits` is a 1-based collection of distinct positive integers (e.g., `[1, 2, 3]` or `(1, 2)`),
  or a bare integer for single-qubit gates (e.g., `("H", 1)`).
- `simulate(psi, circuit)` applies `psi` followed by `circuit` to ``|0\dots 0\rangle``; the
  one-argument form `simulate(program)` is equivalent to `simulate(program, [])`.
- If `n` is omitted, it is inferred from the largest qubit index in `psi` and `circuit`. Pass
  `n = ...` explicitly to preserve idle qubits or simulate an empty program.

## Supported Gate Set

Every gate in `PhasePoly.jl` belongs to one of four categories:

| Gate Name(s) | Action / Phase | Arity | Clifford Hierarchy Level |
|:-------------|:---------------|:-----:|:------------------------:|
| `I`, `ID` | Identity (no-op) | 1 | 1 |
| `H` | Hadamard (leading prep layer, or mid-circuit branching) | 1 | 2 |
| `X`, `Y`, `Z` | Pauli gates (`Y = i·X·Z`, global phase tracked) | 1 | 1 |
| `S`, `Sdg` | ``P(\pm \pi/2) = \operatorname{diag}(1, \pm i)`` | 1 | 2 |
| `T`, `Tdg` | ``P(\pm \pi/4) = \operatorname{diag}(1, e^{\pm i\pi/4})`` | 1 | 3 |
| `rT`, `rTdg` (aliases: `RootT`, `SqrtT`, `T^(1/2)`, `RootTdg`, `SqrtTdg`, `T^(-1/2)`, `Tdg^(1/2)`) | ``\sqrt{T} = P(\pm \pi/8)`` | 1 | **4** |
| `CX` / `CNOT` | Controlled-NOT ``\|a, b\rangle \mapsto \|a, a \oplus b\rangle`` | 2 | 2 |
| `SWAP` | Swaps two qubits | 2 | 2 |
| `CZ` | Controlled-`Z` (phase ``\pi`` on ``\|11\rangle``) | 2 | 2 |
| `CS`, `CSdg` | Controlled-`S` (phase ``\pm \pi/2`` on ``\|11\rangle``) | 2 | 3 |
| `CT`, `CTdg` | Controlled-`T` (phase ``\pm \pi/4`` on ``\|11\rangle``) | 2 | **4** |
| `CCZ` | Controlled-controlled-`Z` (phase ``\pi`` on ``\|111\rangle``) | 3 | 3 |
| `CCS`, `CCSdg` | Controlled-controlled-`S` (phase ``\pm \pi/2`` on ``\|111\rangle``) | 3 | **4** |
| `CCCZ` / `C3Z` | 3-controlled-`Z` (phase ``\pi`` on ``\|1111\rangle``) | 4 | **4** |

!!! tip "Automatic simplification"
    Internally, every diagonal phase gate is compiled into canonical single-parity phase
    terms over the ``m`` free ``|+\rangle`` qubits. Identical parities cancel or merge modulo
    ``2\pi``, and deterministic ``|0\rangle`` / ``|1\rangle`` controls reduce the gate arity
    immediately (for example, `CCCZ` with a ``|1\rangle`` control becomes `CCZ`, and `CT` on
    a Bell pair collapses to `T` with zero level-4 branching).

## Input State Preparation

Simulation begins from ``|0\dots 0\rangle`` followed by `psi`. Any `H` gates in `psi` must
appear before all other non-identity gates; repeated leading `H` gates on the same qubit
cancel in pairs (``H^2 = I``).

| Desired Single-Qubit State | Gates in `psi` |
|:---------------------------|:---------------|
| ``\|0\rangle`` | *(none)* |
| ``\|1\rangle`` | `X` |
| ``\|+\rangle`` | `H` |
| ``\|-\rangle`` | `H`, then `Z` |
| ``\|+i\rangle`` | `H`, then `S` |
| ``\|-i\rangle`` | `H`, then `Sdg` |
| ``T\|+\rangle`` | `H`, then `T` |
| ``\sqrt{T}\|+\rangle`` | `H`, then `rT` |

After the leading `H` layer, `psi` may include multi-qubit monomial gates. For example,
`CZ` prepares graph-state edges, and `CCZ` and `CCCZ` add hyperedges on three and four
qubits respectively.

```@example inputs
using PhasePoly

# Mixed product input: q1 = |-⟩, q2 = |+i⟩, q3 = |1⟩, then entangle 1–2 with CZ
psi = [("H", 1), ("H", 2), ("Z", 1), ("S", 2), ("X", 3), ("CZ", [1, 2])]
sim = simulate(psi)
single_qubit_expectations(sim)
```

```@example inputs
# 3-qubit hypergraph state: CCZ |+++⟩
hg = simulate([("H", 1), ("H", 2), ("H", 3), ("CCZ", [1, 2, 3])])
expect(hg, ("X", 1))
```

## Global Phase Conventions

Global phases are tracked exactly as integer multiples of ``\pi/16`` (modulo 32), so
[`statevector`](@ref) and [`amplitude`](@ref) agree with standard unitary matrix definitions —
not only up to an overall phase:

- Pauli `Y` implements the exact matrix ``Y = i X Z = \begin{pmatrix} 0 & -i \\ i & 0 \end{pmatrix}``
  (so ``Y|0\rangle = i|1\rangle`` and ``Y|1\rangle = -i|0\rangle``).
- OpenQASM `rz(θ)` implements ``R_z(\theta) = e^{-i\theta/2} P(\theta)``, which is
  ``4\pi``-periodic (e.g., ``R_z(2\pi) = -I``).
- Negated parity phase shifts ``c(1 - \langle \alpha, x \rangle) = c - c \langle \alpha, x \rangle``
  and diagonal gates acting on deterministic ``|1\rangle`` controls fold their exact constant
  phases into `gp`.

```@example phases
using PhasePoly

sy = simulate([], [("Y", 1)]; n = 1)
(Y_on_0 = amplitude(sy, 1), Y_on_1 = amplitude(simulate([("X", 1)], [("Y", 1)]), 0))
```

## Unsupported Constructs

Inputs outside the supported affine phase-polynomial family fail fast with an `ArgumentError`:

1. **Nonlinear basis permutations**: `CCX` (Toffoli) and `CSWAP` (Fredkin) are monomial, but
   their classical actions are nonlinear over ``\mathbb{F}_2``.
2. **Phases finer than ``\sqrt{T}`` (level 5+)**: Single-qubit ``P(\pi/16)``, controlled-``\sqrt{T}``
   (`CP(π/8)`), `CCT`, `CCCS`, and 5-controlled-`Z` decompose into single-parity angles finer
   than ``\pi/8``.
3. **Invalid qubit specifications**: Out-of-range qubits, non-positive indices, wrong gate
   arity, or duplicate qubits in multi-qubit gates or `final_h`.
