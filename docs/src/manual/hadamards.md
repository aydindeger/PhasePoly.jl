```@meta
CurrentModule = PhasePoly
```

# Hadamard Layers & Level-4 Phases

```@contents
Pages = ["hadamards.md"]
Depth = 3
```

Because Hadamard gates are non-monomial, where they appear in a circuit determines how
`PhasePoly.jl` handles them and what the computational cost is.

## The Three Places Hadamards Can Appear

### 1. Leading Preparation Layer (`psi`)

Any `H` gates at the start of `psi` select the ``m`` free variables prepared in ``|+\rangle``.
Repeated leading `H` gates on the same qubit cancel in pairs. Leading `H` gates never create
branches; they define the domain ``\{0, 1\}^m`` of the phase polynomial.

All `H` gates in `psi` must appear before any other non-identity gates.

### 2. Trailing Hadamard Layer (`final_h`)

Circuits of the IQP / Clifford-magic sandwich form

```math
|\psi\rangle = H_{\text{final}} \cdot U_{\text{monomial}} \cdot H_{\text{init}} |0\dots 0\rangle
```

are simulated by passing the trailing Hadamard qubits via the `final_h` keyword argument
(rather than listing those `H` gates in `circuit`):

```@example finalh
using PhasePoly

psi     = [("H", 1), ("H", 2), ("H", 3)]
circuit = [("CZ", [1, 2]), ("T", 1), ("CS", [2, 3]), ("S", 2)]
sim     = simulate(psi, circuit; final_h = [1, 2, 3])
```

- **Expectations**: `final_h` is folded directly into the measured Pauli by conjugation
  (``H X H = Z``, ``H Z H = X``, ``H Y H = -Y``) with **zero extra branches**. Note that
  swapping ``X \leftrightarrow Z`` on `final_h` qubits can change which ``\sqrt{T}`` parities
  survive when level-4 gates are present.
- **Amplitudes**: `amplitude(sim, w)` sums over the ``2^k`` subspace compatible with the
  non-`final_h` bits, with ``k = m`` when `final_h` covers every qubit.
- **Statevectors**: `statevector(sim)` applies `final_h` qubit-by-qubit using a sparse
  Hadamard butterfly, cancelling exact zeros at each step and enforcing `max_nonzeros`.

```@example finalh
(
    Z1Z2  = expect(sim, [("Z", 1), ("Z", 2)]),
    amp_5 = amplitude(sim, 0b101),
    sv_nnz = nnz(statevector(sim)),
)
```

!!! note "Distinct qubits in `final_h`"
    `final_h` specifies a single trailing layer of Hadamards, so duplicate qubit indices in
    `final_h` are rejected with an `ArgumentError`.

### 3. Mid-Circuit Hadamards (`circuit`)

Any `H` gate in `circuit` is expanded via ``H = (X + Z)/\sqrt{2}``, turning a circuit with
``h`` mid-circuit `H` gates into a [`BranchSumState`](@ref) holding ``2^h`` affine-phase
branches:

```@example midh
using PhasePoly

psi     = [("H", 1)]
circuit = [("CX", [1, 2]), ("T", 2), ("H", 2), ("CZ", [1, 2])]
sim     = simulate(psi, circuit)
```

```@example midh
(
    branches = length(sim.branches),
    ZZ       = expect(sim, "ZZ"),
    amp_00   = amplitude(sim, 0),
)
```

- Because branch count scales as ``2^h``, `simulate` enforces `max_h = 12` by default; pass
  `max_h = ...` to override.
- For [`BranchSumState`](@ref), `expect` and `single_qubit_expectations` evaluate observables
  on a cached sparse branch-sum statevector (guarded by `max_nonzeros`), whereas `amplitude`
  sums each branch independently without building the statevector.

## Level-4 Phases (`√T` Rung)

`PhasePoly.jl` supports all level-4 diagonal gates whose inclusion-exclusion expansion stays
on the ``\pi/8`` (`√T`) grid:

| Gate | Arity ``d`` | Full Angle | Single-Parity ``\sqrt{T}`` Terms (``2^d - 1``) |
|:-----|:-----------:|:----------:|:----------------------------------------------:|
| `rT`, `rTdg` | 1 | ``\pm \pi/8`` | 1 |
| `CT`, `CTdg` | 2 | ``\pm \pi/4`` | 3 |
| `CCS`, `CCSdg` | 3 | ``\pm \pi/2`` | 7 |
| `CCCZ` | 4 | ``\pi`` | 15 |

```@example lvl4
using PhasePoly

# √T|+⟩ = (|0⟩ + e^{iπ/8}|1⟩)/√2
srt = simulate([("H", 1)], [("rT", 1)])
(X = expect(srt, "X"), cos_pi8 = cospi(1 / 8), Y = expect(srt, "Y"), sin_pi8 = sinpi(1 / 8))
```

```@example lvl4
# CCCZ on |++++⟩
ccz4 = simulate([("H", q) for q in 1:4], [("CCCZ", [1, 2, 3, 4])])
(XXXX = expect(ccz4, "XXXX"), ZZZZ = expect(ccz4, "ZZZZ"))
```

### Parity Cancellation & Cost Guards

When level-4 gates are applied:

1. All parities are aggregated modulo ``2\pi`` in `sim.state.phase`. If two ``\sqrt{T}``
   parities coincide (or cancel through an `X` gate), their odd parts combine into an even
   level-3 phase or vanish completely.
2. When evaluating `expect(sim, P)`, only the ``t`` remaining ``\sqrt{T}`` parities with
   ``\langle \alpha, a' \rangle = 1`` survive the Pauli difference and require branching
   (``2^t`` calls to the ``\mathbb{Z}_4`` Gauss-sum kernel). Pure ``Z``-type queries have
   ``t = 0`` and evaluate in ``O(n)``.
3. To prevent accidental worst-case blowups, `simulate` enforces default raw gate-count caps
   of `max_cccz = 4` and `max_ccs = 8`. Pass larger values explicitly (e.g. `max_cccz = 6`)
   when querying low-weight observables whose surviving ``t`` remains small.
