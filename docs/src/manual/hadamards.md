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
- For [`BranchSumState`](@ref), `expect` and `single_qubit_expectations` cache the sparse
  statevector before `final_h`. This requires ``n \leq 62`` on a 64-bit system and enforces
  the default limit of ``2^{24}`` stored entries throughout construction. The `max_nonzeros`
  keyword on `statevector` applies only to that call. `amplitude` sums each branch independently.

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
@assert expect(ccz4, "XXXX") ≈ 3/4
(XXXX = expect(ccz4, "XXXX"), ZZZZ = expect(ccz4, "ZZZZ"))
```

The 15 terms in the table count the expansion of a single `CCCZ` before
aggregation. For `XXXX`, flipping all four bits changes only the eight parities
with odd support size. You can also check the result directly. The gate changes
the sign of `1111` alone, and `XXXX` exchanges that string with `0000`. Two of
the 16 strings therefore contribute a minus sign, giving ``(14-2)/16=3/4``.

### [How parity relations reduce the cost](@id parity-example)

For a single branch, `expect` and `single_qubit_expectations` use the same evaluator.
It combines phases on identical parities modulo ``2\pi``. For each Pauli, only the odd
multiples of ``\pi/8`` on parities flipped by that Pauli count towards ``t``. Pure
`I` and `Z` strings after `final_h` conjugation have ``t=0`` and cost ``O(nW)`` after
factorization, with ``W=\max(1,\lceil m/64\rceil)`` words per mask.

Consider three independent plus bits. Put a phase ``\theta=\pi/8`` on each bit and
on their XOR. Flipping all three bits flips all four parities. Their XOR vanishes,
so in the [Fourier expansion](@ref parity-sum) only the empty selection and the
selection of all four parities survive averaging. Together they give
``\cos^4\theta+(-i\sin\theta)^4=3/4``.

Repeat this on 20 disjoint triples. The 80 surviving parities give 20 independent
relations. Each acts on its own four terms, so the evaluator multiplies 20 small sums.

```@example lvl4
prep = [(:H, q) for q in 1:60]
gates = [(:rT, [q]) for q in 1:60]
for j in 1:3:60
    # Compute the XOR on the last bit, apply the phase, then restore the bit.
    append!(gates, [(:CX, [j, j+2]), (:CX, [j+1, j+2]), (:rT, [j+2]),
                    (:CX, [j+1, j+2]), (:CX, [j, j+2])])
end
value = expect(simulate(prep, gates), "X"^60)
@assert isapprox(value, 0.75^20; rtol=1e-12)
(computed=value, predicted=0.75^20)
```

### When explicit branching is used

For ``t\geq 8`` the evaluator tries the binary solves described in
[the derivation](@ref parity-sum). A phase that contributes only a sign needs
just the second solve. The memory estimate then uses ``m`` equations. When a
quadratic fit is needed, the estimate allows for ``m(m+1)/2`` equations.
The evaluator skips the solves if the estimated payload of the equation and
kernel masks exceeds 32 MiB. Total memory also includes solver temporaries.
If the quadratic phase cannot be fitted, or more than 16 coupled relations remain,
the evaluator uses the original expansion into ``2^t`` Gauss sums. Smaller queries
with ``t<8`` use that expansion directly. The expansion requires ``t<63`` on a
64-bit system and can become expensive well before this limit.

Separately, `simulate` checks raw gate counts before processing any observables.
The defaults are `max_cccz=4` and `max_ccs=8`. You can pass larger values
such as `max_cccz=6` when you have checked the expected query cost.
