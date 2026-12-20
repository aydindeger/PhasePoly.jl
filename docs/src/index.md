```@meta
CurrentModule = PhasePoly
```

# PhasePoly.jl

**Fast exact simulation of phase-polynomial quantum circuits.**

`PhasePoly.jl` simulates quantum circuits built from affine basis permutations (`X`, `CX`,
`SWAP`), diagonal phase gates up to level 4 of the Clifford hierarchy (`Z`, `S`, `T`, `rT`,
`CZ`, `CS`, `CT`, `CCZ`, `CCS`, `CCCZ`), and Hadamard layers. For a single branch it tracks the
affine map and phase polynomial on the ``m`` free ``|+\rangle`` qubits. It evaluates Pauli
expectations using parity relations or quadratic Gauss sums without forming a statevector.
The affine map and phase coefficients use exact integer arithmetic. Amplitudes and
expectations use `ComplexF64` and `Float64`, so the results are subject to roundoff.

!!! note "Experimental package"
    `PhasePoly.jl` is under active development and the public API may evolve before `v1.0`.

## Key Capabilities

- **Polynomial-time Pauli expectations for level-3 circuits**: Evaluate single-qubit and
  arbitrary multi-qubit Pauli expectations ``\langle P \rangle`` via cached GF(2) affine
  factorization and exact ``\mathbb{Z}_4`` Gauss sums — scaling cleanly past ``n = 64``
  qubits where a ``2^n`` basis index cannot even fit in a 64-bit integer.
- **Level-4 (`√T`) phase support**: Supports `rT`/`rTdg`, `CT`/`CTdg`, `CCS`/`CCSdg`, and
  `CCCZ`. The evaluator combines repeated phase terms and looks for binary relations
  among the surviving odd parities. Disjoint groups of relations can be summed independently.
- **Zero-branch trailing Hadamard layers (`final_h`)**: Supports IQP / ``H \cdot D \cdot H``
  circuits by conjugating Pauli observables (`X ↔ Z`, `Y ↦ -Y`), plus direct single-amplitude
  queries ``\langle w | \psi \rangle`` without materialising the full statevector.
- Every `H` in the **circuit body** expands via ``H = (X + Z)/\sqrt{2}``. Passing
  ``h`` such gates gives a `BranchSumState` with ``2^h`` branches (guarded by `max_h`).
  Put preparation Hadamards at the start of `psi`.
- **Exact global phase tracking & OpenQASM 2.0**: Tracks global phases in exact ``\pi/16``
  units (`Y = i X Z`, `rz(θ) = e^{-i\theta/2} p(\theta)`), and parses OpenQASM 2.0 files or
  strings via [`load_qasm`](@ref) and [`parse_qasm`](@ref).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/aydindeger/PhasePoly.jl")
```

## Quick Start

```@example quickstart
using PhasePoly

# Leading H gates choose the |+⟩ qubits; omitted qubits start in |0⟩.
# Supported monomial gates can follow the leading H layer in `psi`.
psi = [("H", [1]), ("H", [2]), ("H", [3]), ("Z", [2])]

# Circuit body: supported affine-permutation and diagonal phase gates.
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 3]), ("T", [1])]

sim = simulate(psi, circuit)
```

From the simulator state `sim`, you can evaluate Pauli expectations, read individual
amplitudes, or materialise the sparse statevector:

```@example quickstart
# 1) All single-qubit Pauli expectations (reusing the cached evaluator)
sq = single_qubit_expectations(sim)
```

```@example quickstart
# 2) Single-term, sparse-list, and full-string Pauli expectations
(
    X1   = expect(sim, ("X", 1)),
    X1Z3 = expect(sim, [("X", 1), ("Z", 3)]),
    XZY  = expect(sim, "XZY"),
)
```

```@example quickstart
# 3) Single amplitude ⟨w|ψ⟩ without building the full statevector
amplitude(sim, 0b101)
```

```@example quickstart
# 4) Sparse statevector of length 2^n (with 2^m stored nonzeros)
ψ = statevector(sim)
(length = length(ψ), nonzeros = nnz(ψ))
```

## Cost Summary

Throughout the documentation, ``n`` denotes the total number of qubits, ``m`` the number of
qubits with an odd count of leading `H` gates, ``L`` the number of canonical phase-polynomial
terms after parity aggregation, and ``t`` the number of ``\sqrt{T}`` parities surviving a
given Pauli query. Each mask occupies ``W=\max(1,\lceil m/64\rceil)`` machine words.
The expectation costs below assume a single branch. Its first query also builds
the affine factorization and phase tables in ``O((nm+L)W+n)`` word operations.

| Operation | Complexity | Exponential Parameter |
|:----------|:-----------|:----------------------|
| Pauli expectation ``\langle P \rangle`` (level 3) | ``O((n+m^2+Lm)W)`` per cached query | *(none)* |
| Pure ``Z``-type Pauli after conjugating by `final_h` | ``O(nW)`` cached parity check | *(none)* |
| Pauli expectation ``\langle P \rangle`` (level 4 present) | Binary solves and ``2^g`` products, four Gauss sums for paired masks, or ``2^t`` Gauss sums | ``g`` coupled relations, or ``t`` surviving parities |
| Full sparse `statevector` | ``2^m`` per branch before `final_h`; sparse butterfly per `final_h` qubit | ``m`` = odd leading-`H` count |
| Single `amplitude` ``\langle w \| \psi \rangle`` | Solve the GF(2) constraints, then sum ``2^k`` terms per feasible branch | ``k = m - \operatorname{rank}(\text{pinning})`` |
| Trailing `final_h` layer | Pauli conjugation (`X ↔ Z`, `Y ↦ -Y`) for expectations | *(none)* |
| Mid-circuit `H` gates | ``2^h`` monomial branches | ``h`` = mid-circuit `H` count |

For the [parity sum](@ref parity-sum), ``g`` counts the relations left after selecting a
set with disjoint supports. The single-branch evaluator chooses the method per observable.
See [the worked example and limits](@ref parity-example).

With mid-circuit `H` gates, the first expectation query normally caches a sparse
statevector before `final_h`. If ``n>62`` on a 64-bit system or the branches
together cover more than ``2^{24}`` distinct basis states before interference,
the evaluator uses one auxiliary qubit per internal Hadamard and sums ``2^h``
single-branch Pauli expectations. Each term has the costs above. The original
limits on materialising [`statevector`](@ref) still apply.

## Where to Go Next

- **[Circuits & Gates](@ref)**: Complete gate table, input state preparation, and global phase
  conventions.
- **[Observables & Amplitudes](@ref)**: Detailed usage of `expect`, `single_qubit_expectations`,
  `amplitude`, and `statevector`.
- **[Hadamard Layers & Level-4 Phases](@ref)**: Using `final_h`, mid-circuit `H`, and
  `rT`/`CT`/`CCS`/`CCCZ` effectively.
- **[OpenQASM 2.0](@ref manual-qasm)**: Loading and parsing QASM files and strings.
- **[Mathematical Foundations](@ref)**: Derivations of the canonical phase polynomial,
  iterative ``\mathbb{Z}_4`` Gauss-sum elimination, and level-4 parity relations.
- **[Examples](@ref)**: Worked examples including a 65-qubit hypergraph state and the
  `[[8,3,2]]` cube-code logical `CCZ`.
- **[API Reference](@ref)**: Complete docstrings for all exported types and functions.
