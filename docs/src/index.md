```@meta
CurrentModule = PhasePoly
```

# PhasePoly.jl

**Fast exact simulation of phase-polynomial quantum circuits.**

`PhasePoly.jl` simulates quantum circuits built from affine basis permutations (`X`, `CX`,
`SWAP`), diagonal phase gates up to level 4 of the Clifford hierarchy (`Z`, `S`, `T`, `rT`,
`CZ`, `CS`, `CT`, `CCZ`, `CCS`, `CCCZ`), and Hadamard layers. For a single branch it tracks the
affine map and phase polynomial on the ``m`` free ``|+\rangle`` qubits. It evaluates Pauli
expectations using parity relations, quadratic Gauss sums or
[bounded-width contraction](@ref contraction) without forming a statevector.
The affine map and phase coefficients use exact integer arithmetic. Amplitudes and
expectations use `ComplexF64` and `Float64`, so the results are subject to roundoff.

!!! note "Experimental package"
    `PhasePoly.jl` is under active development and the public API may evolve before `v1.0`.

## Key Capabilities

- **Polynomial-time Pauli expectations for a level-3 affine phase state**. Evaluate single-qubit and
  arbitrary multi-qubit Pauli expectations ``\langle P \rangle`` via cached GF(2) affine
  factorization and exact ``\mathbb{Z}_4`` Gauss sums — scaling cleanly past ``n = 64``
  qubits where a ``2^n`` basis index cannot even fit in a 64-bit integer.
- **Level-4 (`√T`) phase support**: Supports `rT`/`rTdg`, `CT`/`CTdg`, `CCS`/`CCSdg`, and
  `CCCZ`. The evaluator combines repeated phase terms and looks for binary relations
  among the surviving odd parities. Disjoint groups of relations can be summed independently.
- **Zero-branch trailing Hadamard layers (`final_h`)**: Supports IQP / ``H \cdot D \cdot H``
  circuits by conjugating Pauli observables (`X ↔ Z`, `Y ↦ -Y`), plus direct single-amplitude
  queries ``\langle w | \psi \rangle`` without materialising the full statevector.
- By default up to 12 **internal Hadamards** use branch expansion. Larger
  counts use [bounded-width contraction](@ref contraction).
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

Here ``n`` counts data qubits, ``m`` counts qubits with an odd number of leading
Hadamards, and ``h`` counts Hadamards in `circuit`. On a single branch, ``L`` counts
phase terms after aggregation and ``t`` counts ``\sqrt{T}`` parities surviving a Pauli query.
Each single-branch mask occupies ``W=\max(1,\lceil m/64\rceil)`` machine words.
The first query on an [`AffinePhaseState`](@ref) builds
the affine factorization and phase tables in ``O((nm+L)W+n)`` word operations.

| Operation | Complexity | Exponential Parameter |
|:----------|:-----------|:----------------------|
| Level-3 Pauli query on one branch | ``O((n+m^2+Lm)W)`` per cached query | *(none)* |
| Pure ``Z``-type Pauli on one branch after `final_h` conjugation | ``O(nW)`` cached parity check | *(none)* |
| Level-4 Pauli query on one branch | Binary solves and ``2^g`` products, four Gauss sums for paired masks, or a fallback chosen by ``t`` | ``g`` coupled relations, ``t`` for explicit sums, or contraction width |
| Pauli contraction | Up to ``2^{w+1}`` entries in one elimination step | ``w`` = largest number of remaining neighbours |
| Sparse `statevector` | Enumerate paths before `final_h`, then apply the sparse Hadamard layer | ``m`` bits per branch or ``m+h`` for `ContractionState` |
| Single `amplitude` | Sum ``2^k`` terms after solving the binary constraints | ``k`` = free bits remaining after fixing the output |
| Trailing `final_h` layer | Pauli conjugation (`X ↔ Z`, `Y ↦ -Y`) for expectations | *(none)* |
| Mid-circuit `H` gates (branch expansion) | ``2^h`` monomial branches | ``h`` = mid-circuit `H` count |

For the parity sum, ``g`` counts the relations left after selecting a
set with disjoint supports. The single-branch evaluator chooses the method per observable.
If the [parity shortcuts](@ref parity-example) fail, it uses ``2^t`` Gauss sums
for ``t<20`` and contraction for ``t\geq20``.

A [`ContractionState`](@ref) handles all internal Hadamards jointly. This is
the default above 12 internal Hadamards. Pass `max_width` to [`simulate`](@ref)
to select it directly. The [worked example](@ref contraction) explains why two
observables on the same state can need different widths.

For a `BranchSumState`, the first expectation query normally caches a sparse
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
- **[Examples](@ref)**: Worked examples including a 65-qubit hypergraph state and the
  `[[8,3,2]]` cube-code logical `CCZ`.
- **[API Reference](@ref)**: Complete docstrings for all exported types and functions.
