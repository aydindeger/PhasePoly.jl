```@meta
CurrentModule = PhasePoly
```

# PhasePoly.jl

**Fast exact simulation of phase-polynomial quantum circuits.**

`PhasePoly.jl` simulates quantum circuits built from affine basis permutations (`X`, `CX`,
`SWAP`), diagonal phase gates up to level 4 of the Clifford hierarchy (`Z`, `S`, `T`, `rT`,
`CZ`, `CS`, `CT`, `CCZ`, `CCS`, `CCCZ`), and Hadamard layers. Rather than forming a dense
``2^n`` statevector, it tracks the exact affine map and canonical single-parity phase
polynomial over the ``m`` free ``|+\rangle`` qubits and evaluates Pauli expectation values
through an exact iterative ``\mathbb{Z}_4`` Gauss-sum solver.

!!! note "Experimental package"
    `PhasePoly.jl` is under active development and the public API may evolve before `v1.0`.

## Key Capabilities

- **Polynomial-time Pauli expectations for level-3 circuits**: Evaluate single-qubit and
  arbitrary multi-qubit Pauli expectations ``\langle P \rangle`` via cached GF(2) affine
  factorization and exact ``\mathbb{Z}_4`` Gauss sums — scaling cleanly past ``n = 64``
  qubits where a ``2^n`` basis index cannot even fit in a 64-bit integer.
- **Level-4 (`√T`) phase support**: Supports `rT`/`rTdg`, `CT`/`CTdg`, `CCS`/`CCSdg`, and
  `CCCZ` by automatically aggregating cancelling parities and branching only over the ``t``
  surviving ``\sqrt{T}`` parities for the queried Pauli.
- **Zero-branch trailing Hadamard layers (`final_h`)**: Supports IQP / ``H \cdot D \cdot H``
  circuits by conjugating Pauli observables (`X ↔ Z`, `Y ↦ -Y`), plus direct single-amplitude
  queries ``\langle w | \psi \rangle`` without materialising the full statevector.
- **Mid-circuit Hadamards**: Expands non-leading `H` gates via ``H = (X + Z)/\sqrt{2}`` into
  a `BranchSumState` of ``2^h`` monomial branches (guarded by `max_h`).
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
given Pauli query.

| Operation | Complexity | Exponential Parameter |
|:----------|:-----------|:----------------------|
| Pauli expectation ``\langle P \rangle`` (level 3) | ``O(m^3/64 + L m)`` per query after cached ``O(n m^2/64)`` factorization | *(none)* |
| Pure ``Z``-type Pauli expectation (after `final_h`) | ``O(n)`` direct parity check | *(none)* |
| Pauli expectation ``\langle P \rangle`` (level 4 present) | Form construction plus ``2^t`` Gauss sums | ``t`` = surviving ``\sqrt{T}`` parities |
| Full sparse `statevector` | ``2^m`` per branch before `final_h`; sparse butterfly per `final_h` qubit | ``m`` = odd leading-`H` count |
| Single `amplitude` ``\langle w \| \psi \rangle`` | ``2^k`` | ``k = m - \operatorname{rank}(\text{pinning})`` |
| Trailing `final_h` layer | Pauli conjugation (`X ↔ Z`, `Y ↦ -Y`) for expectations | *(none)* |
| Mid-circuit `H` gates | ``2^h`` monomial branches | ``h`` = mid-circuit `H` count |

## Where to Go Next

- **[Circuits & Gates](@ref)**: Complete gate table, input state preparation, and global phase
  conventions.
- **[Observables & Amplitudes](@ref)**: Detailed usage of `expect`, `single_qubit_expectations`,
  `amplitude`, and `statevector`.
- **[Hadamard Layers & Level-4 Phases](@ref)**: Using `final_h`, mid-circuit `H`, and
  `rT`/`CT`/`CCS`/`CCCZ` effectively.
- **[OpenQASM 2.0](@ref manual-qasm)**: Loading and parsing QASM files and strings.
- **[Mathematical Foundations](@ref)**: Derivations of the canonical phase polynomial,
  iterative ``\mathbb{Z}_4`` Gauss-sum elimination, and ``\sqrt{T}`` branching.
- **[Examples](@ref)**: Worked examples including a 65-qubit hypergraph state and the
  `[[8,3,2]]` cube-code logical `CCZ`.
- **[API Reference](@ref)**: Complete docstrings for all exported types and functions.
