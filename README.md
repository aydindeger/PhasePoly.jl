# PhasePoly.jl

[![CI](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml)
[![Docs: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://aydindeger.github.io/PhasePoly.jl/dev/)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**PhasePoly.jl** is an exact Julia simulator for affine phase-polynomial quantum circuits.
For single-branch circuits it tracks the GF(2) affine map and phase polynomial on
the `m` free `|+⟩` qubits. It evaluates Pauli expectations using parity relations
or quadratic Gauss sums without forming a statevector.

> **Experimental package.** PhasePoly.jl is under active development and the public API may
> evolve before `v1.0`.

## Overview

A single-branch simulation starts from `|0…0⟩`, applies an optional leading Hadamard layer on
`m` qubits (`psi`), and then applies affine basis permutations (`X`, `CX`, `SWAP`) and
diagonal phase gates up to level 4 of the Clifford hierarchy (`Z`, `S`, `T`, `rT`, `CZ`, `CS`,
`CT`, `CCZ`, `CCS`, `CCCZ`, and their daggers). Internally, this produces an `AffinePhaseState`:

```
U |0…0⟩  =  e^{i θ0} 2^{-m/2}  Σ_{x ∈ {0,1}^m}  e^{i φ(x)} |A x ⊕ b⟩
```

- **Exact level-3 Pauli expectations in polynomial time**: Evaluating `⟨P⟩` reduces to one
  iterative bitwise `ℤ₄` Gauss sum, reusing a cached GF(2) affine factorization across queries
  — scaling well past `n = 64` qubits.
- **Level-4 (`√T`) phases**: `rT`, `CT`, `CCS`, and `CCCZ` compile into canonical single-parity
  terms. Both `expect` and `single_qubit_expectations` automatically exploit
  relations among the surviving parities. They sum disjoint groups independently
  and fall back to explicit Gauss sums when needed.
- **Trailing Hadamards (`final_h`)**: Supports IQP / `H · D · H` circuits by conjugating Pauli
  observables (`X ↔ Z`, `Y ↦ −Y`) with zero extra branches, plus direct single-amplitude
  queries `⟨w|ψ⟩` without building the statevector.
- Every **mid-circuit Hadamard** in the second argument of `simulate(psi, circuit)`
  expands as `H = (X + Z)/√2`, including an `H` at the start of `circuit`.
  Putting `h` Hadamards there gives a `BranchSumState` of
  `2^h` monomial branches (capped by `max_h`). Put leading Hadamards in `psi`.
- **Exact global phases & OpenQASM 2.0**: Tracks global phases in `π/16` units (`Y = i·X·Z`,
  `rz(θ) = e^{-iθ/2} p(θ)`) and parses supported OpenQASM 2.0 files and strings via
  `load_qasm` and `parse_qasm`.

The algorithms introduce no sampling or truncation approximation (outputs use
`Float64`/`ComplexF64`, subject to standard floating-point roundoff).

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/aydindeger/PhasePoly.jl")
```

## Quick Start

```julia
using PhasePoly

# Leading H gates choose the |+⟩ qubits; omitted qubits start in |0⟩.
# Supported monomial gates can follow the leading H layer in `psi`.
psi = [("H", [1]), ("H", [2]), ("H", [3]), ("Z", [2])]

# Circuit body: supported affine permutations and diagonal phase gates.
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 3]), ("T", [1])]

sim = simulate(psi, circuit)        # n is inferred from the largest qubit index

# 1) Single-qubit Pauli expectations: NamedTuple of vectors (X, Y, Z)
sq = single_qubit_expectations(sim)
sq.X[1]                             # ⟨X₁⟩

# 2) Arbitrary Pauli expectations (single term, sparse list, or full string)
expect(sim, ("X", 1))               # ⟨X₁⟩
expect(sim, [("X", 1), ("Z", 3)])   # ⟨X₁ Z₃⟩ (unlisted qubits = I)
expect(sim, "XZY")                  # full Pauli string, one character per qubit

# 3) Single amplitude ⟨w|ψ⟩ without building the full statevector
amplitude(sim, 0b001)               # qubit 1 is the least significant bit
amplitude(sim, "100")               # same output, qubit 1 is the first character

# 4) Sparse statevector of length 2^n (PhasePoly re-exports SparseVector, nnz, findnz)
ψ = statevector(sim)
nnz(ψ)                              # = 2^m before final_h / mid-circuit H
```

## Cost Summary

Here `n` is the total number of qubits, `m` is the number of qubits with an odd count of
leading `H` gates, `L` is the canonical phase-term count after aggregation, and `t` is the
number of `√T` parities surviving a given Pauli query. Each mask occupies
`W = max(1, ceil(m/64))` machine words. The expectation costs below assume a single
branch. Its first query also builds the affine factorization and phase tables in
`O((n m + L) W + n)` word operations.

| Operation | Cost | Exponential Parameter |
|:----------|:-----|:----------------------|
| Pauli expectation `⟨P⟩` (level-3 phases) | `O((n + m² + L m) W)` per cached query | *(none)* |
| Pure `Z`-type Pauli after conjugating by `final_h` | `O(n W)` cached parity check | *(none)* |
| Pauli expectation `⟨P⟩` (level-4 `√T` present) | Binary solves and `2^g` products, four Gauss sums for paired masks, or `2^t` Gauss sums | `g` coupled relations, or `t` surviving parities |
| Sparse `statevector` | `2^m` per branch before `final_h`; sparse butterfly per `final_h` qubit | `m` = odd leading-`H` count |
| Single `amplitude` `⟨w\|ψ⟩` | Solve the GF(2) constraints, then sum `2^k` terms per feasible branch | `k = m − rank(pinning)` |
| Trailing `final_h` layer | Pauli conjugation (`X ↔ Z`, `Y ↦ −Y`) | *(none)* |
| Mid-circuit `H` gates | `2^h` monomial branches | `h` = mid-circuit `H` count |

For `t ≥ 8`, the evaluator tries to express the quadratic phase using the
surviving masks. It skips this fit when only a sign remains. A binary solve
then selects the terms that contribute to the expectation. Only the `g`
relations left after grouping disjoint supports need explicit enumeration.
The current heuristics allow up to 16 coupled relations and an estimated
32 MiB for raw equation and kernel masks. If that method fails, the evaluator
checks whether all surviving masks form pairs `(u, u ⊻ f)` with the same nonzero
`f`. Conditioning on that shared parity takes four quadratic Gauss sums.
The remaining fallback can take exponential time and requires `t < 63` on
64-bit systems. See [the worked example](docs/src/manual/hadamards.md).

With mid-circuit `H` gates, the first expectation query normally caches a sparse
statevector before `final_h`. If `n > 62` on a 64-bit system or the branches
together cover more than `2^24` distinct basis states before interference, the
evaluator uses one auxiliary qubit per internal Hadamard and sums `2^h`
single-branch Pauli expectations. Each term has the costs above. The original
limits on materialising `statevector` still apply.

## Supported Gates

Programs are collections of `(name, qubits)` pairs (1-based qubit indices; bare integers are
accepted for single-qubit gates; names are case-insensitive strings or symbols).

| Gate(s) | Meaning | Qubits | Level |
|:--------|:--------|:------:|:-----:|
| `I`, `ID` | Identity (no-op) | 1 | 1 |
| `H` | Hadamard (leading prep layer, or mid-circuit) | 1 | 2 |
| `X`, `Y`, `Z` | Pauli gates (`Y = i·X·Z`, exact phase) | 1 | 1 |
| `S`, `Sdg` | Phase `±π/2` | 1 | 2 |
| `T`, `Tdg` | Phase `±π/4` | 1 | 3 |
| `rT`, `rTdg` | `√T = P(±π/8)` (`RootT`, `SqrtT`, `T^(1/2)`) | 1 | **4** |
| `CX` / `CNOT`, `SWAP` | Controlled-NOT, Swap | 2 | 2 |
| `CZ` | Controlled-`Z` | 2 | 2 |
| `CS`, `CSdg` | Controlled-`S` | 2 | 3 |
| `CT`, `CTdg` | Controlled-`T` (`CP(±π/4)`) | 2 | **4** |
| `CCZ` | Controlled-controlled-`Z` | 3 | 3 |
| `CCS`, `CCSdg` | Controlled-controlled-`S` | 3 | **4** |
| `CCCZ` / `C3Z` | 3-controlled-`Z` (`CCCP(π)`) | 4 | **4** |

Non-affine permutations (`CCX`/Toffoli, `CSWAP`/Fredkin) and phases finer than `√T` (level 5+)
are rejected with an `ArgumentError`.

## Feature Highlights

### Trailing Hadamard Layer (`final_h`) & Single Amplitudes

```julia
psi     = [("H", 1), ("H", 2), ("H", 3)]
circuit = [("CZ", [1, 2]), ("T", 1), ("CS", [2, 3]), ("S", 2)]
sim     = simulate(psi, circuit; final_h = [1, 2, 3])   # H · D · H without branching

expect(sim, [("Z", 1), ("Z", 2)])    # final H conjugated into the observable
amplitude(sim, [1, 0, 1])            # ⟨101|ψ⟩ (same as amplitude(sim, 5))
```

### Level-4 (`√T`) & Mid-Circuit `H`

```julia
# √T|+⟩ = (|0⟩ + e^{iπ/8}|1⟩)/√2
s_rt = simulate([("H", 1)], [("rT", 1)])
expect(s_rt, ("X", 1))               # cos(π/8) ≈ 0.9239

# All 64 odd parities flip, but the X expectation factors completely.
independent = simulate([(:H, q) for q in 1:64], [(:rT, q) for q in 1:64])
expect(independent, "X"^64)           # cos(π/8)^64

# Mid-circuit H expands via H = (X + Z)/√2 (capped by max_h = 12)
s_mh = simulate([("H", 1)], [("CX", [1, 2]), ("T", 2), ("H", 2), ("CZ", [1, 2])])
expect(s_mh, "ZZ")
```

`simulate` defaults to `max_cccz = 4`, `max_ccs = 8` and `max_h = 12`. The separate
`statevector` and `amplitude` calls accept `max_nonzeros` and `max_terms` respectively,
both defaulting to `2^24`. The first two gate limits count the input gates
before cancellations. Query cost depends on the observable and the surviving
parities. A large gate count alone cannot establish that simulation is hard.

### OpenQASM 2.0

```julia
n, gates = load_qasm("circuit.qasm")
sim = simulate(gates; n = n)

# Or parse a QASM string directly:
n2, g2 = parse_qasm("OPENQASM 2.0; qreg q[2]; h q[0]; cx q[0],q[1]; rz(pi/2) q[0];")
```

The one-argument form `simulate(gates; n = n)` requires all Hadamards to appear
at the start. For interior Hadamards, split off the preparation and call
`simulate(psi, circuit; n = n)`. A trailing Hadamard layer can go in `final_h`.

The angle step is `π/8` for `rz`, `p`, `u1` and `phase`, and `π/4` for `cp`.
In step units the parser accepts magnitudes up to `1e15` within `1e-12` of an
integer. Use expressions such as `pi/4` to avoid decimal rounding.
The [QASM guide](docs/src/manual/qasm.md) explains arithmetic expressions,
precision checks and unsupported instructions such as `measure` and `reset`.

## Documentation

Full guides, mathematical derivations, worked examples, and the complete API reference are
available in the **[PhasePoly.jl documentation](https://aydindeger.github.io/PhasePoly.jl/dev/)**:

- [Circuits & Gates](https://aydindeger.github.io/PhasePoly.jl/dev/manual/circuits/) — gate set, input state preparation, global phases
- [Observables & Amplitudes](https://aydindeger.github.io/PhasePoly.jl/dev/manual/observables/) — `expect`, `single_qubit_expectations`, `amplitude`, `statevector`
- [Hadamard Layers & Level-4 Phases](https://aydindeger.github.io/PhasePoly.jl/dev/manual/hadamards/) — `final_h`, mid-circuit `H`, `rT`/`CT`/`CCS`/`CCCZ`
- [OpenQASM 2.0](https://aydindeger.github.io/PhasePoly.jl/dev/manual/qasm/) — `load_qasm`, `parse_qasm`, angle parser
- [Mathematical Foundations](https://aydindeger.github.io/PhasePoly.jl/dev/theory/) — canonical phase polynomials, `ℤ₄` Gauss sums and level-4 parity relations
- [Examples](https://aydindeger.github.io/PhasePoly.jl/dev/examples/) & [API Reference](https://aydindeger.github.io/PhasePoly.jl/dev/api/)

To build the documentation locally:

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## Examples

Runnable scripts live in [`examples/`](examples) (`julia --project=. examples/1_statevector.jl`):

| File | Description |
|:-----|:------------|
| `1_statevector.jl` | Materialising a sparse statevector and inspecting nonzeros |
| `2_expectations.jl` | Single-qubit, single-term, list, and full-string Pauli expectations |
| `3_input_states.jl` | Preparing `\|0⟩`, `\|1⟩`, `\|±⟩`, `\|±i⟩`, `T\|+⟩`, `√T\|+⟩`, and entangled inputs |
| `4_root_t.jl` | Level-4 phases, Bell-pair correlators and 80 odd terms on disjoint triples |
| `5_load_qasm.jl` | Loading and parsing OpenQASM 2.0 circuits and rejecting unsupported input |
| `6_random_circuit.jl` | Random monomial circuits on `\|+…+⟩` and Pauli expectations |
| `7_final_hadamard.jl` | Trailing `H · D · H` layer via `final_h` and individual amplitudes |
| `8_physical_measures.jl` | Recipes for probabilities, correlators, entropies, magic, and a 65-qubit CCZ star |
| `9_code_compiled_reference.jl` | `[[8,3,2]]` cube-code logical `CCZ`, signed logical Paulis, and DFE reference ([arXiv:2607.08396](https://arxiv.org/abs/2607.08396)) |

## Citation

If you use PhasePoly.jl in your research, please cite it:

> Aydin Deger, *PhasePoly.jl: Fast exact simulation of phase-polynomial quantum circuits*, https://github.com/aydindeger/PhasePoly.jl (2026).

A BibTeX entry is in [CITATION.bib](CITATION.bib) and machine-readable metadata in
[CITATION.cff](CITATION.cff).

## Author & License

PhasePoly.jl is developed by **Aydin Deger**
([deger.xyz](https://deger.xyz) · [ORCID 0000-0002-6351-4768](https://orcid.org/0000-0002-6351-4768))
and licensed under the [Apache-2.0 License](LICENSE).
