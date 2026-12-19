# PhasePoly.jl

[![CI](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml)
[![Docs: stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://aydindeger.github.io/PhasePoly.jl/stable/)
[![Docs: dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://aydindeger.github.io/PhasePoly.jl/dev/)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

**PhasePoly.jl** is an exact Julia simulator for affine phase-polynomial quantum circuits.
Instead of forming a dense `2^n` statevector, it tracks the exact GF(2) affine map and
canonical single-parity phase polynomial over the `m` free `|+⟩` qubits and evaluates Pauli
expectation values through an exact iterative `ℤ₄` quadratic Gauss-sum solver.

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
  terms that cancel and simplify automatically; `expect` branches only over the `t` surviving
  `√T` parities (`2^t` Gauss sums).
- **Trailing Hadamards (`final_h`)**: Supports IQP / `H · D · H` circuits by conjugating Pauli
  observables (`X ↔ Z`, `Y ↦ −Y`) with zero extra branches, plus direct single-amplitude
  queries `⟨w|ψ⟩` without building the statevector.
- **Mid-circuit Hadamards**: Non-leading `H` gates in `circuit` expand as `H = (X + Z)/√2`
  into a `BranchSumState` of `2^h` monomial branches (capped by `max_h`).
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
amplitude(sim, 0b101)               # integer (LSB = qubit 1) or bitstring "101"

# 4) Sparse statevector of length 2^n (PhasePoly re-exports SparseVector, nnz, findnz)
ψ = statevector(sim)
nnz(ψ)                              # = 2^m before final_h / mid-circuit H
```

## Cost Summary

Here `n` is the total number of qubits, `m` is the number of qubits with an odd count of
leading `H` gates, `L` is the canonical phase-term count after aggregation, and `t` is the
number of `√T` parities surviving a given Pauli query.

| Operation | Cost | Exponential Parameter |
|:----------|:-----|:----------------------|
| Pauli expectation `⟨P⟩` (level-3 phases) | `O(m³/64 + L m)` per query after cached `O(n m²/64)` factorization | *(none)* |
| Pure `Z`-type Pauli expectation (after `final_h`) | `O(n)` direct parity check | *(none)* |
| Pauli expectation `⟨P⟩` (level-4 `√T` present) | Form construction plus `2^t` Gauss sums | `t` = surviving `√T` parities |
| Sparse `statevector` | `2^m` per branch before `final_h`; sparse butterfly per `final_h` qubit | `m` = odd leading-`H` count |
| Single `amplitude` `⟨w\|ψ⟩` | `2^k` | `k = m − rank(pinning)` |
| Trailing `final_h` layer | Pauli conjugation (`X ↔ Z`, `Y ↦ −Y`) | *(none)* |
| Mid-circuit `H` gates | `2^h` monomial branches | `h` = mid-circuit `H` count |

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

# Mid-circuit H expands via H = (X + Z)/√2 (capped by max_h = 12)
s_mh = simulate([("H", 1)], [("CX", [1, 2]), ("T", 2), ("H", 2), ("CZ", [1, 2])])
expect(s_mh, "ZZ")
```

Default safety guards: `max_cccz = 4`, `max_ccs = 8`, `max_h = 12`, `max_nonzeros = 2^24`,
and `max_terms = 2^24`. All can be overridden via keyword arguments.

### OpenQASM 2.0

```julia
n, gates = load_qasm("circuit.qasm")
sim = simulate(gates; n = n)

# Or parse a QASM string directly:
n2, g2 = parse_qasm("OPENQASM 2.0; qreg q[2]; h q[0]; cx q[0],q[1]; rz(pi/2) q[0];")
```

Supports `rz/p/u1/phase(θ)` for multiples of `π/8`, `cp(θ)` for multiples of `π/4`, full
arithmetic angle expressions (`+`, `-`, `*`, `/`, parentheses, `pi`), and rejects unsupported
or non-unitary constructs (`measure`, `reset`, `if`, custom `gate`, `ccx`, `cswap`, sub-`π/8`
phases).

## Documentation

Full guides, mathematical derivations, worked examples, and the complete API reference are
available in the **[PhasePoly.jl documentation](https://aydindeger.github.io/PhasePoly.jl/dev/)**:

- [Circuits & Gates](https://aydindeger.github.io/PhasePoly.jl/dev/manual/circuits/) — gate set, input state preparation, global phases
- [Observables & Amplitudes](https://aydindeger.github.io/PhasePoly.jl/dev/manual/observables/) — `expect`, `single_qubit_expectations`, `amplitude`, `statevector`
- [Hadamard Layers & Level-4 Phases](https://aydindeger.github.io/PhasePoly.jl/dev/manual/hadamards/) — `final_h`, mid-circuit `H`, `rT`/`CT`/`CCS`/`CCCZ`
- [OpenQASM 2.0](https://aydindeger.github.io/PhasePoly.jl/dev/manual/qasm/) — `load_qasm`, `parse_qasm`, angle parser
- [Mathematical Foundations](https://aydindeger.github.io/PhasePoly.jl/dev/theory/) — canonical phase polynomials, exact iterative `ℤ₄` Gauss sums, `√T` branching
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
| `4_root_t.jl` | Level-4 `√T = P(π/8)` phases and Bell-pair correlators |
| `5_load_qasm.jl` | Loading and parsing OpenQASM 2.0 circuits and rejecting unsupported input |
| `6_random_circuit.jl` | Random monomial circuits on `\|+…+⟩` and `√T`-branching scaling |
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
