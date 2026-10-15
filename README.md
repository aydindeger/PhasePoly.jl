# PhasePoly.jl

[![CI](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/aydindeger/PhasePoly.jl/actions/workflows/CI.yml)
[![License: Apache 2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

PhasePoly.jl is an exact simulator for a structured class of quantum circuits. It represents
states by phase polynomials and evaluates many observables through Gauss sums, rather than by
building a dense `2^n` statevector.

**Experimental package.** PhasePoly.jl is not stable yet, and the public interface may change.

A typical simulation starts from `|0…0>`. If some qubits should begin in `|+>`, put `H` gates
on those qubits at the beginning; if not, the leading `H` layer is empty. After that, the
circuit uses the affine-permutation subset of monomial gates: basis permutations
such as `X`, `CX`, and `SWAP`, together with diagonal phase gates such as `Z`, `S`, `T`, `CZ`,
`CS`, and `CCZ`.

Level‑4 phase gates are also supported when they decompose into single-parity `√T` phases:
`rT`/`rTdg`, `CT`/`CTdg`, `CCS`/`CCSdg`, and `CCCZ`. This circuit shape covers
computational-basis inputs, `|+>`-type phase states such as `|->`, `|±i>`, and `T|+>`, and
entangled graph/hypergraph-state preparations. See [Input states](#input-states) for
examples.

Hadamards can appear in two other ways. A trailing Hadamard layer is passed separately with
`final_h`, and Pauli expectations fold that layer into the measured observable. Mid-circuit
Hadamards are supported by expanding each one into two monomial branches, so the cost grows
with the number of such gates. These cases are described in
[Final Hadamard layer](#final-hadamard-layer) and
[Mid-circuit Hadamard](#mid-circuit-hadamard).

Internally, a circuit of the form above is stored as a sum over the leading-`H` variables:

```
U |0…0>  =  e^{i θ0} 2^{-m/2}  Σ_x  e^{i φ(x)} |M(x)⟩
```

Here `n` is the total number of qubits, the sum runs over the `m` qubits with an odd number of
leading `H` gates, `M(x) = A x ⊕ b` is an affine map over GF(2), and `φ(x)` is a phase polynomial. The constant `θ0` is a tracked global phase.
For circuits with diagonal phases up to level 3 (`Z`, `S`, `T`, `CZ`, `CS`, `CCZ`), Pauli
expectations reduce to one quadratic Gauss sum with an `O(n³)` elimination kernel. When level‑4 gates
are present (`√T`, `CT`, `CCS`, `CCCZ`), each Pauli expectation branches over the `√T` terms
that survive that Pauli's phase difference and uses the same Gauss‑sum kernel, requiring `2^t` Gauss sums. A sparse statevector can also be materialised from the representation.

The phase representation and finite-sum algorithm introduce no sampling or truncation
approximation. Outputs use `Float64`/`ComplexF64`, so floating-point roundoff still applies.
The tests compare small circuits with independent dense calculations at numerical tolerances;
these checks are not a uniform error bound.

The package can materialise the sparse statevector, compute single-qubit Pauli expectations,
compute arbitrary Pauli-string expectations, compute one amplitude `⟨w|ψ⟩` without building
the full statevector, and load supported OpenQASM 2.0 programs. `statevector` and `amplitude`
include tracked global phases, for example the factor `i` in `Y = i·X·Z` and the half-angle
global phase in QASM `rz(θ)`.

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/aydindeger/PhasePoly.jl")
```

## Quick start

```julia
using PhasePoly

# State preparation: leading H gates select the |+> qubits; omitted qubits start in |0>.
# Further supported monomial gates can follow the leading H layer.
psi = [("H", [1]), ("H", [2]), ("H", [3]), ("Z", [2])]

# Circuit body: supported monomial gates.
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 3]), ("T", [1])]

sim = simulate(psi, circuit)        # n is inferred from the largest qubit index

# 1) the statevector (a SparseVector of length 2^n)
ψ = statevector(sim)

# 2) single-qubit expectations: NamedTuple of vectors (X, Y, Z)
sq = single_qubit_expectations(sim)
sq.X[1]                             # ⟨X₁⟩

# 3) single- and multi-qubit Pauli expectations
expect(sim, ("X", 1))              # single term ⟨X₁⟩
expect(sim, [("X", 1), ("Z", 3)]) # ⟨X₁ Z₃⟩, unlisted qubits = I
expect(sim, "XZY")               # full Pauli string, one character per qubit
```

Notation: `n` is the total number of qubits; `m` is the number of leading-`H` qubits
prepared in `|+>`; `t` is the number of `√T` terms that survive a particular Pauli
expectation. A simulator returned by `simulate` exposes the total qubit count as `sim.n`.

## Cost summary

The main costs are separated by what is being computed. Pauli expectations use the
Gauss-sum representation directly unless mid-circuit `H` gates are present. Statevectors and
individual amplitudes have their own support-size parameters.

| operation | cost | exponential parameter |
|---|---|---|
| Pauli expectation `⟨P⟩`, level‑3 phases | `O(n³ + L n²)` including form construction | *(none)* |
| Pauli expectation `⟨P⟩`, level‑4 (`√T`) present | preprocessing plus `2^t` Gauss sums | `t` = `√T` terms surviving `P` |
| full statevector | `2^m` per branch before `final_h`; support can grow | `m` = odd leading-H qubit count |
| single amplitude `⟨w\|ψ⟩` | `2^k` | `k = m − rank(pinning constraints)` |
| trailing `H` layer (`final_h`) | Pauli conjugation, which may change `t` | no additional branches |
| mid‑circuit `H` gates | branch factor `2^h` | `h` = mid‑circuit `H` count |

Here `L` is the stored phase-term count. The costs omit word-level bit-operation and
allocation overheads. The `O(n³)` shorthand refers to the Gauss kernel; a full `expect`
call also grows with circuit length through `L`. `single_qubit_expectations` makes `3n`
such queries, and each query rebuilds its affine factorization rather than sharing a
cached one.

## Input conventions

A program (both `psi` and `circuit`) is a vector of `(name, qubits)` tuples:

```julia
("H",   [1])         # gate name (case-insensitive string), qubit list (1-based)
("CCZ", [1, 2, 4])   # multi-qubit gate
("Z",   2)           # a bare integer is accepted for single-qubit gates
```

| name(s)        | meaning                         | qubits |
|----------------|---------------------------------|:------:|
| `H`            | Hadamard for the leading prep layer | 1      |
| `X`, `Y`, `Z`  | Pauli gates (`Y = i·X·Z`, phase tracked exactly) | 1 |
| `S`, `Sdg`     | phase `±π/2`                    | 1      |
| `T`, `Tdg`     | phase `±π/4`                    | 1      |
| `rT`, `rTdg`   | `√T = P(±π/8)` (**level 4**)    | 1      |
| `CX` / `CNOT`  | controlled‑NOT                  | 2      |
| `SWAP`         | swap                            | 2      |
| `CZ`           | controlled‑Z                    | 2      |
| `CS`, `CSdg`   | controlled‑`S`                  | 2      |
| `CT`, `CTdg`   | controlled‑`T` (`P(±π/4)`, lvl 4)| 2      |
| `CCZ`          | controlled‑controlled‑Z         | 3      |
| `CCS`, `CCSdg` | controlled‑controlled‑`S` (lvl 4)| 3      |
| `CCCZ`         | 3‑controlled‑Z (`CCCP(π)`, lvl 4)| 4      |

## Input states

The input is `|0…0⟩` followed by the gates in `psi`. Any `H` gates in `psi` must appear
before the other gates; repeated leading Hadamards on the same qubit cancel in pairs. The following single-qubit states can be prepared with the listed
gate sequences:

| input state | `psi` gates for that qubit |
|-------------|----------------------------|
| \|0⟩ | *(nothing)* |
| \|1⟩ | `X` |
| \|+⟩ | `H` |
| \|−⟩ | `H`, then `Z` |
| \|+i⟩ (Y eigenstate) | `H`, then `S` |
| \|−i⟩ (Y eigenstate) | `H`, then `Sdg` |
| T\|+⟩ (a magic state) | `H`, then `T` |
| √T\|+⟩ (a level‑4 magic state) | `H`, then `rT` |

`psi` may also contain supported multi-qubit monomial gates such as `CZ` and `CCZ`. The
`psi` / `circuit` split is organizational: `simulate(psi, circuit)` applies `psi` and then
`circuit`. Therefore the prepared input may be any state reachable from `|0…0⟩` by an
optional leading `H` layer followed by supported monomial gates, including graph and
hypergraph-state preparations.

```julia
# entangled input: |+++⟩ decorated with CZ and CCZ (a hypergraph state)
psi = [("H", [1]), ("H", [2]), ("H", [3]), ("CZ", [1, 2]), ("CCZ", [1, 2, 3])]
sim = simulate(psi)          # equivalent to simulate(psi, [])

# mixed single-qubit inputs: q1 = |−⟩, q2 = |+i⟩, q3 = |1⟩, then entangle 1–2 with CZ
psi = [("H", [1]), ("H", [2]), ("Z", [1]), ("S", [2]), ("X", [3]), ("CZ", [1, 2])]
sim = simulate(psi)
```

The placement rule does not require any `H` gates. For example, `|1⟩` is prepared with `X`,
and `|−⟩` is prepared with a leading `H` followed by `Z`.

## The statevector output

`statevector(sim)` returns a `SparseVector{ComplexF64,Int}` of length `2^n`. For a monomial
circuit without `final_h` or mid-circuit `H`, the state is a flat superposition over an affine
subspace with exactly `2^m` nonzero amplitudes, where `m` is the number of `|+>` qubits
(the number of qubits with an odd count of leading `H` gates in `psi`). Only nonzero amplitudes are stored. A `final_h`
layer or a mid-circuit `H` can increase the support size. PhasePoly re-exports `nnz` and
`findnz`:

```julia
ψ = statevector(sim)
nnz(ψ)            # = 2^m
findnz(ψ)         # (indices, amplitudes) of the nonzeros
Vector(ψ)         # convert to a dense Vector
```

Amplitude index `i` (0‑based) is the basis state with qubit `q` in bit `q-1` (qubit 1 =
least significant bit).

`statevector` raises an error when:
- `n > 62` on a 64-bit platform, because the basis index `2^n` no longer fits in `Int`. For larger systems, use
  `expect` or `single_qubit_expectations` instead of materialising the statevector. Without
  mid-circuit `H`, these expectation routines use the Gauss-sum path rather than the
  statevector.
- `2^m > max_nonzeros` (default `2^24`), because the sparse vector would exceed the default
  enumeration limit. The same guard checks the accumulated branch sum and a conservative
  generated-term bound for `final_h`, before cancellation. Use
  `statevector(sim; max_nonzeros = ...)` to set a different limit.

## Loading from OpenQASM 2.0

```julia
using PhasePoly

np, psi     = load_qasm("prep.qasm")      # state-preparation file
nc, circuit = load_qasm("body.qasm")      # circuit-body file
sim = simulate(psi, circuit; n = max(np, nc))

# A single file can also be loaded as one program.
n, program = load_qasm("full_circuit.qasm")
sim = simulate(program; n=n)              # preserve idle register qubits
```

The one-argument form requires all preparation Hadamards to lead. For a file with
interior Hadamards, split off the leading preparation layer and pass the rest as
`circuit`, or use `simulate([], program; n=n)` to branch over every Hadamard.

Supported QASM names are `h x y z s sdg t tdg rt/rtdg cx/cnot cz cs csdg ct ctdg swap ccz ccs ccsdg cccz id`.
The parametrised gates `rz/p/u1(θ)` are supported when `θ` is a multiple of `π/8`; `rz(θ)` keeps
the global phase from `rz(θ) = e^{-iθ/2} p(θ)`, which is visible in `statevector` and
`amplitude`. The parametrised gate `cp(θ)` is supported when `θ` is a multiple of `π/4`.
Root-`T` aliases include `roott`, `sqrtt`, and `t^(1/2)`; dagger aliases include `roottdg`,
`sqrttdg`, `t^(-1/2)`, and `tdg^(1/2)`.

Unsupported constructs, including `ccx`/Toffoli, sub-`π/8` single-qubit phases such as
`p(pi/16)`, custom `gate` definitions, measurement, reset, classical control, invalid operands,
and multiple quantum registers, raise errors. This is a unitary subset parser, not
a complete OpenQASM implementation. Only `include "qelib1.inc"` is accepted.

<a name="level4-phases-√t"></a>
## Level-4 phases (`√T`)

`√T = P(π/8)` is a level-4 phase gate. PhasePoly supports the level-4 gates that decompose
into single-parity `√T` phases:

| gate | arity `d` | angle | `√T` terms (`2^d − 1`) |
|------|:---------:|:-----:|:---:|
| `√T` / `rT`, `rTdg`  | 1 | `π/8` | 1  |
| `CT` / `CTdg`        | 2 | `π/4` | 3  |
| `CCS` / `CCSdg`      | 3 | `π/2` | 7  |
| `CCCZ` (= `CCCP(π)`) | 4 | `π`   | 15 |

For a given Pauli expectation, identical parity terms are combined, then only the `√T` parities that survive the phase difference are
branched over. The evaluator performs `2^t` Gauss sums, plus phase-form construction,
where `t` is the number of surviving
`√T` terms for that Pauli. The per-gate term count is `2^d - 1` for arity `d`; for example,
one `CCCZ` contributes up to 15 `√T` terms before observable-dependent cancellations.

`simulate` enforces default caps of `max_cccz = 4` and `max_ccs = 8`. These caps limit gate counts but can still permit impractically large branch counts.
They can be raised explicitly, for example
`simulate(psi, circuit; max_cccz = 6)`.

```julia
# √T|+>  =  (|0> + e^{iπ/8}|1>)/√2
s = simulate([("H", [1])], [("rT", [1])])
expect(s, ("X", 1))     # cos(π/8) ≈ 0.9239
expect(s, ("Y", 1))     # sin(π/8) ≈ 0.3827

# CCCZ on |++++>, decomposed into 15 single-parity √T phases
ccz4 = simulate([("H", [q]) for q in 1:4], [("CCCZ", [1, 2, 3, 4])])
expect(ccz4, "ZZZZ")
```

<a name="final-hadamard-layer"></a>
## Final Hadamard layer

Pass `final_h = [...]` to apply a Hadamard layer after the circuit body. This represents an
`H · D · H` structure without listing the trailing `H` gates in `circuit`.

For expectations, the trailing layer is handled by conjugating the observable on those qubits
(`X<->Z`, `Y->-Y`) and evaluating the result on the pre-`H` state. This does not introduce
the `2^h` branch factor used for mid-circuit `H` gates.

For amplitudes, `amplitude(sim, w)` uses the single-amplitude algorithm described below. Its
cost is `2^k`, where `k = m - rank` of the GF(2) constraints imposed by the fixed output bits.
A `final_h` layer on every qubit imposes no such output-bit constraints, so `k = m`.

```julia
psi     = [("H", [1]), ("H", [2]), ("H", [3])]
circuit = [("CZ", [1, 2]), ("T", [1]), ("CS", [2, 3])]      # diagonal body D
sim     = simulate(psi, circuit; final_h = [1, 2, 3])        # H on every qubit at the end

expect(sim, [("Z", 1), ("Z", 2)])    # final H folded into the observable
amplitude(sim, 0b101)                # ⟨101|ψ⟩, no statevector built
```

<a name="single-amplitudes"></a>
### Single amplitudes

`amplitude(sim, w)` returns the single amplitude `⟨w|ψ⟩` (with any `final_h` applied),
without materialising the statevector. Enumeration is capped by
`max_terms=2^24` per monomial branch; set `amplitude(sim, w; max_terms=...)`
explicitly to allow a larger sum. Machine-index overflow is rejected. `w` is the output bitstring as an integer
(`bit q-1` = qubit `q`) or a length‑`n` `0`/`1` vector / string:

```julia
amplitude(sim, 5)            # integer form
amplitude(sim, [1, 0, 1])    # 0/1 vector — the same state
```

The non-Hadamard output bits constrain the free variables over GF(2). The cost is `2^k`,
where `k = (#|+> qubits) - rank` of those constraints. A final-`H` layer on every qubit gives
the maximum value `k = m`. Without final Hadamards, a feasible output has `k=0`.
In a string/vector bit query, entry 1 is qubit 1: `"100"` on three qubits means
integer 1, not integer 4.

<a name="mid-circuit-hadamard"></a>
## Mid‑circuit Hadamard

An `H` in the circuit body is non-monomial. PhasePoly handles such gates by writing
`H = (X + Z)/√2` and summing the resulting `2^h` monomial branches, where `h` is the number
of mid-circuit `H` gates:

```julia
sim = simulate([("H", [1])], [("CX", [1, 2]), ("T", [2]), ("H", [2]), ("CZ", [1, 2])])
expect(sim, "ZZ")            # summed over 2^1 branches
```

The cost is exponential in `h`, so `simulate` caps this path with `max_h` (default 12). Use
`simulate(...; max_h = ...)` to set a different limit. This cap applies only to `H` gates in
the `circuit` body; any `H` gates in `psi` must still appear before the other prep gates.

For these multi-branch states, `expect` and `single_qubit_expectations` evaluate observables
on the internally materialised sparse branch sum (`2^h` branches, up to `2^m` amplitudes
each) rather than through the single Gauss-sum path. The polynomial single-Gauss-sum path applies to
level-3 circuits without mid-circuit `H`; level-4 queries may add `2^t` branching.

## Unsupported circuits

The following constructs are outside the supported representation and raise errors:

1. **Phases finer than `√T`** (level 5 and above). Examples include a single-qubit
   `P(π/16)`, controlled-`√T` (`CP(π/8)`), `CCT` (`CCP(π/4)`), `CCCS`, and 5-controlled-`Z`.
   These decompose into per-parity phases finer than `π/8`.
2. **Nonlinear permutations**, including `CCX`/Toffoli and `CSWAP`/Fredkin. They are monomial gates, but their classical
   actions are nonlinear over GF(2), outside this package's affine subset.

Mid-circuit `H` is supported through the branch-sum path described above, subject to `max_h`.

## Examples

Runnable scripts are in [`examples/`](examples):

```sh
julia --project=. examples/1_statevector.jl
```

| file | shows |
|------|-------|
| `1_statevector.jl`  | building the (sparse) statevector and reading its nonzeros |
| `2_expectations.jl` | single‑qubit, single‑term, list, and string Pauli expectations |
| `3_input_states.jl` | preparing \|0⟩, \|1⟩, \|±⟩, \|±i⟩, T\|+⟩, √T\|+⟩, and entangled inputs |
| `4_root_t.jl`       | `√T = P(π/8)` (level‑4) phases via √T-count branching |
| `5_load_qasm.jl`    | loading circuits from OpenQASM 2.0 and rejecting unsupported input |
| `6_random_circuit.jl` | random circuits on \|+…+⟩ and √T-branching cost scaling |
| `7_final_hadamard.jl` | a trailing `H · D · H` layer via `final_h` and individual amplitude queries |
| `8_physical_measures.jl` | recipes for probabilities, correlators, entropies, fidelity, and magic, plus a 65-qubit hypergraph application |
| `9_code_compiled_reference.jl` | cube-code logical CCZ, signed logical Pauli references, and a small fidelity-estimation example |

The purity, entanglement-entropy and magic functions in `8_physical_measures.jl` are
recipes built on the exported API, not package exports; their exhaustive forms are
exponential in the number of qubits involved. `9_code_compiled_reference.jl` implements
the eight-qubit cube-code gate correspondence from
[Deger et al., arXiv:2607.08396](https://arxiv.org/abs/2607.08396); it enumerates its
small relevance distribution explicitly and does not implement that work's MPS sampler.

## Citation

If you use PhasePoly.jl in your research, please cite it:

> Aydin Deger, *PhasePoly.jl: Observables from affine phase-polynomial quantum circuits*, https://github.com/aydindeger/PhasePoly.jl (2026).

A BibTeX entry is in [CITATION.bib](CITATION.bib)

## About the author

PhasePoly.jl is developed by **Aydin Deger**
([deger.xyz](https://deger.xyz) · [ORCID 0000‑0002‑6351‑4768](https://orcid.org/0000-0002-6351-4768)).

## License

Apache‑2.0 — see [LICENSE](LICENSE).
