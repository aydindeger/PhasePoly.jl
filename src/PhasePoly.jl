"""
    PhasePoly

Exact phase-polynomial / Gauss-sum simulator for quantum circuits built from
affine basis permutations, supported diagonal phase gates (levels 1–4), and
Hadamard layers.  Integer affine maps and phase polynomials are tracked exactly;
numerical amplitudes and expectations are returned as `ComplexF64` and `Float64`.

The public API is:

* [`simulate`](@ref): build a compact [`AffinePhaseState`](@ref) or
  [`BranchSumState`](@ref) from `psi` and `circuit`.
* [`statevector`](@ref): materialise the sparse statevector when requested.
* [`expect`](@ref): evaluate a Pauli expectation value.
* [`single_qubit_expectations`](@ref): evaluate all single-qubit Pauli expectations.
* [`amplitude`](@ref): compute a single amplitude `⟨w|ψ⟩` without the statevector.
* [`load_qasm`](@ref) / [`parse_qasm`](@ref): load or parse a supported OpenQASM 2.0 circuit.

For a single monomial branch ([`AffinePhaseState`](@ref)), expectations use an
exact parity sum or an iterative `Z_4` quadratic Gauss sum with a cached GF(2)
affine factorization. Neither path materialises a statevector. With level-4
phases, the parity sum can combine disjoint relations independently. The
fallback branches over the `√T` parities that survive the Pauli difference.

A trailing Hadamard layer may be passed via `simulate(...; final_h = [...])`.  It
is folded into Pauli observables by conjugation (`X ↔ Z`, `Y ↦ -Y`) with zero
extra branches, and is reflected in [`amplitude`](@ref) and [`statevector`](@ref).

Mid-circuit `H` gates in `circuit` expand as `H = (X + Z)/√2` into a
[`BranchSumState`](@ref) of `2^h` monomial branches (capped by `max_h`).  `H`
gates in `psi` must still all lead.

Global phases are tracked exactly in `π/16` units (mod 32): `Y = i·X·Z` carries
its `i`, and QASM `rz(θ) = e^{-iθ/2} p(θ)` carries its half-angle phase (so `rz`
is `4π`-periodic, e.g. `rz(2π) = -I`).
"""
module PhasePoly

using SparseArrays

export AbstractPhasePolyState, AffinePhaseState, BranchSumState
export simulate, statevector, amplitude, expect, single_qubit_expectations
export load_qasm, parse_qasm
export SparseVector, nnz, findnz

include("bitmask.jl")
include("gates.jl")
include("state.jl")
include("gauss.jl")
include("expectations.jl")
include("simulate.jl")
include("statevector.jl")
include("amplitude.jl")
include("qasm.jl")

end # module
