"""
    PhasePoly

Exact phase-polynomial simulator for quantum circuits built from
affine basis permutations, supported diagonal phase gates (levels 1–4), and
Hadamard layers.  Integer affine maps and phase polynomials are tracked exactly;
numerical amplitudes and expectations are returned as `ComplexF64` and `Float64`.

The public API is:

* [`simulate`](@ref): build a compact simulator state from `psi` and `circuit`.
* [`statevector`](@ref): materialise the sparse statevector when requested.
* [`expect`](@ref): evaluate a Pauli expectation value.
* [`single_qubit_expectations`](@ref): evaluate all single-qubit Pauli expectations.
* [`amplitude`](@ref): compute a single amplitude `⟨w|ψ⟩` without the statevector.
* [`load_qasm`](@ref) / [`parse_qasm`](@ref): load or parse a supported OpenQASM 2.0 circuit.

For a single monomial branch ([`AffinePhaseState`](@ref)), expectations use a
cached GF(2) affine factorization and parity sums, quadratic Gauss sums or
bounded-width contraction. All three methods avoid materialising a statevector.

A trailing Hadamard layer may be passed via `simulate(...; final_h = [...])`.  It
is folded into Pauli observables by conjugation (`X ↔ Z`, `Y ↦ -Y`) with zero
extra branches, and is reflected in [`amplitude`](@ref) and [`statevector`](@ref).

By default, 1–12 mid-circuit Hadamards expand into a [`BranchSumState`](@ref).
Larger counts use a [`ContractionState`](@ref) that sums over auxiliary bits
jointly. Pass `max_width` to [`simulate`](@ref) to request contraction directly.
`H` gates in `psi` must still all lead.

Global phases are tracked exactly in `π/16` units (mod 32): `Y = i·X·Z` carries
its `i`, and QASM `rz(θ) = e^{-iθ/2} p(θ)` carries its half-angle phase (so `rz`
is `4π`-periodic, e.g. `rz(2π) = -I`).
"""
module PhasePoly

using SparseArrays

export AbstractPhasePolyState, AffinePhaseState, BranchSumState, ContractionState
export simulate, statevector, amplitude, expect, single_qubit_expectations
export load_qasm, parse_qasm
export SparseVector, nnz, findnz

include("bitmask.jl")
include("gates.jl")
include("state.jl")
include("gauss.jl")
include("contraction.jl")
include("expectations.jl")
include("simulate.jl")
include("statevector.jl")
include("amplitude.jl")
include("qasm.jl")

end # module
