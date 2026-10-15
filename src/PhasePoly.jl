"""
    PhasePoly

Phase-polynomial / Gauss-sum simulation for circuits built from affine basis
permutations, supported diagonal phases, and Hadamard layers. Integer affine and
phase data are tracked exactly; numerical amplitudes and expectations use
`ComplexF64` and `Float64`, respectively, and are subject to floating-point error.

The public API is:

* [`simulate`](@ref): build the compact simulator state from `psi` and `circuit`.
* [`statevector`](@ref): materialise the sparse statevector when explicitly requested.
* [`expect`](@ref): evaluate a Pauli expectation value.
* [`single_qubit_expectations`](@ref): evaluate all single-qubit Pauli expectations.
* [`amplitude`](@ref): read a single amplitude `<w|psi>` without the statevector.
* [`load_qasm`](@ref): parse a supported OpenQASM 2.0 circuit.

For a single monomial branch, expectations do not build a statevector.  Level-3 phase
circuits use a quadratic Gauss-sum kernel.  Circuits with single-qubit `sqrt(T)` phases
branch only over the `sqrt(T)` terms that survive the requested Pauli difference, then
reuse the same kernel.

A trailing Hadamard layer may be passed as `simulate(...; final_h = [...])`.  It is
free for [`expect`](@ref) (it conjugates the observable, `X<->Z`), and individual
post-final-`H` amplitudes are available via [`amplitude`](@ref).

A *mid-circuit* `H` in the body is also supported: it is expanded as `H = (X + Z)/sqrt(2)`
into a sum of `2^h` monomial branches (capped by `max_h`), so its cost is exponential in
the number of mid-circuit `H` gates.  `H` gates in `psi` must still all lead.  For these
multi-branch states, [`expect`](@ref) internally materialises the sparse branch-sum
vector (`2^m` amplitudes for `m` leading-`H` qubits, guarded like [`statevector`](@ref)),
so the Gauss-sum cost model applies only to the single-branch (no mid-`H`) case.

Global phases are tracked exactly (as integer multiples of `pi/16`): `Y = i*X*Z` carries
its `i`, and QASM `rz(theta) = e^{-i theta/2} p(theta)` carries its half-angle phase (so
`rz` is 4pi-periodic, e.g. `rz(2pi) = -I`).  [`statevector`](@ref) and [`amplitude`](@ref)
therefore match the standard conventions exactly, not just up to global phase.
"""
module PhasePoly

using SparseArrays

export simulate, statevector, amplitude, expect, single_qubit_expectations, load_qasm
export SparseVector, nnz, findnz

include("affine_state.jl")
include("gauss.jl")
include("expectations.jl")
include("simulate.jl")
include("statevector.jl")
include("amplitude.jl")
include("qasm.jl")

end # module
