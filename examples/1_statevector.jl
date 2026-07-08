# =====================================================================
#  1_statevector.jl -- materialise the statevector (as a SparseVector)
# =====================================================================
using PhasePoly
using Printf

# State prep: leading H gates pick the |+> qubits; everything else is |0>.
# Here qubits 1-4 are |+>; the gates on qubit 24 just stretch the register to
# n = 24 (so we can show off the *sparse* statevector — only 2^4 = 16 nonzeros).
psi     = [("H", [1]), ("H", [2]), ("H", [3]), ("H", [4]), ("X", [24])]
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("T", [1]), ("CS", [3, 4])]

##

sim = simulate(psi, circuit)              # n inferred = 24
@printf("simulated n = %d qubits\n", sim.n)

##

# statevector(sim) returns a SparseVector of length 2^n.  The state has exactly
# 2^(#|+> qubits) nonzero amplitudes, independent of n, so only those are stored.
# (PhasePoly re-exports `nnz`/`findnz`, so no separate `using SparseArrays`.)
ψ = statevector(sim)
@printf("statevector: length = 2^%d = %d,  stored nonzeros = %d\n\n",
        sim.n, length(ψ), nnz(ψ))

##

idx, amp = findnz(ψ)
println("nonzero amplitudes (qubit 1 = least significant bit):")
for row in 1:min(8, nnz(ψ))
    @printf("  |%s⟩  % .4f %+.4fim\n",
            string(idx[row] - 1; base = 2, pad = sim.n), real(amp[row]), imag(amp[row]))
end

## densify if you actually want a plain Vector (only sensible for small n):
small = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2])])
println("\ndense form of a 2-qubit example: ", round.(Vector(statevector(small)); digits = 4))
