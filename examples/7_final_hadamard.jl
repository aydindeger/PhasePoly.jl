# =====================================================================
#  7_final_hadamard.jl -- a trailing Hadamard layer (H · diag · H)
# =====================================================================
# A final H layer is the IQP / "Clifford-magic sandwich" structure:
#   |ψ⟩ = H_final · D · H_init |0…0⟩,   D diagonal (here degree ≤ 2).
# Unlike a *mid-circuit* H it never triggers the 2^h branching, but the two output
# paths differ in cost:
#   • Pauli expectations are FREE -- the final H just conjugates the observable (X<->Z),
#     evaluated on the pre-H state without extra branches (surviving t can change);
#   • an amplitude ⟨w|ψ⟩ costs 2^k, k = m - rank of the constraints the fixed output
#     bits impose on the |+⟩ variables -- here final_h is on every qubit, so k = m = 3
#     and each amplitude sums over the full 2^3 support.
# Pass it with `final_h = [...]` and leave those H gates out of `circuit`.
using PhasePoly
using Printf

psi     = [("H", [1]), ("H", [2]), ("H", [3])]      # initial H layer (|+++>)
circuit = [("CZ", [1, 2]), ("T", [1]), ("CS", [2, 3]), ("S", [2])]   # degree-≤2 diagonal body
sim     = simulate(psi, circuit; final_h = [1, 2, 3])               # H on every qubit at the end

##

# --- Pauli expectations: the final H is free (it conjugates the Pauli) ---
sq = single_qubit_expectations(sim)
println(" qubit      ⟨X⟩         ⟨Y⟩         ⟨Z⟩")
for q in 1:sim.n
    @printf("  q%-3d  % .6f   % .6f   % .6f\n", q, sq.X[q], sq.Y[q], sq.Z[q])
end
@printf("\n⟨Z₁Z₂⟩ = % .6f\n", expect(sim, [("Z", 1), ("Z", 2)]))

##

# --- individual output amplitudes, without building the statevector ---
println("\namplitudes ⟨w|ψ⟩ (qubit 1 = least significant bit):")
for w in 0:(1 << sim.n) - 1
    a = amplitude(sim, w)
    @printf("  |%s⟩  % .4f %+.4fim\n", string(w; base = 2, pad = sim.n), real(a), imag(a))
end

# `amplitude` also takes a 0/1 vector: amplitude(sim, [1, 0, 1]) == amplitude(sim, 5)
@printf("\namplitude(sim, [1,0,1]) = % .4f %+.4fim\n",
        real(amplitude(sim, [1, 0, 1])), imag(amplitude(sim, [1, 0, 1])))
