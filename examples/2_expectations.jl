# =====================================================================
#  2_expectations.jl -- single-qubit and cross Pauli expectation values
# =====================================================================
using PhasePoly
using Printf

psi     = [("H", [1]), ("H", [2]), ("H", [3]), ("H", [4]), ("Z", [2])]
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("T", [1]), ("CS", [3, 4])]
sim = simulate(psi, circuit)

## --- single-qubit expectations: a NamedTuple of length-n vectors (X, Y, Z) ---
sq = single_qubit_expectations(sim)
println(" qubit      ⟨X⟩         ⟨Y⟩         ⟨Z⟩")
for q in 1:sim.n
    @printf("  q%-3d  % .6f   % .6f   % .6f\n", q, sq.X[q], sq.Y[q], sq.Z[q])
end

## --- a single Pauli term: expect(sim, (op, qubit)) ---
@printf("\n⟨X₁⟩  (single term)        = % .6f\n", expect(sim, ("X", 1)))

## --- cross / multi-qubit expectations ---
# list form: (op, qubit) pairs, unlisted qubits = I (handy when most are idle)
@printf("⟨Z₂Z₄⟩ (list form)         = % .6f\n", expect(sim, [("Z", 2), ("Z", 4)]))
@printf("⟨X₁X₂X₃X₄⟩ (list form)     = % .6f\n",
        expect(sim, [("X", 1), ("X", 2), ("X", 3), ("X", 4)]))

# full string form: one char per qubit over I,X,Y,Z (qubit 1 = leftmost); must be length n
@printf("⟨X₁ Y₂ Z₃⟩ (string form)   = % .6f\n", expect(sim, "XYZI"))
