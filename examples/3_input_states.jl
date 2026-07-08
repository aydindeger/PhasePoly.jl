# =====================================================================
#  3_input_states.jl -- preparing inputs other than |0> and |+>
#
#  The input is |0...0> followed by the prep gates in `psi` (all H's first).
#  With that you can prepare any stabilizer/phase state, and -- because `psi`
#  may contain CZ/CCZ/... -- entangled inputs too.
# =====================================================================
using PhasePoly
using Printf

# Each single-qubit input and the prep gates that make it:
cases = [
    ("|0⟩",   [],                                    ("Z", 1),  1.0),   # ⟨Z⟩ = +1
    ("|1⟩",   [("X", [1])],                          ("Z", 1), -1.0),   # ⟨Z⟩ = -1
    ("|+⟩",   [("H", [1])],                          ("X", 1),  1.0),   # ⟨X⟩ = +1
    ("|−⟩",   [("H", [1]), ("Z", [1])],              ("X", 1), -1.0),   # ⟨X⟩ = -1
    ("|+i⟩",  [("H", [1]), ("S", [1])],              ("Y", 1),  1.0),   # ⟨Y⟩ = +1
    ("|−i⟩",  [("H", [1]), ("Sdg", [1])],            ("Y", 1), -1.0),   # ⟨Y⟩ = -1
    ("T|+⟩",  [("H", [1]), ("T", [1])],              ("X", 1),  cospi(1/4)),
    ("√T|+⟩", [("H", [1]), ("rT", [1])],             ("X", 1),  cospi(1/8)),
]

println("single-qubit inputs (prep in psi, empty circuit):")
println(" state    observable   value     expected")
for (name, psi, obs, want) in cases
    sim = simulate(psi; n = 1)
    @printf("  %-6s   ⟨%s%d⟩       % .5f   % .5f\n",
            name, string(obs[1]), obs[2], expect(sim, obs), want)
end

##

# psi is a full monomial circuit, so you can put ANY gate in it -- including CZ
# and CCZ -- to prepare entangled inputs (here a 3-qubit hypergraph state).
psi = [("H", [1]), ("H", [2]), ("H", [3]), ("CZ", [1, 2]), ("CCZ", [1, 2, 3])]
sim = simulate(psi)
ψ = statevector(sim)
@printf("\nentangled input |+++⟩ + CZ + CCZ:  %d nonzero amplitudes, ⟨X₁⟩ = % .4f\n",
        nnz(ψ), expect(sim, ("X", 1)))

## different qubits in different states, then entangle:
psi2 = [("H", [1]), ("H", [2]), ("Z", [1]), ("S", [2]), ("X", [3]), ("CZ", [1, 2])]
sim2 = simulate(psi2)
@printf("mixed input (q1=|−⟩, q2=|+i⟩, q3=|1⟩, CZ on 1-2):  ⟨Z₃⟩ = % .4f\n",
        expect(sim2, ("Z", 3)))
