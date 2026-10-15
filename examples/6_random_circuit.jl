# =====================================================================
#  6_random_circuit.jl -- generate random monomial circuits on |+...+>,
#                         and see how the √T-branching cost scales
#
#  `random_circuit(n, ngates)` returns (psi, circuit) ready for `simulate`.
#  The cost of an expectation is set by `t` = the number of √T terms that
#  survive the measured Pauli (cost 2^t), NOT by the raw gate count.
# =====================================================================
using PhasePoly
using Random
using Printf

"""
    random_circuit(n, ngates; rng, gateset) -> (psi, circuit)

Start from |+...+> (an H on every qubit), then apply `ngates` random gates drawn
from `gateset`, each on a random set of distinct qubits.  No mid-circuit H, so
the result is always a valid PhasePoly program.  Feed it to `simulate(psi, circuit)`.
Tune the mix via `gateset` (drop `(:CCCZ, 4)` to keep it cheap, or repeat entries
to weight them, e.g. mostly Clifford with occasional magic).
"""
function random_circuit(n, ngates; rng = Random.default_rng(),
    gateset = [(:X, 1), (:Z, 1), (:S, 1), (:T, 1), (:rT, 1),
               (:CX, 2), (:SWAP, 2), (:CZ, 2), (:CS, 2), (:CT, 2),
               (:CCZ, 3)]   # add (:CCS, 3) / (:CCCZ, 4) for more level-4 weight
)
    psi = [("H", [q]) for q in 1:n]
    circuit = Tuple{Symbol,Vector{Int}}[]
    for _ in 1:ngates
        g, a = rand(rng, gateset)
        a <= n || continue
        push!(circuit, (g, randperm(rng, n)[1:a]))
    end
    psi, circuit
end

## ---- 1) a random circuit, all three kinds of output --------------------

rng = MersenneTwister(2026)
n=20
psi, circuit = random_circuit(n, 40; rng = rng)
nccs = count(g -> g[1] === :CCS, circuit)

##

sim = simulate(psi, circuit)
sq = single_qubit_expectations(sim)
@printf("random circuit: n = %d, %d gates (%d CCS)\n", sim.n, length(circuit), nccs)

println("  <X> per qubit: ", round.(sq.X; digits = 3))
@printf("  <X1 Z3 Y5>   = %.4f\n\n", expect(sim, [("X", 1), ("Z", 3), ("Y", 5)]))

##