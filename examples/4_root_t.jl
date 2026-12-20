# =====================================================================
#  4_root_t.jl -- level-4 phases: √T = P(π/8)
#
#  A Pauli query cancels the phases on parities that it leaves unchanged.
#  For larger queries PhasePoly tries to factor the remaining parity sum
#  before falling back to explicit branching over the surviving odd terms.
# =====================================================================
using PhasePoly
using Printf

# √T|+⟩ = (|0⟩ + e^{iπ/8}|1⟩)/√2   ⟹   ⟨X⟩ = cos(π/8), ⟨Y⟩ = sin(π/8), ⟨Z⟩ = 0
srt = simulate([("H", [1])], [("rT", [1])])
@printf("√T|+⟩:   ⟨X⟩ = % .6f  (cos π/8 = % .6f)\n", expect(srt, ("X", 1)), cospi(1/8))
@printf("         ⟨Y⟩ = % .6f  (sin π/8 = % .6f)\n", expect(srt, ("Y", 1)), sinpi(1/8))
@printf("         ⟨Z⟩ = % .6f\n", expect(srt, ("Z", 1)))

## Bell pair + √T:  |ψ⟩ = (|00⟩ + e^{iπ/8}|11⟩)/√2.  The state is entangled, so the
# single-qubit marginals are maximally mixed (⟨P⟩ = 0), while the X-X correlator
# carries the √T phase.
phys = simulate([("H", [1])], [("CX", [1, 2]), ("rT", [1])])
@printf("\nBell pair + √T (m = %d |+> qubit):\n", count_ones(phys.plus))
@printf("  single-qubit ⟨X₁⟩ = % .6f   (maximally mixed marginal)\n", expect(phys, ("X", 1)))
@printf("  correlator   ⟨X₁X₂⟩ = % .6f  (= cos π/8 = % .6f; the √T phase)\n",
        expect(phys, "XX"), cospi(1/8))
@printf("  correlator   ⟨Z₁Z₂⟩ = % .6f  (Bell correlation, unaffected)\n", expect(phys, "ZZ"))

# √T can also be loaded from QASM as `p(pi/8)` (or named `rt`/`roott`/`sqrtt`).
@printf("\n(√T loads from QASM as p(pi/8), rt, roott or sqrtt.)\n")


# Each triple picks up four phases, on a, b, c and a ⊻ b ⊻ c.
# Flipping all three bits flips every parity. Their XOR is zero, so the
# average retains the all-cosine and all-sine products, giving 3/4.
# The 20 disjoint triples contribute independently, even with 80 odd terms.
prep = [(:H, q) for q in 1:60]
gates = [(:rT, [q]) for q in 1:60]
for j in 1:3:60
    append!(gates, [(:CX, [j, j+2]), (:CX, [j+1, j+2]), (:rT, [j+2]),
                    (:CX, [j+1, j+2]), (:CX, [j, j+2])])
end
value = expect(simulate(prep, gates), "X"^60)
@assert isapprox(value, 0.75^20; rtol=1e-12)
@printf("\n20 independent triples, 80 odd terms. ⟨X^⊗60⟩ = %.12g\n", value)
