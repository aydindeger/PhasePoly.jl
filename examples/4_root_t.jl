# =====================================================================
#  4_root_t.jl -- level-4 phases: √T = P(π/8)
#
#  √T (= T^{1/2} = P(π/8)) and its supported controlled-phase decompositions
#  extend the level-3 gate set. When any √T is present, each Pauli expectation branches only over the √T parities that survive
#  the Pauli difference, then reuses the usual Gauss-sum kernel. The result is exact
#  using 2^t Gauss sums plus form construction; t is the surviving √T count.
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
