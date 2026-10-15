# =====================================================================
#  5_load_qasm.jl -- loading circuits from OpenQASM 2.0
#
#  load_qasm(path) -> (n, gates); the gates can be used as either `psi` or
#  `circuit` in simulate.  Unsupported QASM raises an error immediately.
# =====================================================================
using PhasePoly
using Printf

## --- write a small QASM file and run it -------------------------------
qasm = """
OPENQASM 2.0;
include "qelib1.inc";
qreg q[3];
h q[0]; h q[1]; h q[2];
cx q[0],q[1];
ccz q[0],q[1],q[2];
p(pi/8) q[2];      // = √T, a level-4 phase
"""
path = joinpath(tempdir(), "phasepoly_example.qasm")
write(path, qasm)

n, gates = load_qasm(path)             # leading H's act as the state prep
sim = simulate(gates; n=n)
@printf("loaded %d-qubit QASM circuit (%d gates)\n", n, length(gates))
@printf("  ⟨Z₀Z₁Z₂⟩ = % .6f\n", expect(sim, "ZZZ"))
@printf("  ⟨X₀⟩     = % .6f\n", expect(sim, ("X", 1)))

## --- use one file as psi and another as the circuit -------------------
prep = """
OPENQASM 2.0;
qreg q[2];
h q[0]; h q[1];
"""
body = """
OPENQASM 2.0;
qreg q[2];
cz q[0],q[1];
t q[0];
"""
pp = joinpath(tempdir(), "phasepoly_prep.qasm"); write(pp, prep)
pb = joinpath(tempdir(), "phasepoly_body.qasm"); write(pb, body)
np, psi  = load_qasm(pp)
nb, circ = load_qasm(pb)
sim2 = simulate(psi, circ; n = max(np, nb))
@printf("\nseparate prep + body QASM:  ⟨X₀X₁⟩ = % .6f\n", expect(sim2, "XX"))

## --- unsuitable QASM fails fast ---------------------------------------
bad = joinpath(tempdir(), "phasepoly_bad.qasm")
write(bad, "qreg q[3];\nccx q[0],q[1],q[2];\n")   # Toffoli is not affine over GF(2)
err = try
    load_qasm(bad)
    nothing
catch e
    e
end
err === nothing && error("load_qasm accepted the unsuitable QASM")
println("\nrejected unsuitable QASM, as expected:")
println("  ", first(sprint(showerror, err), 90))
