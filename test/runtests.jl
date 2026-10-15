using PhasePoly
using Test
using Random
using SparseArrays

# =====================================================================
#  Independent dense reference simulator (exact, O(2^n)) for checking.
#  Consumes PhasePoly._normalize output, including the internal (:GP, [k])
#  global-phase gates (k π/16 units) that Y and QASM rz emit, so the two
#  agree exactly including the global phase.
# =====================================================================
const REF_PHASE = Dict(:Z => 4, :S => 2, :Sdg => 6, :T => 1, :Tdg => 7,
                       :CZ => 4, :CS => 2, :CSdg => 6, :CCZ => 4)
# phase angle of a diagonal gate; sqrt(T) = P(±pi/8) is the only sub-pi/4 case
ref_theta(g) = g === :rT ? (π / 8) : g === :rTdg ? (-π / 8) : REF_PHASE[g] * (π / 4)

function dense_statevector(n, program)
    N = 1 << n; ψ = zeros(ComplexF64, N); ψ[1] = 1.0          # |0...0>
    for (g, qs) in program
        out = copy(ψ)
        if g === :H
            q = qs[1]; m = 1 << (q - 1); r = 1 / sqrt(2)
            for i in 0:N - 1
                if i & m == 0
                    a0 = ψ[i + 1]; a1 = ψ[(i | m) + 1]
                    out[i + 1] = r * (a0 + a1); out[(i | m) + 1] = r * (a0 - a1)
                end
            end
        elseif g === :X
            q = qs[1]; for i in 0:N - 1; out[i + 1] = ψ[(i ⊻ (1 << (q - 1))) + 1]; end
        elseif g === :GP
            out = ψ .* cis(2π / 32 * qs[1])
        elseif g === :CX
            ctl, tgt = qs
            for i in 0:N - 1
                src = ((i >> (ctl - 1)) & 1) == 1 ? i ⊻ (1 << (tgt - 1)) : i
                out[i + 1] = ψ[src + 1]
            end
        elseif g === :SWAP
            a, b = qs
            for i in 0:N - 1
                j = ((i >> (a - 1)) & 1) == ((i >> (b - 1)) & 1) ? i : i ⊻ (1 << (a - 1)) ⊻ (1 << (b - 1))
                out[i + 1] = ψ[j + 1]
            end
        else
            θ = ref_theta(g)
            for i in 0:N - 1
                all(((i >> (q - 1)) & 1) == 1 for q in qs) && (out[i + 1] = ψ[i + 1] * cis(θ))
            end
        end
        ψ = out
    end
    ψ
end

function dense_expect(ψ, pauli::AbstractString)
    a = 0; c = 0
    for (q, ch) in enumerate(pauli)
        ch in ('X', 'Y') && (a |= 1 << (q - 1))
        ch in ('Z', 'Y') && (c |= 1 << (q - 1))
    end
    N = length(ψ); acc = ComplexF64(0)
    for w in 0:N - 1
        sgn = isodd(count_ones((w ⊻ a) & c)) ? -1.0 : 1.0
        acc += conj(ψ[w + 1]) * ψ[(w ⊻ a) + 1] * sgn
    end
    real(im^count_ones(a & c) * acc)
end

# full normalized program (with leading H's) that the dense reference should run
full_program(psi, circuit) = vcat(PhasePoly._normalize(psi), PhasePoly._normalize(circuit))

randpauli(rng, n) = String([rand(rng, ('I', 'X', 'Y', 'Z')) for _ in 1:n])

# True-gate dense reference: applies each gate's ACTUAL unitary (not PhasePoly's
# √T decomposition), so it independently validates CT/CTdg/CCS/CCSdg/CCCZ.
function dref(nq, prog)
    N = 1 << nq; ψ = zeros(ComplexF64, N); ψ[1] = 1.0
    θd = Dict(:Z => π, :S => π / 2, :Sdg => -π / 2, :T => π / 4, :Tdg => -π / 4,
              :CZ => π, :CS => π / 2, :CSdg => -π / 2, :CT => π / 4, :CTdg => -π / 4,
              :CCZ => π, :CCS => π / 2, :CCSdg => -π / 2, :CCCZ => π)
    for (g, d) in prog
        qs = d isa Integer ? (d,) : Tuple(d)
        out = copy(ψ)
        if g === :H
            q = qs[1]; m = 1 << (q - 1); r = 1 / sqrt(2)
            for i in 0:N - 1
                if i & m == 0
                    a0 = ψ[i + 1]; a1 = ψ[(i | m) + 1]
                    out[i + 1] = r * (a0 + a1); out[(i | m) + 1] = r * (a0 - a1)
                end
            end
        elseif g === :Y                       # true Y = [0 -i; i 0]
            q = qs[1]; m = 1 << (q - 1)
            for i in 0:N - 1
                if i & m == 0
                    a0 = ψ[i + 1]; a1 = ψ[(i | m) + 1]
                    out[i + 1] = -im * a1; out[(i | m) + 1] = im * a0
                end
            end
        elseif g === :CX
            c, t = qs
            for i in 0:N - 1
                src = ((i >> (c - 1)) & 1) == 1 ? i ⊻ (1 << (t - 1)) : i
                out[i + 1] = ψ[src + 1]
            end
        else
            θ = θd[g]
            for i in 0:N - 1
                all(((i >> (q - 1)) & 1) == 1 for q in qs) && (out[i + 1] = ψ[i + 1] * cis(θ))
            end
        end
        ψ = out
    end
    ψ
end

@testset "PhasePoly.jl" begin

    @testset "statevector vs dense reference" begin
        cases = [
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("CX", [1, 2]), ("CZ", [2, 3]), ("T", [1]), ("CCZ", [1, 2, 3])]),
            ([("H", [1]), ("H", [2]), ("H", [3]), ("H", [4]), ("Z", [2])],
             [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("S", [1]), ("CS", [3, 4]), ("SWAP", [1, 4])]),
            ([("H", [1]), ("H", [3])],                       # mixed |+> / |0> input
             [("X", [2]), ("CX", [1, 2]), ("Tdg", [3]), ("CSdg", [1, 3])]),
        ]
        for (psi, circuit) in cases
            sim = simulate(psi, circuit)
            ψ_fast = statevector(sim)
            ψ_ref  = dense_statevector(sim.n, full_program(psi, circuit))
            @test ψ_fast isa SparseVector{ComplexF64,Int}
            @test nnz(ψ_fast) == 1 << count_ones(sim.plus)          # 2^(#|+> qubits) nonzeros
            @test maximum(abs.(Vector(ψ_fast) .- ψ_ref)) < 1e-12
        end

        # sparse: few |+> qubits in a large register -> tiny vector, huge length
        bigsim = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2]), ("Z", [40])])
        ψb = statevector(bigsim)
        @test bigsim.n == 40
        @test length(ψb) == 1 << 40
        @test nnz(ψb) == 4

        # guards
        @test_throws ErrorException statevector(simulate([("H", [q]) for q in 1:6]); max_nonzeros = 8)

        # the basis-size guard also applies before materialising mid-H branch sums
        large_mid_h = simulate([("H", [1])], [("H", [1])]; n = 63)
        @test_throws ErrorException statevector(large_mid_h)
    end

    @testset "Pauli expectations vs dense reference" begin
        rng = MersenneTwister(2026)
        psi     = [("H", [q]) for q in 1:6]
        circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("T", [5]), ("CX", [6, 1]),
                   ("S", [3]), ("CS", [4, 5]), ("SWAP", [2, 6]), ("Z", [1])]
        sim = simulate(psi, circuit)
        ψ_ref = dense_statevector(sim.n, full_program(psi, circuit))

        # single-qubit
        sq = single_qubit_expectations(sim)
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψ_ref, PhasePoly._pauli_string(sim.n, [("X", q)])); atol = 1e-10)
            @test isapprox(sq.Y[q], dense_expect(ψ_ref, PhasePoly._pauli_string(sim.n, [("Y", q)])); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψ_ref, PhasePoly._pauli_string(sim.n, [("Z", q)])); atol = 1e-10)
        end

        # random multi-qubit Pauli strings (cross expectations)
        for _ in 1:50
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψ_ref, P); atol = 1e-10)
        end

        # sparse form matches string form
        @test isapprox(expect(sim, [("X", 1), ("Z", 3)]),
                       expect(sim, PhasePoly._pauli_string(sim.n, [("X", 1), ("Z", 3)])); atol = 1e-12)

        # single-term form: expect(sim, ("X", 1)) == ⟨X₁⟩
        @test isapprox(expect(sim, ("X", 1)), sq.X[1]; atol = 1e-12)
        @test isapprox(expect(sim, ("Z", 3)), sq.Z[3]; atol = 1e-12)
        @test isapprox(expect(sim, (:Y, 2)), sq.Y[2]; atol = 1e-12)   # symbol op accepted too
    end

    @testset "readiness regressions: preparation, Pauli inputs, and numeric limits" begin
        for prep in ([("H", 1), ("H", 1)],
                     [("H", 1), ("H", 1), ("H", 1)],
                     [("H", 1), ("H", 2), ("H", 1)])
            sim = simulate(prep)
            ref = dense_statevector(sim.n, full_program(prep, []))
            @test Vector(statevector(sim)) ≈ ref
            @test expect(sim, ("Z", 1)) ≈ dense_expect(ref, "Z" * "I"^(sim.n - 1)) atol = 1e-12
        end
        sim = simulate([("H", 1)])
        @test_throws ErrorException expect(sim, [("X", 1), ("Z", 1)])
        @test_throws ErrorException expect(sim, [("I", 1), ("X", 1)])
        @test_throws ErrorException simulate([(:FOO, 1)])
        @test_throws ErrorException simulate([], [("H", 1) for _ in 1:64]; max_h = 64)

        spread = simulate([("H", q) for q in 1:4]; final_h = 1:4)
        @test_throws ErrorException amplitude(spread, 0; max_terms = 8)
        @test amplitude(spread, 0; max_terms = 16) ≈ 1 atol = 1e-12
        @test_throws ErrorException amplitude(spread, 0; max_terms = 0)
        huge = simulate([("H", q) for q in 1:64]; final_h = 1:64)
        @test_throws ErrorException amplitude(huge, 0)
        @test_throws ErrorException amplitude(huge, 0; max_terms = big(1) << 64)

        # These values are representable, although forming 2.0^1100 overflows.
        wide = simulate([("H", q) for q in 1:1100])
        @test expect(wide, "I"^1100) == 1
        @test expect(wide, ("X", 1)) == 1
        widert = simulate([("H", q) for q in 1:1100], [("rT", 1)])
        @test expect(widert, ("X", 1)) ≈ cos(π / 8) atol = 1e-12
        widefinal = simulate([]; n = 1100, final_h = 1:1100)
        @test amplitude(widefinal, 0) ≈ 2.0^-550 rtol = 1e-12
        @test amplitude(wide, 0) ≈ 2.0^-550 rtol = 1e-12
    end

    @testset "input conventions" begin
        # n is inferred from the largest qubit index
        sim = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2])])
        @test sim.n == 2
        @test simulate([("H", [1]), ("Z", [1])]).n == 1
        @test simulate([("H", [1])]; n = 3).n == 3

        # |1> via X in the body == leaving qubit un-H'd
        s1 = simulate([], [("X", [1])])
        ψ = statevector(s1)
        @test abs(ψ[2]) ≈ 1 atol = 1e-12       # |1> is index 1 (0-based)
        @test isapprox(expect(s1, "Z"), -1; atol = 1e-12)

        # bare integer qubit accepted
        @test simulate([("H", 1)], [("Z", 1)]).n == 1
    end

    @testset "input states beyond |0>/|+>" begin
        z(s) = expect(s, ("Z", 1)); x(s) = expect(s, ("X", 1)); y(s) = expect(s, ("Y", 1))
        @test isapprox(z(simulate([]; n = 1)), 1; atol = 1e-12)                        # |0>
        @test isapprox(z(simulate([("X", [1])])), -1; atol = 1e-12)                    # |1>
        @test isapprox(x(simulate([("H", [1])])), 1; atol = 1e-12)                     # |+>
        @test isapprox(x(simulate([("H", [1]), ("Z", [1])])), -1; atol = 1e-12)        # |->
        @test isapprox(y(simulate([("H", [1]), ("S", [1])])), 1; atol = 1e-12)         # |+i>
        @test isapprox(y(simulate([("H", [1]), ("Sdg", [1])])), -1; atol = 1e-12)      # |-i>

        # entangled input prepared in psi (graph state via CZ after the H layer)
        psi = [("H", [1]), ("H", [2]), ("CZ", [1, 2])]
        sim = simulate(psi)
        ψ_ref = dense_statevector(2, full_program(psi, []))
        @test maximum(abs.(Vector(statevector(sim)) .- ψ_ref)) < 1e-12
    end

    @testset "load_qasm" begin
        mktempdir() do dir
            path = joinpath(dir, "c.qasm")
            write(path, """
                OPENQASM 2.0;
                include "qelib1.inc";
                qreg q[3];
                h q[0];
                h q[1];
                h q[2];
                cx q[0],q[1];
                ccz q[0],q[1],q[2];
                t q[2];
                rz(pi/2) q[0];
                """)
            n, gates = load_qasm(path)
            @test n == 3
            sim = simulate(gates)
            ψ_fast = statevector(sim)
            ψ_ref  = dense_statevector(n, PhasePoly._normalize(gates))
            @test maximum(abs.(Vector(ψ_fast) .- ψ_ref)) < 1e-12
        end
    end

    @testset "fails fast on unsuitable input" begin
        # H not at the front of psi
        @test_throws ErrorException simulate([("Z", [1]), ("H", [1])])
        # Toffoli (nonlinear permutation, not affine)
        @test_throws ErrorException simulate([("H", [1])], [("CCX", [1, 2, 3])])
        # unknown gate
        @test_throws ErrorException simulate([("H", [1])], [("FOO", [1])])
        # wrong arity
        @test_throws ErrorException simulate([("H", [1])], [("CZ", [1])])
        # out-of-range qubit
        @test_throws ErrorException simulate([("H", [1])], [("Z", [5])]; n = 2)

        # QASM: sub-π/8 phase and Toffoli rejected immediately
        mktempdir() do dir
            p1 = joinpath(dir, "subpi8.qasm")
            write(p1, "qreg q[1];\nrz(pi/16) q[0];\n")          # finer than √T -> rejected
            @test_throws ErrorException load_qasm(p1)

            p2 = joinpath(dir, "tof.qasm")
            write(p2, "qreg q[3];\nccx q[0],q[1],q[2];\n")
            @test_throws ErrorException load_qasm(p2)
        end
    end

    @testset "QASM input validation" begin
        mktempdir() do dir
            path = joinpath(dir, "input.qasm")
            for instruction in ("measure q[0] -> c[0]", "reset q[0]", "x q[3]",
                                "rz(pi/2) q[0],q[1]", "cx q[0]", "cx q[0],q[0]",
                                "h(pi) q[0]", "rz q[0]", "x other[0]", "x q[0] junk",
                                "x q[0],", "id q[3]", "p(0) q[3]", "barrier q[3]",
                                "barrier other", "if(c==1) x q[0]")
                write(path, "OPENQASM 2.0; qreg q[3]; creg c[3]; $instruction;")
                @test_throws ErrorException load_qasm(path)
            end
            for program in ("OPENQASM 3.0; qreg q[1];", "qreg q[0];",
                            "qreg q[1] junk;", "include \"custom.inc\"; qreg q[1];",
                            "x q[0]; qreg q[1];")
                write(path, program)
                @test_throws ErrorException load_qasm(path)
            end
            write(path, """
                OPENQASM 2.0;
                include "qelib1.inc";
                qreg q[3]; creg c[3];
                h q[0]; barrier q; barrier q[0], q[2];
                rz ( pi / 2 ) q[0]; cp( pi / 4 ) q[0], q[1];
                """)
            n, gates = load_qasm(path)
            sim = simulate(gates; n = n)
            @test sim.n == 3
            @test amplitude(sim, 0) ≈ cis(-π / 4) / sqrt(2) atol = 1e-12
            @test amplitude(sim, 1) ≈ cis(π / 4) / sqrt(2) atol = 1e-12
        end
    end

    @testset "root-T (level-4 sqrt(T)) via sqrt(T)-count branching" begin
        # sqrt(T)|+> = (|0> + e^{iπ/8}|1>)/√2:  <X> = cos(π/8), <Y> = sin(π/8), <Z> = 0
        s = simulate([("H", [1])], [("rT", [1])])
        @test isapprox(expect(s, ("X", 1)), cos(π / 8); atol = 1e-12)
        @test isapprox(expect(s, ("Y", 1)), sin(π / 8); atol = 1e-12)
        @test isapprox(expect(s, ("Z", 1)), 0;          atol = 1e-12)

        # rTdg is the inverse phase
        s2 = simulate([("H", [1])], [("rTdg", [1])])
        @test isapprox(expect(s2, ("Y", 1)), -sin(π / 8); atol = 1e-12)

        # A sqrt(T) can aggregate with an even phase on the same parity, e.g. coeff 9 = Z + sqrt(T).
        # The level-4 splitter must keep the even remainder and branch over exactly one +sqrt(T).
        s_merged = simulate([("H", [1])], [("rT", [1]), ("Z", [1])])
        @test isapprox(expect(s_merged, ("X", 1)), cos(9π / 8); atol = 1e-12)
        @test isapprox(expect(s_merged, ("Y", 1)), sin(9π / 8); atol = 1e-12)

        # CX network + 1 leading H + sqrt(T) decorations, vs the dense reference
        psi     = [("H", [1])]
        circuit = [("CX", [1, 2]), ("rT", [2]), ("CX", [1, 3]), ("rTdg", [3]),
                   ("T", [1]), ("CX", [2, 4]), ("rT", [4]), ("Z", [2]), ("CCZ", [1, 2, 3])]
        sim = simulate(psi, circuit)
        ψref = dense_statevector(sim.n, full_program(psi, circuit))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        sq = single_qubit_expectations(sim)
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψref, PhasePoly._pauli_string(sim.n, [("X", q)])); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψref, PhasePoly._pauli_string(sim.n, [("Z", q)])); atol = 1e-10)
        end
        rng = MersenneTwister(7)
        for _ in 1:30
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end

        # several |+> qubits (m = 3) with sqrt(T) present: still exact via sqrt(T)-count branching
        psi3 = [("H", [1]), ("H", [2]), ("H", [3])]
        circ3 = [("CCZ", [1, 2, 3]), ("rT", [1]), ("CS", [2, 3]), ("rTdg", [2])]
        sim3 = simulate(psi3, circ3)
        ψr3 = dense_statevector(sim3.n, full_program(psi3, circ3))
        for _ in 1:20
            P = randpauli(rng, sim3.n)
            @test isapprox(expect(sim3, P), dense_expect(ψr3, P); atol = 1e-10)
        end

        # QASM p(pi/8) now loads and matches the dense reference
        mktempdir() do dir
            p = joinpath(dir, "rt.qasm")
            write(p, """
                OPENQASM 2.0;
                include "qelib1.inc";
                qreg q[3];
                h q[0];
                cx q[0],q[1];
                p(pi/8) q[1];
                cx q[0],q[2];
                p(-pi/8) q[2];
                """)
            n, gates = load_qasm(p)
            sim4 = simulate(gates)
            ψr4 = dense_statevector(n, PhasePoly._normalize(gates))
            @test maximum(abs.(Vector(statevector(sim4)) .- ψr4)) < 1e-12
        end

        # QASM named aliases for root-T/root-T-dagger also load.
        mktempdir() do dir
            p = joinpath(dir, "rt_aliases.qasm")
            write(p, """
                OPENQASM 2.0;
                include "qelib1.inc";
                qreg q[3];
                h q[0];
                h q[1];
                h q[2];
                rt q[0];
                RootT q[1];
                SqrtT q[2];
                rtdg q[0];
                RootTdg q[1];
                SqrtTdg q[2];
                T^(1/2) q[0];
                T^(-1/2) q[1];
                Tdg^(1/2) q[2];
                """)
            n, gates = load_qasm(p)
            @test n == 3
            @test gates == [(:H, [1]), (:H, [2]), (:H, [3]),
                            (:rT, [1]), (:rT, [2]), (:rT, [3]),
                            (:rTdg, [1]), (:rTdg, [2]), (:rTdg, [3]),
                            (:rT, [1]), (:rTdg, [2]), (:rTdg, [3])]
            sim5 = simulate(gates)
            ψr5 = dense_statevector(n, PhasePoly._normalize(gates))
            @test maximum(abs.(Vector(statevector(sim5)) .- ψr5)) < 1e-12
        end
    end

    @testset "√T-rung gates: CT/CTdg/CCS/CCSdg/CCCZ (level-4 via √T branching)" begin
        # pure gate on |+…+> vs analytic phase on the all-ones basis state — proves
        # each decomposition equals the true gate (only |1…1> picks up the phase).
        function purecase(circ, d, ph)
            sim = simulate([("H", [q]) for q in 1:d], [circ])
            ref = fill(ComplexF64(1 / sqrt(2.0^d)), 1 << d)
            ref[end] *= cis(ph)
            maximum(abs.(Vector(statevector(sim)) .- ref))
        end
        @test purecase(("CT",    [1, 2]),       2,  π / 4) < 1e-12
        @test purecase(("CTdg",  [1, 2]),       2, -π / 4) < 1e-12
        @test purecase(("CCS",   [1, 2, 3]),    3,  π / 2) < 1e-12
        @test purecase(("CCSdg", [1, 2, 3]),    3, -π / 2) < 1e-12
        @test purecase(("CCCZ",  [1, 2, 3, 4]), 4,  π)     < 1e-12

        # embedded in a Clifford+T circuit: statevector + random Pauli expectations,
        # checked against an independent TRUE-gate dense reference (dref).
        psi   = [("H", [1]), ("H", [2]), ("H", [3]), ("H", [4])]
        circ  = [("CTdg", [1, 2]), ("CCS", [1, 2, 3]), ("T", [4]), ("CZ", [2, 4]),
                 ("CCCZ", [1, 2, 3, 4]), ("CCSdg", [2, 3, 4]), ("CT", [1, 4])]
        sim   = simulate(psi, circ)
        progd = [(:H, 1), (:H, 2), (:H, 3), (:H, 4), (:CTdg, (1, 2)), (:CCS, (1, 2, 3)), (:T, 4),
                 (:CZ, (2, 4)), (:CCCZ, (1, 2, 3, 4)), (:CCSdg, (2, 3, 4)), (:CT, (1, 4))]
        ψref  = dref(4, progd)
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        rng = MersenneTwister(13)
        for _ in 1:15
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end

        # case-insensitive string and bare-symbol forms agree
        @test isapprox(expect(simulate([("H", [1]), ("H", [2]), ("H", [3])], [(:CCS, [1, 2, 3])]), "XYZ"),
                       expect(simulate([("h", [1]), ("h", [2]), ("h", [3])], [("ccs", [1, 2, 3])]), "XYZ"); atol = 1e-12)
        # wrong arity rejected
        @test_throws ErrorException simulate([("H", [1])], [("CCS", [1, 2])])
        @test_throws ErrorException simulate([("H", [1])], [("CCCZ", [1, 2, 3])])

        # QASM: ccs / ccsdg / cccz names, and cp(±π/4) -> CT/CTdg
        mktempdir() do dir
            p = joinpath(dir, "rung.qasm")
            write(p, """
                OPENQASM 2.0;
                include "qelib1.inc";
                qreg q[4];
                h q[0]; h q[1]; h q[2]; h q[3];
                ctdg q[0],q[1];
                ccs q[0],q[1],q[2];
                cccz q[0],q[1],q[2],q[3];
                ccsdg q[1],q[2],q[3];
                cp(pi/4) q[0],q[3];
                """)
            n, gates = load_qasm(p)
            @test n == 4
            simq = simulate(gates)
            ψq = dref(4, [(:H, 1), (:H, 2), (:H, 3), (:H, 4), (:CTdg, (1, 2)), (:CCS, (1, 2, 3)),
                          (:CCCZ, (1, 2, 3, 4)), (:CCSdg, (2, 3, 4)), (:CT, (1, 4))])
            @test maximum(abs.(Vector(statevector(simq)) .- ψq)) < 1e-12
        end
    end

    @testset "CCCZ / CCS hard limits" begin
        # within the default caps: runs fine
        @test simulate([("H", [q]) for q in 1:4], [("CCCZ", [1, 2, 3, 4])]).n == 4
        # too many CCCZ (default max_cccz = 4) -> error before any computation, overridable
        toomanyz = [("CCCZ", [1, 2, 3, 4]) for _ in 1:5]
        @test_throws ErrorException simulate([("H", [q]) for q in 1:4], toomanyz)
        @test simulate([("H", [q]) for q in 1:4], toomanyz; max_cccz = 5).n == 4
        # too many CCS (default max_ccs = 8) -> error, overridable; CCSdg counts too
        toomanys = [("CCS", [1, 2, 3]) for _ in 1:9]
        @test_throws ErrorException simulate([("H", [q]) for q in 1:3], toomanys)
        @test simulate([("H", [q]) for q in 1:3], toomanys; max_ccs = 9).n == 3
        @test_throws ErrorException simulate([("H", [q]) for q in 1:3],
                                            [("CCSdg", [1, 2, 3]) for _ in 1:9])
        # the cap counts gates in `psi` too (CCCZ after the leading H layer)
        psi_heavy = vcat([("H", [q]) for q in 1:4], [("CCCZ", [1, 2, 3, 4]) for _ in 1:5])
        @test_throws ErrorException simulate(psi_heavy)
    end

    @testset "mid-circuit Hadamard (branching)" begin
        # front H = prep (free); two mid-circuit H in the body -> 2^2 branches
        psi     = [("H", [1])]
        circuit = [("CX", [1, 2]), ("T", [2]), ("H", [2]), ("CZ", [1, 2]), ("H", [1]), ("S", [2])]
        sim = simulate(psi, circuit)
        @test hasproperty(sim, :branches)
        @test length(sim.branches) == 4

        # statevector + expectations vs the dense reference (which applies H directly)
        ψref = dense_statevector(sim.n, full_program(psi, circuit))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        for P in ("XX", "YZ", "ZI", "IY", "XY", "ZZ")
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end
        sq = single_qubit_expectations(sim)
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψref, PhasePoly._pauli_string(sim.n, [("X", q)])); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψref, PhasePoly._pauli_string(sim.n, [("Z", q)])); atol = 1e-10)
        end

        # a mid-circuit H whose qubit carries √T magic, vs dense
        sim2 = simulate([("H", [1])], [("rT", [1]), ("H", [1]), ("T", [1])])
        ψr2 = dense_statevector(sim2.n, full_program([("H", [1])], [("rT", [1]), ("H", [1]), ("T", [1])]))
        @test maximum(abs.(Vector(statevector(sim2)) .- ψr2)) < 1e-12
        @test isapprox(expect(sim2, "Z"), dense_expect(ψr2, "Z"); atol = 1e-10)

        # initial (front) H stays free: no branching when H is only in the prep
        @test !hasproperty(simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2])]), :branches)

        # cap on the number of mid-circuit H gates
        @test_throws ErrorException simulate([("H", [1])], [("H", [1]) for _ in 1:13])
        @test_throws ErrorException simulate([("H", [1])], [("H", [1]) for _ in 1:3]; max_h = 2)
    end

    @testset "global phase conventions (Y = i·X·Z, QASM rz)" begin
        # Y|0> = i|1>, Y|1> = -i|0>: exact amplitudes, not just up-to-phase
        sy = simulate([], [("Y", [1])]; n = 1)
        @test isapprox(statevector(sy)[2], im; atol = 1e-12)
        @test isapprox(amplitude(sy, 1), im; atol = 1e-12)
        sy2 = simulate([("X", [1])], [("Y", [1])])
        @test isapprox(statevector(sy2)[1], -im; atol = 1e-12)

        # Y|+> = -i|->: expectations see <X> = -1, amplitudes carry the -i
        syp = simulate([("H", [1])], [("Y", [1])])
        @test isapprox(expect(syp, ("X", 1)), -1; atol = 1e-12)
        @test isapprox(statevector(syp)[1], -im / sqrt(2); atol = 1e-12)
        @test isapprox(statevector(syp)[2],  im / sqrt(2); atol = 1e-12)

        # Y embedded in a circuit, vs the TRUE-gate dense reference (dref applies Y itself)
        psi  = [("H", [1]), ("H", [2])]
        circ = [("CX", [1, 2]), ("Y", [2]), ("T", [1]), ("CZ", [1, 2]), ("Y", [1])]
        sim  = simulate(psi, circ)
        ψref = dref(2, [(:H, 1), (:H, 2), (:CX, (1, 2)), (:Y, 2), (:T, 1), (:CZ, (1, 2)), (:Y, 1)])
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        for w in 0:3
            @test isapprox(amplitude(sim, w), ψref[w + 1]; atol = 1e-12)
        end

        # QASM rz(θ) = e^{-iθ/2}·p(θ): rz carries the half-angle global phase, p/u1 do not
        mktempdir() do dir
            prz = joinpath(dir, "rz.qasm"); pp = joinpath(dir, "p.qasm")
            write(prz, "qreg q[1];\nh q[0];\nrz(pi/2) q[0];\n")
            write(pp,  "qreg q[1];\nh q[0];\np(pi/2) q[0];\n")
            ψrz = statevector(simulate(load_qasm(prz)[2]))
            ψp  = statevector(simulate(load_qasm(pp)[2]))
            @test isapprox(ψrz[1], cis(-π / 4) / sqrt(2); atol = 1e-12)
            @test isapprox(ψrz[2], cis(+π / 4) / sqrt(2); atol = 1e-12)
            @test isapprox(ψp[1], 1 / sqrt(2); atol = 1e-12)
            @test isapprox(ψp[2], im / sqrt(2); atol = 1e-12)
            # expectations are global-phase blind: rz and p agree there
            @test isapprox(expect(simulate(load_qasm(prz)[2]), "Y"),
                           expect(simulate(load_qasm(pp)[2]), "Y"); atol = 1e-12)

            # rz is 4π-periodic: rz(2π) = -I (a pure global phase, exactly tracked)
            p2 = joinpath(dir, "rz2pi.qasm")
            write(p2, "qreg q[1];\nrz(2*pi) q[0];\n")
            @test isapprox(statevector(simulate(load_qasm(p2)[2]; n = 1))[1], -1; atol = 1e-12)
        end
    end

    @testset "duplicate qubit indices rejected at input" begin
        for bad in [("CX", [1, 1]), ("CZ", [2, 2]), ("SWAP", [3, 3]), ("CS", [1, 1]),
                    ("CCZ", [1, 2, 2]), ("CT", [4, 4]), ("CCS", [1, 2, 1]),
                    ("CCCZ", [1, 2, 3, 2])]
            @test_throws ErrorException simulate([("H", [1])], [bad]; n = 4)
        end
        # ... in psi too
        @test_throws ErrorException simulate([("H", [1]), ("CZ", [1, 1])])
        # distinct qubits still fine, of course
        @test simulate([("H", [1])], [("CZ", [1, 2])]).n == 2
    end

    @testset "final Hadamard layer (final_h)" begin
        # Reference = dense statevector of psi ++ circuit ++ a trailing H on each final_h qubit.
        fh_program(psi, circuit, fh) = vcat(PhasePoly._normalize(psi), PhasePoly._normalize(circuit),
                                            [(:H, [q]) for q in fh])
        rng = MersenneTwister(99)
        cases = [
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("CZ", [1, 2]), ("T", [1]), ("CS", [2, 3]), ("S", [2])], [1, 2, 3]),   # H–D–H, deg ≤ 2
            ([("H", [1]), ("H", [2]), ("H", [3]), ("H", [4])],
             [("CZ", [1, 2]), ("CZ", [3, 4]), ("T", [1]), ("Tdg", [3]), ("CS", [2, 4])], [1, 3]),
            ([("H", [1]), ("H", [2])], [("CX", [1, 2]), ("T", [2]), ("Z", [1])], [2]),
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("CCZ", [1, 2, 3]), ("T", [1]), ("CZ", [2, 3])], [3]),                  # deg-3 body
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("rT", [1]), ("CZ", [2, 3]), ("T", [2])], [1, 2]),                      # √T present
        ]
        for (psi, circuit, fh) in cases
            sim = simulate(psi, circuit; final_h = fh)
            @test sim.final_h == reduce(|, (UInt(1) << (q - 1) for q in fh); init = UInt(0))
            ref = dense_statevector(sim.n, fh_program(psi, circuit, fh))

            # statevector applies the final-H layer
            @test maximum(abs.(Vector(statevector(sim)) .- ref)) < 1e-12

            # every amplitude matches, without building the statevector
            for w in 0:(1 << sim.n) - 1
                @test isapprox(amplitude(sim, w), ref[w + 1]; atol = 1e-12)
            end

            # Pauli expectations: final H conjugates the observable for free
            for _ in 1:30
                P = randpauli(rng, sim.n)
                @test isapprox(expect(sim, P), dense_expect(ref, P); atol = 1e-10)
            end
            sq = single_qubit_expectations(sim)
            for q in 1:sim.n
                @test isapprox(sq.X[q], dense_expect(ref, PhasePoly._pauli_string(sim.n, [("X", q)])); atol = 1e-10)
                @test isapprox(sq.Y[q], dense_expect(ref, PhasePoly._pauli_string(sim.n, [("Y", q)])); atol = 1e-10)
                @test isapprox(sq.Z[q], dense_expect(ref, PhasePoly._pauli_string(sim.n, [("Z", q)])); atol = 1e-10)
            end
        end

        # amplitude accepts integer and 0/1-vector output specs interchangeably
        sim = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2]), ("T", [1])]; final_h = [1, 2])
        @test isapprox(amplitude(sim, [1, 0]), amplitude(sim, 1); atol = 1e-12)
        @test isapprox(amplitude(sim, "10"), amplitude(sim, 1); atol = 1e-12)

        # invalid amplitude bitstrings are rejected instead of being truncated or wrapped
        @test_throws ErrorException amplitude(sim, -1)
        @test_throws ErrorException amplitude(sim, 4)
        @test_throws ErrorException amplitude(sim, [1])
        @test_throws ErrorException amplitude(sim, [1, 0, 1])
        @test_throws ErrorException amplitude(sim, [1, 2])
        @test_throws ErrorException amplitude(sim, "")
        @test_throws ErrorException amplitude(sim, "101")
        @test_throws ErrorException amplitude(sim, "1x")

        # max_nonzeros accounts for the final-H expansion, not only the pre-final-H state
        spread = simulate([("H", [1])], []; n = 20, final_h = collect(1:20))
        @test_throws ErrorException statevector(spread; max_nonzeros = 2)

        # no final_h is the identity: backward-compatible with the plain affine path
        s0 = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2]), ("T", [1])])
        @test s0.final_h == 0
        @test isapprox(amplitude(s0, 0), statevector(s0)[1]; atol = 1e-12)

        # out-of-range final_h qubit is rejected
        @test_throws ErrorException simulate([("H", [1])], [("Z", [1])]; final_h = [2])

        # final_h together with a mid-circuit H still matches the dense reference
        psi = [("H", [1])]; circ = [("CX", [1, 2]), ("T", [2]), ("H", [2]), ("S", [1])]
        simb = simulate(psi, circ; final_h = [1])
        refb = dense_statevector(simb.n, fh_program(psi, circ, [1]))
        @test maximum(abs.(Vector(statevector(simb)) .- refb)) < 1e-12
        for P in ("XX", "YZ", "ZI", "IY", "ZZ")
            @test isapprox(expect(simb, P), dense_expect(refb, P); atol = 1e-10)
        end
    end
end
