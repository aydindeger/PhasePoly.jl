using PhasePoly
using Test
using Random
using SparseArrays

# =====================================================================
#  Completely independent dense unitary reference simulator (O(2^n)).
#  Applies every gate directly from its textbook matrix definition, with
#  zero dependency on PhasePoly internals or decompositions.
# =====================================================================

const REF_DIAG_ANGLE = Dict{String,Float64}(
    "Z" => π,
    "S" => π / 2,
    "SDG" => -π / 2,
    "T" => π / 4,
    "TDG" => -π / 4,
    "RT" => π / 8,
    "ROOTT" => π / 8,
    "SQRTT" => π / 8,
    "T^(1/2)" => π / 8,
    "RTDG" => -π / 8,
    "ROOTTDG" => -π / 8,
    "SQRTTDG" => -π / 8,
    "T^(-1/2)" => -π / 8,
    "TDG^(1/2)" => -π / 8,
    "CZ" => π,
    "CS" => π / 2,
    "CSDG" => -π / 2,
    "CT" => π / 4,
    "CTDG" => -π / 4,
    "CCZ" => π,
    "CCS" => π / 2,
    "CCSDG" => -π / 2,
    "CCCZ" => π,
    "C3Z" => π,
)

function dense_statevector(n::Integer, program)
    N = 1 << n
    ψ = zeros(ComplexF64, N)
    ψ[1] = 1.0
    for (g_raw, qs_raw) in program
        g = uppercase(strip(string(g_raw)))
        qs = qs_raw isa Integer ? [Int(qs_raw)] : Int[Int(q) for q in qs_raw]
        out = copy(ψ)
        if g in ("I", "ID")
            continue
        elseif g == "H"
            q = qs[1]
            m = 1 << (q - 1)
            r = inv(sqrt(2.0))
            for i in 0:(N - 1)
                if (i & m) == 0
                    a0 = ψ[i + 1]
                    a1 = ψ[(i | m) + 1]
                    out[i + 1] = r * (a0 + a1)
                    out[(i | m) + 1] = r * (a0 - a1)
                end
            end
        elseif g == "X"
            m = 1 << (qs[1] - 1)
            for i in 0:(N - 1)
                out[i + 1] = ψ[(i ⊻ m) + 1]
            end
        elseif g == "Y"
            # True Pauli Y = [0 -i; i 0]
            m = 1 << (qs[1] - 1)
            for i in 0:(N - 1)
                if (i & m) == 0
                    a0 = ψ[i + 1]
                    a1 = ψ[(i | m) + 1]
                    out[i + 1] = -im * a1
                    out[(i | m) + 1] = im * a0
                end
            end
        elseif g == "GP"
            out = ψ .* cis(2π / 32 * qs[1])
        elseif g in ("CX", "CNOT")
            ctl, tgt = qs
            cm = 1 << (ctl - 1)
            tm = 1 << (tgt - 1)
            for i in 0:(N - 1)
                src = (i & cm) != 0 ? (i ⊻ tm) : i
                out[i + 1] = ψ[src + 1]
            end
        elseif g == "SWAP"
            a, b = qs
            am = 1 << (a - 1)
            bm = 1 << (b - 1)
            for i in 0:(N - 1)
                ba = (i & am) != 0
                bb = (i & bm) != 0
                j = ba == bb ? i : (i ⊻ am ⊻ bm)
                out[i + 1] = ψ[j + 1]
            end
        else
            θ = REF_DIAG_ANGLE[g]
            ph = cis(θ)
            for i in 0:(N - 1)
                if all(((i >> (q - 1)) & 1) == 1 for q in qs)
                    out[i + 1] = ψ[i + 1] * ph
                end
            end
        end
        ψ = out
    end
    return ψ
end

function dense_expect(ψ::Vector{ComplexF64}, pauli::AbstractString)
    a = 0
    c = 0
    for (q, ch_raw) in enumerate(pauli)
        ch = uppercase(ch_raw)
        ch in ('X', 'Y') && (a |= 1 << (q - 1))
        ch in ('Z', 'Y') && (c |= 1 << (q - 1))
    end
    N = length(ψ)
    acc = ComplexF64(0)
    for w in 0:(N - 1)
        sgn = isodd(count_ones((w ⊻ a) & c)) ? -1.0 : 1.0
        acc += conj(ψ[w + 1]) * ψ[(w ⊻ a) + 1] * sgn
    end
    return real(im^count_ones(a & c) * acc)
end

single_pauli_str(n::Int, op::Char, q::Int) = String([i == q ? op : 'I' for i in 1:n])
randpauli(rng, n::Int) = String([rand(rng, ('I', 'X', 'Y', 'Z')) for _ in 1:n])

function combined_program(psi, circuit, final_h = Int[])
    out = Any[]
    append!(out, psi)
    append!(out, circuit)
    for q in final_h
        push!(out, (:H, [q]))
    end
    return out
end

@testset "PhasePoly.jl" begin

    @testset "types and Base.show" begin
        s1 = simulate([("H", 1), ("H", 2)], [("CZ", [1, 2]), ("rT", 1)]; final_h = [2])
        @test s1 isa AffinePhaseState
        @test s1 isa AbstractPhasePolyState
        @test !hasproperty(s1, :branches)
        str1 = sprint(show, s1)
        @test occursin("AffinePhaseState", str1)
        @test occursin("n=2", str1)
        @test occursin("√T", str1)
        @test occursin("final_h=1", str1)

        s2 = simulate([("H", 1)], [("CX", [1, 2]), ("H", 2)])
        @test s2 isa BranchSumState
        @test s2 isa AbstractPhasePolyState
        @test hasproperty(s2, :branches)
        @test length(s2.branches) == 2
        str2 = sprint(show, s2)
        @test occursin("BranchSumState", str2)
        @test occursin("branches=2", str2)

        # Core query routines are type-stable
        s3 = simulate([("H", 1)], [("CX", [1, 2]), ("H", 2)]; n = 65)
        @inferred expect(s1, ("X", 1))
        @inferred expect(s1, "XZ")
        @inferred single_qubit_expectations(s1)
        @inferred amplitude(s1, 0)
        @inferred expect(s2, "ZZ")
        @inferred single_qubit_expectations(s2)
        @inferred amplitude(s2, 0)
        @inferred expect(s3, ("Z", 1))
        @inferred single_qubit_expectations(s3)
        @inferred amplitude(s3, 0)

        # Public state fields are const
        @test_throws ErrorException (s1.n = 99)
        @test_throws ErrorException (s2.n = 99)
    end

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
            ψ_ref  = dense_statevector(sim.n, combined_program(psi, circuit))
            @test ψ_fast isa SparseVector{ComplexF64,Int}
            @test nnz(ψ_fast) == 1 << count_ones(sim.plus)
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
        @test_throws ArgumentError statevector(simulate([("H", 1)]); max_nonzeros = 0)

        # basis-size guard also applies before materialising mid-H branch sums
        large_mid_h = simulate([("H", [1])], [("H", [1])]; n = 63)
        @test_throws ErrorException statevector(large_mid_h)
    end

    @testset "Pauli expectations vs dense reference" begin
        rng = MersenneTwister(2026)
        psi     = [("H", [q]) for q in 1:6]
        circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("T", [5]), ("CX", [6, 1]),
                   ("S", [3]), ("CS", [4, 5]), ("SWAP", [2, 6]), ("Z", [1])]
        sim = simulate(psi, circuit)
        ψ_ref = dense_statevector(sim.n, combined_program(psi, circuit))

        # single-qubit (also verify evaluator caching gives identical repeated results)
        sq = single_qubit_expectations(sim)
        sq2 = single_qubit_expectations(sim)
        @test sq == sq2
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψ_ref, single_pauli_str(sim.n, 'X', q)); atol = 1e-10)
            @test isapprox(sq.Y[q], dense_expect(ψ_ref, single_pauli_str(sim.n, 'Y', q)); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψ_ref, single_pauli_str(sim.n, 'Z', q)); atol = 1e-10)
            # Zero expectations should not carry negative zero sign bit
            sq.X[q] == 0.0 && @test !signbit(sq.X[q])
            sq.Y[q] == 0.0 && @test !signbit(sq.Y[q])
            sq.Z[q] == 0.0 && @test !signbit(sq.Z[q])
        end

        # random multi-qubit Pauli strings
        for _ in 1:50
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψ_ref, P); atol = 1e-10)
        end

        # sparse list, single term, empty list (= identity), case-insensitive strings, Char/Symbol
        @test isapprox(expect(sim, [("X", 1), ("Z", 3)]), expect(sim, "XIZIII"); atol = 1e-12)
        @test isapprox(expect(sim, "xiziii"), expect(sim, "XIZIII"); atol = 1e-12)
        @test expect(sim, Tuple{String,Int}[]) == 1.0
        @test isapprox(expect(sim, ("X", 1)), sq.X[1]; atol = 1e-12)
        @test isapprox(expect(sim, ('Z', 3)), sq.Z[3]; atol = 1e-12)
        @test isapprox(expect(sim, (:Y, 2)), sq.Y[2]; atol = 1e-12)
    end

    @testset "preparation, Pauli inputs, and numeric limits" begin
        for prep in ([("H", 1), ("H", 1)],
                     [("H", 1), ("H", 1), ("H", 1)],
                     [("H", 1), ("H", 2), ("H", 1)],
                     [("I", 1), ("H", 1), ("ID", 2)])
            sim = simulate(prep)
            ref = dense_statevector(sim.n, prep)
            @test Vector(statevector(sim)) ≈ ref
            @test expect(sim, ("Z", 1)) ≈ dense_expect(ref, single_pauli_str(sim.n, 'Z', 1)) atol = 1e-12
        end

        sim = simulate([("H", 1)])
        @test_throws ArgumentError expect(sim, [("X", 1), ("Z", 1)])
        @test_throws ArgumentError expect(sim, [("I", 1), ("X", 1)])
        @test_throws ArgumentError expect(sim, ("XX", 1))
        @test_throws ArgumentError expect(sim, ("", 1))
        @test_throws ArgumentError expect(sim, "Q")
        @test_throws ArgumentError expect(sim, "XX")
        @test_throws ArgumentError simulate([(:FOO, 1)])
        @test_throws ErrorException simulate([], [("H", 1) for _ in 1:64]; max_h = 64)

        spread = simulate([("H", q) for q in 1:4]; final_h = 1:4)
        @test_throws ErrorException amplitude(spread, 0; max_terms = 8)
        @test amplitude(spread, 0; max_terms = 16) ≈ 1 atol = 1e-12
        @test_throws ArgumentError amplitude(spread, 0; max_terms = 0)
        huge = simulate([("H", q) for q in 1:64]; final_h = 1:64)
        @test_throws ErrorException amplitude(huge, 0)
        @test_throws ErrorException amplitude(huge, 0; max_terms = big(1) << 64)

        # Wide registers: values remain representable even where 2.0^m overflows.
        wide = simulate([("H", q) for q in 1:1100])
        @test expect(wide, "I"^1100) == 1.0
        @test expect(wide, ("X", 1)) == 1.0
        widert = simulate([("H", q) for q in 1:1100], [("rT", 1)])
        @test expect(widert, ("X", 1)) ≈ cos(π / 8) atol = 1e-12
        widefinal = simulate([]; n = 1100, final_h = 1:1100)
        @test amplitude(widefinal, 0) ≈ 2.0^-550 rtol = 1e-12
        @test amplitude(wide, 0) ≈ 2.0^-550 rtol = 1e-12

        # Very wide register (m = 2100 > 2048): exercises the `BitWords{K}` fallback.
        ultrawide = simulate([("H", q) for q in 1:2100],
                             [("CZ", [1, 2100]), ("T", 2100), ("rT", 1)])
        @test ultrawide.state.rows[1].mask isa PhasePoly.BitWords
        @test expect(ultrawide, ("Z", 2100)) == 0.0
        @test expect(ultrawide, [("X", 1), ("Z", 2100)]) ≈ cos(π / 8) atol = 1e-12
        @test expect(ultrawide, [("Z", 1), ("X", 2100)]) ≈ cos(π / 4) atol = 1e-12

        # Cancelling H pairs leave 2130 or 2148 qubits in |+⟩. The
        # amplitudes are representable even when a single summand is not.
        paired = simulate([(:H, q) for q in 1:10]; n = 2140, final_h = 1:2140)
        @test amplitude(paired, 0) == ldexp(1.0, -1065)
        branched = simulate([(:H, 1)], [(:H, 1)]; n = 2149, final_h = 2:2149)
        @test amplitude(branched, 0) == nextfloat(0.0)

        # ⟨X⟩ for T|+⟩ is 1/√2. Its 2149th power rounds to the least positive Float64.
        product = simulate([(:H, q) for q in 1:2149], [(:T, q) for q in 1:2149])
        @test expect(product, "X"^2149) == nextfloat(0.0)

        # Two √T factors and 2148 T factors give cos²(π/8) × 2⁻¹⁰⁷⁴.
        # Rounding individual Gauss sums before combining them loses the result.
        mixed = simulate([(:H, q) for q in 1:2150],
                         [(q <= 2 ? :rT : :T, q) for q in 1:2150])
        @test expect(mixed, "X"^2150) == nextfloat(0.0)

        # The last 17 Hadamards undo their preparation. Each phase occurs
        # 2^17 times, but the result is just a one-qubit interference fringe.
        fringe = simulate([(:H, q) for q in 1:18], [(:rT, 1)]; final_h=1:18)
        @test amplitude(fringe, 0) ≈ (1 + cis(π/8)) / 2 atol=1e-15
        @test amplitude(fringe, 1) ≈ (1 - cis(π/8)) / 2 atol=1e-15
        @test amplitude(fringe, 2) == 0
    end

    @testset "input conventions" begin
        sim = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2])])
        @test sim.n == 2
        @test simulate([("H", [1]), ("Z", [1])]).n == 1
        @test simulate([("H", [1])]; n = 3).n == 3

        s1 = simulate([], [("X", [1])])
        ψ = statevector(s1)
        @test abs(ψ[2]) ≈ 1 atol = 1e-12
        @test isapprox(expect(s1, "Z"), -1; atol = 1e-12)

        @test simulate([("H", 1)], [("Z", 1)]).n == 1
        @test simulate([("H", 1)], [("I", 1), ("ID", 1)]).n == 1
    end

    @testset "input states beyond |0>/|+>" begin
        z(s) = expect(s, ("Z", 1))
        x(s) = expect(s, ("X", 1))
        y(s) = expect(s, ("Y", 1))
        @test isapprox(z(simulate([]; n = 1)), 1; atol = 1e-12)
        @test isapprox(z(simulate([("X", [1])])), -1; atol = 1e-12)
        @test isapprox(x(simulate([("H", [1])])), 1; atol = 1e-12)
        @test isapprox(x(simulate([("H", [1]), ("Z", [1])])), -1; atol = 1e-12)
        @test isapprox(y(simulate([("H", [1]), ("S", [1])])), 1; atol = 1e-12)
        @test isapprox(y(simulate([("H", [1]), ("Sdg", [1])])), -1; atol = 1e-12)

        psi = [("H", [1]), ("H", [2]), ("CZ", [1, 2])]
        sim = simulate(psi)
        ψ_ref = dense_statevector(2, psi)
        @test maximum(abs.(Vector(statevector(sim)) .- ψ_ref)) < 1e-12
    end

    @testset "canonical phase cancellation & deterministic controls" begin
        # rT + X + rT = e^{iπ/8} X: cancels to 0 √T terms and exact global phase!
        s_cancel = simulate([("H", 1)], [("rT", 1), ("X", 1), ("rT", 1)])
        @test isempty(s_cancel.state.phase)
        ref_cancel = dense_statevector(1, [("H", 1), ("rT", 1), ("X", 1), ("rT", 1)])
        @test maximum(abs.(Vector(statevector(s_cancel)) .- ref_cancel)) < 1e-12
        @test expect(s_cancel, "X") ≈ dense_expect(ref_cancel, "X") atol = 1e-12
        @test expect(s_cancel, "Y") ≈ dense_expect(ref_cancel, "Y") atol = 1e-12

        # CT on Bell pair (|00> + |11>)/√2 reduces to T (0 √T terms)
        s_bell_ct = simulate([("H", 1)], [("CX", [1, 2]), ("CT", [1, 2])])
        @test count(isodd, values(s_bell_ct.state.phase)) == 0
        ref_bct = dense_statevector(2, [("H", 1), ("CX", [1, 2]), ("CT", [1, 2])])
        @test maximum(abs.(Vector(statevector(s_bell_ct)) .- ref_bct)) < 1e-12

        # CT on anti-Bell pair (|01> + |10>)/√2 cancels to identity (0 phase terms)
        s_ab_ct = simulate([("H", 1)], [("X", 2), ("CX", [1, 2]), ("CT", [1, 2])])
        @test isempty(s_ab_ct.state.phase)
        ref_abct = dense_statevector(2, [("H", 1), ("X", 2), ("CX", [1, 2]), ("CT", [1, 2])])
        @test maximum(abs.(Vector(statevector(s_ab_ct)) .- ref_abct)) < 1e-12

        # Controlled diagonal gates with |0> and |1> deterministic controls (including exact global phase)
        for (gate, qs) in [("Z", [1]), ("S", [1]), ("T", [1]), ("rT", [1]), ("rTdg", [1]),
                           ("CZ", [1, 2]), ("CS", [1, 2]), ("CSdg", [1, 2]), ("CT", [1, 2]), ("CTdg", [1, 2]),
                           ("CCZ", [1, 2, 3]), ("CCS", [1, 2, 3]), ("CCSdg", [1, 2, 3]),
                           ("CCCZ", [1, 2, 3, 4])]
            d = length(qs)
            # All controls in |1> -> pure global phase
            psi_ones = [("X", q) for q in 1:d]
            sim1 = simulate(psi_ones, [(gate, qs)])
            ref1 = dense_statevector(d, vcat(psi_ones, [(gate, qs)]))
            @test maximum(abs.(Vector(statevector(sim1)) .- ref1)) < 1e-12
            @test amplitude(sim1, (1 << d) - 1) ≈ ref1[end] atol = 1e-12

            # One control in |0> -> identity
            if d >= 2
                psi_zero = vcat([("H", q) for q in 1:(d - 1)])
                sim0 = simulate(psi_zero, [(gate, qs)]; n = d)
                @test isempty(sim0.state.phase)
                ref0 = dense_statevector(d, vcat(psi_zero, [(gate, qs)]))
                @test maximum(abs.(Vector(statevector(sim0)) .- ref0)) < 1e-12

                # One control pinned to |1>, rest in |+> -> reduces level by 1
                psi_mix = vcat([("H", q) for q in 1:(d - 1)], [("X", d)])
                simm = simulate(psi_mix, [(gate, qs)]; n = d)
                refm = dense_statevector(d, vcat(psi_mix, [(gate, qs)]))
                @test maximum(abs.(Vector(statevector(simm)) .- refm)) < 1e-12
                @test count(isodd, values(simm.state.phase)) == 0
            end
        end
    end

    @testset "parse_qasm and load_qasm" begin
        qasm_src = """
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
            y q[1];
            """
        n, gates = parse_qasm(qasm_src)
        @test n == 3
        @test (:Y, [2]) in gates
        sim = simulate(gates; n = n)
        ψ_fast = statevector(sim)
        ψ_ref  = dense_statevector(n, gates)
        @test maximum(abs.(Vector(ψ_fast) .- ψ_ref)) < 1e-12

        # File loading via load_qasm matches parse_qasm
        mktempdir() do dir
            path = joinpath(dir, "c.qasm")
            write(path, qasm_src)
            nf, gatesf = load_qasm(path)
            @test nf == n && gatesf == gates
            @test_throws ArgumentError load_qasm(joinpath(dir, "missing.qasm"))
        end

        # Rich angle expressions & minimal canonical gate emission
        n_ang, g_ang = parse_qasm("""
            OPENQASM 2.0;
            qreg q[2];
            h q[0]; h q[1];
            p(+pi/2) q[0];
            p(-(pi/4)) q[0];
            p(pi/2 + pi/4) q[1];
            p((3*PI)/8) q[1];
            rz(2pi)q[0];
            p(-pi/8) q[0];
            cp(-pi/4) q[0], q[1];
            cp(-pi/2) q[0], q[1];
            """)
        @test n_ang == 2
        @test (:Tdg, [1]) in g_ang
        @test (:rTdg, [1]) in g_ang
        @test (:CTdg, [1, 2]) in g_ang
        @test (:CSdg, [1, 2]) in g_ang
        sim_ang = simulate(g_ang; n = n_ang)
        @test maximum(abs.(Vector(statevector(sim_ang)) .- dense_statevector(n_ang, g_ang))) < 1e-12

        # Compare to the intended angles independently of the emitted gate list.
        _, rotations = parse_qasm("""
            qreg q[2]; h q[0]; h q[1];
            p(1e16 + pi/4 - 1e16) q[0];
            rz(1e8 * 2*pi + pi/4) q[1];
            cp(0.7853981633974483) q[0],q[1]; // decimal π/4
            """)
        @test Vector(statevector(simulate(rotations))) ≈
              cis(-π / 8) .* [1, cis(π / 4), cis(π / 4), cis(3π / 4)] ./ 2
    end

    @testset "fails fast on unsuitable input" begin
        @test_throws ArgumentError simulate([("Z", [1]), ("H", [1])])
        @test_throws ArgumentError simulate([("H", [1])], [("CCX", [1, 2, 3])])
        @test_throws ArgumentError simulate([("H", [1])], [("TOFFOLI", [1, 2, 3])])
        @test_throws ArgumentError simulate([("H", [1])], [("CSWAP", [1, 2, 3])])
        @test_throws ArgumentError simulate([("H", [1])], [("FREDKIN", [1, 2, 3])])
        @test_throws ArgumentError simulate([("H", [1])], [("FOO", [1])])
        @test_throws ArgumentError simulate([("H", [1])], [("CZ", [1])])
        @test_throws ArgumentError simulate([("H", [1])], [("Z", [5])]; n = 2)
        @test_throws ArgumentError simulate([("H", [1])], [("I", [5])]; n = 2)
        @test_throws ArgumentError simulate([]; n = 0)
        @test_throws ArgumentError simulate([])

        # QASM: sub-π/8 phase, Toffoli, Fredkin, bad angles rejected immediately
        @test_throws ArgumentError parse_qasm("qreg q[1];\nrz(pi/16) q[0];\n")
        @test_throws ArgumentError parse_qasm("qreg q[3];\nccx q[0],q[1],q[2];\n")
        @test_throws ArgumentError parse_qasm("qreg q[3];\ncswap q[0],q[1],q[2];\n")
        @test_throws ArgumentError parse_qasm("qreg q[1];\np(pi/0) q[0];\n")
        @test_throws ArgumentError parse_qasm("qreg q[1];\np(2**pi) q[0];\n")
        @test_throws ArgumentError parse_qasm("qreg q[1];\np() q[0];\n")
    end

    @testset "QASM input validation" begin
        for instruction in ("measure q[0] -> c[0]", "reset q[0]", "x q[3]",
                            "rz(pi/2) q[0],q[1]", "cx q[0]", "cx q[0],q[0]",
                            "h(pi) q[0]", "rz q[0]", "x other[0]", "x q[0] junk",
                            "x q[0],", "id q[3]", "p(0) q[3]", "barrier q[3]",
                            "barrier other", "barrier", "if(c==1) x q[0]",
                            "p(1e-10) q[0]", "cp(pi/4+1e-10) q[0],q[1]",
                            "p(1e100+pi/4-1e100) q[0]",
                            "p((1+1e-100-1)*1e100*pi/4) q[0]",
                            "p((1e-100+1-1)*1e100*pi/16) q[0]",
                            "rz((1-1e-100-1)*1e100*pi/8) q[0]",
                            "gate myg a { x a")
            @test_throws ArgumentError parse_qasm("OPENQASM 2.0; qreg q[3]; creg c[3]; $instruction;")
        end
        # Low precision used to round the odd multiplier down and emit identity.
        setprecision(BigFloat, 24) do
            @test_throws ArgumentError parse_qasm("qreg q[1]; p(100000001*pi/4) q[0];")
        end
        for program in ("OPENQASM 3.0; qreg q[1];", "qreg q[0];",
                        "qreg q[1] junk;", "include \"custom.inc\"; qreg q[1];",
                        "x q[0]; qreg q[1];", "qreg a[1]; qreg b[1];",
                        "qreg q[1]; x q[0]", "qreg 01[1]; x 01[0];",
                        "qreg q[1]; creg q[1];", "creg c[1]; creg c[1]; qreg q[1];",
                        "qreg q[1]; OPENQASM 2.0;", "OPENQASM 2.0; OPENQASM 2.0; qreg q[1];",
                        "OPENQASM 2.0;")
            @test_throws ArgumentError parse_qasm(program)
        end

        n, gates = parse_qasm("""
            OPENQASM 2.0;
            include "qelib1.inc";
            qreg q[3]; creg c[3];
            h q[0]; barrier q; barrier q[0], q[2];
            rz ( pi / 2 ) q[0]; cp( pi / 4 ) q[0], q[1];
            """)
        sim = simulate(gates; n = n)
        @test sim.n == 3
        @test amplitude(sim, 0) ≈ cis(-π / 4) / sqrt(2) atol = 1e-12
        @test amplitude(sim, 1) ≈ cis(π / 4) / sqrt(2) atol = 1e-12
    end

    @testset "Pauli sums over parity relations" begin
        # No quadratic fit is needed. A triangular equation estimate would
        # wrongly put this independent product above the memory limit.
        independent = simulate([(:H, q) for q in 1:1024], [(:rT, q) for q in 1:1024])
        @test expect(independent, "X"^1024) ≈ cospi(1/8)^1024 rtol=1e-12

        # A long product should round once at the subnormal boundary.
        for k in (773, 774)
            body = vcat([(:rT, q) for q in 1:800], [(:T, q) for q in 1:k])
            sim = simulate([(:H, q) for q in 1:800], body)
            reference = cospi(big(3)/8)^k * cospi(big(1)/8)^(800 - k)
            @test expect(sim, "X"^800) == Float64(reference)
        end

        # Each triple of plus bits contributes four flipped parities with
        # one relation. Summing the local choices gives cos^4 θ + sin^4 θ.
        prep = [(:H, i) for i in 1:60]
        gates = [(:rT, [i]) for i in 1:60]
        for j in 1:3:60
            append!(gates, [(:CX, [j, j+2]), (:CX, [j+1, j+2]), (:rT, [j+2]),
                            (:CX, [j+1, j+2]), (:CX, [j, j+2])])
        end
        sim = simulate(prep, gates)
        @test expect(sim, "X"^60) ≈ 0.75^20 rtol=1e-12

        # Two XOR triples share qubit 3. Fixing either relation leaves the
        # other to factor, including when a Y shifts the required sign.
        prep = [(:H, i) for i in 1:7]
        gates = [(:rT, [i]) for i in 1:7]
        for (a, b, q) in ((1, 2, 3), (3, 4, 5))
            append!(gates, [(:CX, [a, q]), (:CX, [b, q]), (:rT, [q]),
                            (:CX, [b, q]), (:CX, [a, q])])
        end
        sim = simulate(prep, gates)
        ref = dense_statevector(7, combined_program(prep, gates))
        for P in ("XXXXXXX", "YYYYYYY", "YXYXXXX")
            @test expect(sim, P) ≈ dense_expect(ref, P) atol=1e-12
        end

        # X1 flips 64 independent parities x1 ⊻ xj. Their means multiply.
        # The extra Z1 sign for Y1 is outside their span and averages to zero.
        prep = [(:H, i) for i in 1:65]
        gates = Tuple{Symbol,Vector{Int}}[]
        for j in 2:65
            append!(gates, [(:CX, [1, j]), (:rT, [j]), (:CX, [1, j])])
        end
        sim = simulate(prep, gates)
        singles = single_qubit_expectations(sim)
        @test singles.X[1] ≈ cospi(1/8)^64 rtol=1e-12
        @test singles.Y[1] == 0.0
        @test singles.Z[1] == 0.0

        # An extra T on x1 cannot be absorbed into the 64 masks above.
        # Conditioning on x1 leaves 64 independent one-bit averages.
        push!(gates, (:T, [1]))
        fringe = cospi(1/4) * cospi(1/8)^64
        @test expect(simulate(prep, gates), (:X, 1)) ≈ fringe rtol=1e-13

        # With an internal H, the auxiliary-X term for I or X₁ has
        # an isolated sign. Z₁ still asks for the original hard X₁ query.
        wide_h = simulate(prep, vcat(gates, [(:H, [1])]))
        @test expect(wide_h, "I"^65) == 1.0
        @test expect(wide_h, (:X, 1)) == 0.0
        @test expect(wide_h, (:Z, 1)) ≈ fringe rtol=1e-13

        # All 64 pairs share f=x65. If f=0 the phases cancel, otherwise
        # each X contributes cos(π/4). A mid-H can bias f without changing
        # the pairing. Inserting Z on f reverses the second contribution.
        pairs = Tuple{Symbol,Vector{Int}}[]
        for q in 1:64
            append!(pairs, [(:rT,[q]), (:CX,[65,q]), (:rTdg,[q]), (:CX,[65,q])])
        end
        for biased in (false, true)
            body = biased ? vcat([(:T,[65]), (:H,[65]), (:S,[65])], pairs) : pairs
            p0 = biased ? cospi(1/8)^2 : 0.5
            sim = simulate(prep, body)
            @test expect(sim, "X"^64 * "I") ≈ p0 + (1-p0)*2.0^-32 atol=1e-14
            @test expect(sim, "X"^64 * "Z") ≈ p0 - (1-p0)*2.0^-32 atol=1e-14
        end

        # A two-bit shared parity and a T outside the span of the odd masks
        # force the paired calculation even at a size we can check densely.
        prep = [(:H, q) for q in 1:7]
        body = [(:T, [7])]
        for q in 1:4
            append!(body, [(:rT,[q]), (:CX,[5,q]), (:CX,[6,q]), (:rTdg,[q]),
                           (:CX,[6,q]), (:CX,[5,q])])
        end
        sim = simulate(prep, body)
        ref = dense_statevector(7, combined_program(prep, body))
        for P in ("XXXXIIX", "YXXYZZX", "XXXXIIY", "XXYYIIY")
            @test expect(sim, P) ≈ dense_expect(ref, P) atol=1e-13
        end

        # Four pairs give (1 + 1/4)/2. The T spectators multiply this by
        # 2^-1074, so rounding the two sectors separately would lose the sum.
        tiny_pairs = Tuple{Symbol,Vector{Int}}[]
        for q in 1:4
            append!(tiny_pairs, [(:rT,[q]), (:CX,[5,q]), (:rTdg,[q]), (:CX,[5,q])])
        end
        append!(tiny_pairs, [(:T,[q]) for q in 6:2153])
        tiny = simulate([(:H,q) for q in 1:2153], tiny_pairs)
        @test expect(tiny, "XXXXI" * "X"^2148) == nextfloat(0.0)

        # An affine sign, a negative angle and a final Hadamard. Adding CS
        # with just one end flipped introduces a cross term outside the span.
        prep = [(:H, i) for i in 1:9]
        body = [(:rT, [i]) for i in 1:8]
        append!(body, [(:T, [1]), (:X, [2]), (:S, [3]), (:Tdg, [4])])
        for circuit in (body, vcat(body, [(:CS, [1, 9])]))
            sim = simulate(prep, circuit; final_h=[3])
            ref = dense_statevector(9, combined_program(prep, circuit, [3]))
            for P in ("XXZXXXXXI", "YYZYYYYYI", "YXYXXXXXZ", "XYZZXXXXX")
                @test expect(sim, P) ≈ dense_expect(ref, P) atol=1e-12
            end
        end
    end

    @testset "root-T (level-4 sqrt(T)) via sqrt(T)-count branching" begin
        s = simulate([("H", [1])], [("rT", [1])])
        @test isapprox(expect(s, ("X", 1)), cos(π / 8); atol = 1e-12)
        @test isapprox(expect(s, ("Y", 1)), sin(π / 8); atol = 1e-12)
        @test isapprox(expect(s, ("Z", 1)), 0;          atol = 1e-12)

        s2 = simulate([("H", [1])], [("rTdg", [1])])
        @test isapprox(expect(s2, ("Y", 1)), -sin(π / 8); atol = 1e-12)

        s_merged = simulate([("H", [1])], [("rT", [1]), ("Z", [1])])
        @test isapprox(expect(s_merged, ("X", 1)), cos(9π / 8); atol = 1e-12)
        @test isapprox(expect(s_merged, ("Y", 1)), sin(9π / 8); atol = 1e-12)

        psi     = [("H", [1])]
        circuit = [("CX", [1, 2]), ("rT", [2]), ("CX", [1, 3]), ("rTdg", [3]),
                   ("T", [1]), ("CX", [2, 4]), ("rT", [4]), ("Z", [2]), ("CCZ", [1, 2, 3])]
        sim = simulate(psi, circuit)
        ψref = dense_statevector(sim.n, combined_program(psi, circuit))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        sq = single_qubit_expectations(sim)
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψref, single_pauli_str(sim.n, 'X', q)); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψref, single_pauli_str(sim.n, 'Z', q)); atol = 1e-10)
        end
        rng = MersenneTwister(7)
        for _ in 1:30
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end

        psi3 = [("H", [1]), ("H", [2]), ("H", [3])]
        circ3 = [("CCZ", [1, 2, 3]), ("rT", [1]), ("CS", [2, 3]), ("rTdg", [2])]
        sim3 = simulate(psi3, circ3)
        ψr3 = dense_statevector(sim3.n, combined_program(psi3, circ3))
        for _ in 1:20
            P = randpauli(rng, sim3.n)
            @test isapprox(expect(sim3, P), dense_expect(ψr3, P); atol = 1e-10)
        end

        # QASM p(pi/8) and named aliases
        n4, g4 = parse_qasm("""
            OPENQASM 2.0;
            include "qelib1.inc";
            qreg q[3];
            h q[0];
            cx q[0],q[1];
            p(pi/8) q[1];
            cx q[0],q[2];
            p(-pi/8) q[2];
            """)
        @test maximum(abs.(Vector(statevector(simulate(g4; n = n4))) .- dense_statevector(n4, g4))) < 1e-12

        n5, g5 = parse_qasm("""
            OPENQASM 2.0;
            include "qelib1.inc";
            qreg q[3];
            h q[0]; h q[1]; h q[2];
            rt q[0]; RootT q[1]; SqrtT q[2];
            rtdg q[0]; RootTdg q[1]; SqrtTdg q[2];
            T^(1/2) q[0]; T^(-1/2) q[1]; Tdg^(1/2) q[2];
            """)
        @test n5 == 3
        @test g5 == [(:H, [1]), (:H, [2]), (:H, [3]),
                     (:rT, [1]), (:rT, [2]), (:rT, [3]),
                     (:rTdg, [1]), (:rTdg, [2]), (:rTdg, [3]),
                     (:rT, [1]), (:rTdg, [2]), (:rTdg, [3])]
        @test maximum(abs.(Vector(statevector(simulate(g5; n = n5))) .- dense_statevector(n5, g5))) < 1e-12
    end

    @testset "√T-rung gates: CT/CTdg/CCS/CCSdg/CCCZ" begin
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

        psi   = [("H", [1]), ("H", [2]), ("H", [3]), ("H", [4])]
        circ  = [("CTdg", [1, 2]), ("CCS", [1, 2, 3]), ("T", [4]), ("CZ", [2, 4]),
                 ("CCCZ", [1, 2, 3, 4]), ("CCSdg", [2, 3, 4]), ("CT", [1, 4])]
        sim   = simulate(psi, circ)
        ψref  = dense_statevector(4, combined_program(psi, circ))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        rng = MersenneTwister(13)
        for _ in 1:15
            P = randpauli(rng, sim.n)
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end

        @test isapprox(expect(simulate([("H", [1]), ("H", [2]), ("H", [3])], [(:CCS, [1, 2, 3])]), "XYZ"),
                       expect(simulate([("h", [1]), ("h", [2]), ("h", [3])], [("ccs", [1, 2, 3])]), "XYZ"); atol = 1e-12)
        @test_throws ArgumentError simulate([("H", [1])], [("CCS", [1, 2])])
        @test_throws ArgumentError simulate([("H", [1])], [("CCCZ", [1, 2, 3])])

        nq, gq = parse_qasm("""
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
        @test nq == 4
        @test maximum(abs.(Vector(statevector(simulate(gq; n = nq))) .- dense_statevector(nq, gq))) < 1e-12
    end

    @testset "CCCZ / CCS hard limits" begin
        @test simulate([("H", [q]) for q in 1:4], [("CCCZ", [1, 2, 3, 4])]).n == 4
        toomanyz = [("CCCZ", [1, 2, 3, 4]) for _ in 1:5]
        @test_throws ErrorException simulate([("H", [q]) for q in 1:4], toomanyz)
        @test simulate([("H", [q]) for q in 1:4], toomanyz; max_cccz = 5).n == 4

        toomanys = [("CCS", [1, 2, 3]) for _ in 1:9]
        @test_throws ErrorException simulate([("H", [q]) for q in 1:3], toomanys)
        @test simulate([("H", [q]) for q in 1:3], toomanys; max_ccs = 9).n == 3
        @test_throws ErrorException simulate([("H", [q]) for q in 1:3],
                                            [("CCSdg", [1, 2, 3]) for _ in 1:9])
        psi_heavy = vcat([("H", [q]) for q in 1:4], [("CCCZ", [1, 2, 3, 4]) for _ in 1:5])
        @test_throws ErrorException simulate(psi_heavy)

        @test_throws ArgumentError simulate([("H", 1)]; max_cccz = -1)
        @test_throws ArgumentError simulate([("H", 1)]; max_ccs = -1)
        @test_throws ArgumentError simulate([("H", 1)]; max_h = -1)
    end

    @testset "mid-circuit Hadamard (branching)" begin
        # Two branches with 2^24 entries each. A fresh wire doubles their
        # combined support, while an H on a prepared wire leaves it unchanged.
        prep24 = [(:H, q) for q in 1:24]
        disjoint = simulate(prep24, [(:H, 25)])
        overlap = simulate(prep24, [(:H, 1)]; n=25)
        @test (@atomic disjoint._eval) isa PhasePoly._PostselectedEvaluator &&
              expect(disjoint, (:X, 25)) == 1.0
        @test (@atomic overlap._eval) === nothing
        @test_throws ErrorException statevector(disjoint; max_nonzeros=16)

        # On the first wire H,T,H,T,H,T gives ⟨Y⟩ = 1/2 + 1/√8.
        # After the T spectators, each auxiliary contribution rounds to
        # zero on its own, but the complete sum is still representable.
        body = [(:T, q) for q in 1:2149]
        append!(body, [(:H, 1), (:T, 1), (:H, 1), (:T, 1)])
        tiny = simulate([(:H, q) for q in 1:2149], body)
        @test expect(tiny, "Y" * "X"^2148) == nextfloat(0.0)

        # Pad an entangled two-H circuit to exceed each sparse limit
        # independently. Compare the projected auxiliary qubits with dense H.
        local_prep = [(:H, 1), (:T, 1)]
        body = [(:CX,[1,2]), (:H,[1]), (:CS,[1,2]), (:H,[2]), (:CX,[2,1])]
        ref = dense_statevector(2, combined_program(local_prep, body, [2]))
        for (n, extras) in ((65, 3:2), (26, 3:26))
            prep = [(:H, 1)]
            append!(prep, [(:H, q) for q in extras])
            push!(prep, (:T, 1))
            wide = simulate(prep, body; n=n, final_h=[2])
            for a in "IXYZ", b in "IXYZ"
                P = string(a, b)
                @test expect(wide, P * "I"^(n-2)) ≈ dense_expect(ref, P) atol=1e-13
            end
            sq = single_qubit_expectations(wide)
            @test length(sq.X) == n
            @test sq.Y[2] ≈ dense_expect(ref, "IY") atol=1e-13
            @test sq.X[3] ≈ (isempty(extras) ? 0.0 : 1.0) atol=1e-13
        end

        psi     = [("H", [1])]
        circuit = [("CX", [1, 2]), ("T", [2]), ("H", [2]), ("CZ", [1, 2]), ("H", [1]), ("S", [2])]
        sim = simulate(psi, circuit)
        @test sim isa BranchSumState
        @test hasproperty(sim, :branches)
        @test length(sim.branches) == 4

        ψref = dense_statevector(sim.n, combined_program(psi, circuit))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        for P in ("XX", "YZ", "ZI", "IY", "XY", "ZZ", "II")
            @test isapprox(expect(sim, P), dense_expect(ψref, P); atol = 1e-10)
        end
        # Repeat after evaluator is cached
        @test isapprox(expect(sim, "ZZ"), dense_expect(ψref, "ZZ"); atol = 1e-10)
        sq = single_qubit_expectations(sim)
        for q in 1:sim.n
            @test isapprox(sq.X[q], dense_expect(ψref, single_pauli_str(sim.n, 'X', q)); atol = 1e-10)
            @test isapprox(sq.Y[q], dense_expect(ψref, single_pauli_str(sim.n, 'Y', q)); atol = 1e-10)
            @test isapprox(sq.Z[q], dense_expect(ψref, single_pauli_str(sim.n, 'Z', q)); atol = 1e-10)
        end
        for w in 0:3
            @test isapprox(amplitude(sim, w), ψref[w + 1]; atol = 1e-12)
        end

        sim2 = simulate([("H", [1])], [("rT", [1]), ("H", [1]), ("T", [1])])
        ψr2 = dense_statevector(sim2.n, combined_program([("H", [1])], [("rT", [1]), ("H", [1]), ("T", [1])]))
        @test maximum(abs.(Vector(statevector(sim2)) .- ψr2)) < 1e-12
        @test isapprox(expect(sim2, "Z"), dense_expect(ψr2, "Z"); atol = 1e-10)

        @test simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2])]) isa AffinePhaseState
        many = simulate([("H", [1])], [("H", [1]) for _ in 1:13])
        @test many isa ContractionState
        @test expect(many, "Z") == 1
        @test_throws ErrorException simulate([("H", [1])], [("H", [1]) for _ in 1:3]; max_h = 2)
    end

    @testset "bounded-width contraction" begin
        # More H gates than can be enumerated with a machine-word index.
        prep = [(:H, q) for q in 1:70]
        sim = simulate(prep, [ [(:rT, q) for q in 1:70]; prep ])
        @test expect(sim, "Z"^70) ≈ cospi(1/8)^70 rtol=1e-13
        @test expect(sim, "I"^70) == 1
        @test_throws ErrorException statevector(sim)
        @test_throws ErrorException amplitude(sim, 0)

        # X on one CCZ input leaves a quadratic sign on the other two.
        gates = [(:CCZ, [1,2,3])]
        limited = simulate(prep[1:3], gates; max_width=0)
        @test expect(limited, "III") == 1
        @test_throws ErrorException expect(limited, "XII")
        @test expect(simulate(prep[1:3], gates; max_width=1), "XII") == 0.5
        @test_throws ArgumentError simulate(prep; max_width=true)
        @test_throws ArgumentError simulate(prep; max_width=-1)

        # Keep the low bit of a subnormal after a long product.
        tiny = simulate([(:H, q) for q in 1:2149], [(:T, q) for q in 1:2149]; max_width=0)
        @test expect(tiny, "X"^2149) == nextfloat(0.0)
    end

    @testset "global phase conventions (Y = i·X·Z, QASM rz)" begin
        sy = simulate([], [("Y", [1])]; n = 1)
        @test isapprox(statevector(sy)[2], im; atol = 1e-12)
        @test isapprox(amplitude(sy, 1), im; atol = 1e-12)
        sy2 = simulate([("X", [1])], [("Y", [1])])
        @test isapprox(statevector(sy2)[1], -im; atol = 1e-12)

        syp = simulate([("H", [1])], [("Y", [1])])
        @test isapprox(expect(syp, ("X", 1)), -1; atol = 1e-12)
        @test isapprox(statevector(syp)[1], -im / sqrt(2); atol = 1e-12)
        @test isapprox(statevector(syp)[2],  im / sqrt(2); atol = 1e-12)

        psi  = [("H", [1]), ("H", [2])]
        circ = [("CX", [1, 2]), ("Y", [2]), ("T", [1]), ("CZ", [1, 2]), ("Y", [1])]
        sim  = simulate(psi, circ)
        ψref = dense_statevector(2, combined_program(psi, circ))
        @test maximum(abs.(Vector(statevector(sim)) .- ψref)) < 1e-12
        for w in 0:3
            @test isapprox(amplitude(sim, w), ψref[w + 1]; atol = 1e-12)
        end

        _, grz = parse_qasm("qreg q[1]; h q[0]; rz(pi/2) q[0];")
        _, gp  = parse_qasm("qreg q[1]; h q[0]; p(pi/2) q[0];")
        ψrz = statevector(simulate(grz; n = 1))
        ψp  = statevector(simulate(gp; n = 1))
        @test isapprox(ψrz[1], cis(-π / 4) / sqrt(2); atol = 1e-12)
        @test isapprox(ψrz[2], cis(+π / 4) / sqrt(2); atol = 1e-12)
        @test isapprox(ψp[1], 1 / sqrt(2); atol = 1e-12)
        @test isapprox(ψp[2], im / sqrt(2); atol = 1e-12)
        @test isapprox(expect(simulate(grz; n = 1), "Y"), expect(simulate(gp; n = 1), "Y"); atol = 1e-12)

        _, g2pi = parse_qasm("qreg q[1]; rz(2*pi) q[0];")
        @test isapprox(statevector(simulate(g2pi; n = 1))[1], -1; atol = 1e-12)
    end

    @testset "duplicate qubit indices rejected at input" begin
        for bad in [("CX", [1, 1]), ("CZ", [2, 2]), ("SWAP", [3, 3]), ("CS", [1, 1]),
                    ("CCZ", [1, 2, 2]), ("CT", [4, 4]), ("CCS", [1, 2, 1]),
                    ("CCCZ", [1, 2, 3, 2])]
            @test_throws ArgumentError simulate([("H", [1])], [bad]; n = 4)
        end
        @test_throws ArgumentError simulate([("H", [1]), ("CZ", [1, 1])])
        @test_throws ArgumentError simulate([("H", [1])], [("Z", [1])]; final_h = [1, 1])
        @test simulate([("H", [1])], [("CZ", [1, 2])]).n == 2
    end

    @testset "final Hadamard layer (final_h)" begin
        rng = MersenneTwister(99)
        cases = [
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("CZ", [1, 2]), ("T", [1]), ("CS", [2, 3]), ("S", [2])], [1, 2, 3]),
            ([("H", [1]), ("H", [2]), ("H", [3]), ("H", [4])],
             [("CZ", [1, 2]), ("CZ", [3, 4]), ("T", [1]), ("Tdg", [3]), ("CS", [2, 4])], [1, 3]),
            ([("H", [1]), ("H", [2])], [("CX", [1, 2]), ("T", [2]), ("Z", [1])], [2]),
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("CCZ", [1, 2, 3]), ("T", [1]), ("CZ", [2, 3])], [3]),
            ([("H", [1]), ("H", [2]), ("H", [3])],
             [("rT", [1]), ("CZ", [2, 3]), ("T", [2])], [1, 2]),
        ]
        for (psi, circuit, fh) in cases
            sim = simulate(psi, circuit; final_h = fh)
            @test sim.final_h == reduce(|, (UInt(1) << (q - 1) for q in fh); init = UInt(0))
            ref = dense_statevector(sim.n, combined_program(psi, circuit, fh))

            @test maximum(abs.(Vector(statevector(sim)) .- ref)) < 1e-12
            for w in 0:((1 << sim.n) - 1)
                @test isapprox(amplitude(sim, w), ref[w + 1]; atol = 1e-12)
            end
            for _ in 1:30
                P = randpauli(rng, sim.n)
                @test isapprox(expect(sim, P), dense_expect(ref, P); atol = 1e-10)
            end
            sq = single_qubit_expectations(sim)
            for q in 1:sim.n
                @test isapprox(sq.X[q], dense_expect(ref, single_pauli_str(sim.n, 'X', q)); atol = 1e-10)
                @test isapprox(sq.Y[q], dense_expect(ref, single_pauli_str(sim.n, 'Y', q)); atol = 1e-10)
                @test isapprox(sq.Z[q], dense_expect(ref, single_pauli_str(sim.n, 'Z', q)); atol = 1e-10)
            end
        end

        # H·H = I cancellation in sparse final_h butterfly leaves nnz == 1
        h2 = simulate([("H", q) for q in 1:5]; final_h = 1:5)
        ψ_h2 = statevector(h2)
        @test nnz(ψ_h2) == 1
        @test ψ_h2[1] ≈ 1.0 atol = 1e-12

        # 10-qubit H·D·H succeeds cleanly with tight max_nonzeros = 1024 (no 2^20 blowup!)
        iqp = simulate([("H", q) for q in 1:10],
                       [("CZ", [q, q + 1]) for q in 1:9]; final_h = 1:10)
        ψ_iqp = statevector(iqp; max_nonzeros = 1024)
        @test sum(abs2, ψ_iqp) ≈ 1.0 atol = 1e-12
        @test amplitude(iqp, 0) ≈ ψ_iqp[1] atol = 1e-12

        # amplitude accepts integer, vector, and string output specs interchangeably
        sim = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2]), ("T", [1])]; final_h = [1, 2])
        @test isapprox(amplitude(sim, [1, 0]), amplitude(sim, 1); atol = 1e-12)
        @test isapprox(amplitude(sim, "10"), amplitude(sim, 1); atol = 1e-12)

        # invalid amplitude bitstrings rejected
        @test_throws ArgumentError amplitude(sim, -1)
        @test_throws ArgumentError amplitude(sim, 4)
        @test_throws ArgumentError amplitude(sim, [1])
        @test_throws ArgumentError amplitude(sim, [1, 0, 1])
        @test_throws ArgumentError amplitude(sim, [1, 2])
        @test_throws ArgumentError amplitude(sim, "")
        @test_throws ArgumentError amplitude(sim, "101")
        @test_throws ArgumentError amplitude(sim, "1x")

        # max_nonzeros guards the final_h expansion
        spread = simulate([("H", [1])], []; n = 20, final_h = collect(1:20))
        @test_throws ErrorException statevector(spread; max_nonzeros = 2)

        # no final_h is the identity
        s0 = simulate([("H", [1]), ("H", [2])], [("CZ", [1, 2]), ("T", [1])])
        @test s0.final_h == 0
        @test isapprox(amplitude(s0, 0), statevector(s0)[1]; atol = 1e-12)

        # out-of-range final_h qubit rejected
        @test_throws ArgumentError simulate([("H", [1])], [("Z", [1])]; final_h = [2])

        # final_h together with mid-circuit H matches dense reference
        psi = [("H", [1])]
        circ = [("CX", [1, 2]), ("T", [2]), ("H", [2]), ("S", [1])]
        simb = simulate(psi, circ; final_h = [1])
        refb = dense_statevector(simb.n, combined_program(psi, circ, [1]))
        @test maximum(abs.(Vector(statevector(simb)) .- refb)) < 1e-12
        for w in 0:3
            @test isapprox(amplitude(simb, w), refb[w + 1]; atol = 1e-12)
        end
        for P in ("XX", "YZ", "ZI", "IY", "ZZ")
            @test isapprox(expect(simb, P), dense_expect(refb, P); atol = 1e-10)
        end
    end

    @testset "randomized cross-checks against dense reference" begin
        rng = MersenneTwister(314159)
        pool = [(:X, 1), (:Y, 1), (:Z, 1), (:S, 1), (:Sdg, 1), (:T, 1), (:Tdg, 1),
                (:rT, 1), (:rTdg, 1), (:CX, 2), (:SWAP, 2), (:CZ, 2), (:CS, 2), (:CSdg, 2),
                (:CT, 2), (:CTdg, 2), (:CCZ, 3), (:CCS, 3), (:CCSdg, 3), (:CCCZ, 4)]
        for trial in 1:15
            n = rand(rng, 3:5)
            # Random leading H subset + random prep decorations
            h_qs = [q for q in 1:n if rand(rng, Bool)]
            psi = Tuple{Symbol,Vector{Int}}[(:H, [q]) for q in h_qs]
            for _ in 1:3
                g, a = rand(rng, [(:X, 1), (:Z, 1), (:S, 1), (:CZ, 2)])
                push!(psi, (g, randperm(rng, n)[1:a]))
            end

            # Random body gates (keeping level-4 gates modest so 2^t stays fast)
            circ = Tuple{Symbol,Vector{Int}}[]
            n_lvl4 = 0
            for _ in 1:10
                g, a = rand(rng, pool)
                a <= n || continue
                if g in (:rT, :rTdg, :CT, :CTdg, :CCS, :CCSdg, :CCCZ)
                    n_lvl4 >= 2 && continue
                    n_lvl4 += 1
                end
                push!(circ, (g, randperm(rng, n)[1:a]))
            end
            # Occasionally insert 1-2 mid-circuit H gates
            if trial % 4 == 0
                insert!(circ, rand(rng, 1:(length(circ) + 1)), (:H, [rand(rng, 1:n)]))
            end
            fh = [q for q in 1:n if rand(rng) < 0.35]

            sim = simulate(psi, circ; n = n, final_h = fh)
            contracted = simulate(psi, circ; n = n, final_h = fh, max_width = 8)
            ref = dense_statevector(n, combined_program(psi, circ, fh))

            @test maximum(abs.(Vector(statevector(sim)) .- ref)) < 1e-11
            @test Vector(statevector(contracted)) ≈ ref atol=1e-11
            for _ in 1:4
                w = rand(rng, 0:((1 << n) - 1))
                @test isapprox(amplitude(sim, w), ref[w + 1]; atol = 1e-11)
                @test amplitude(contracted, w) ≈ ref[w + 1] atol=1e-11
            end
            for _ in 1:8
                P = randpauli(rng, n)
                @test isapprox(expect(sim, P), dense_expect(ref, P); atol = 1e-10)
                @test expect(contracted, P) ≈ dense_expect(ref, P) atol=1e-10
            end
        end
    end

    @testset "strict input validation, generators, and concurrency" begin
        # Bool, String, and Float rejected as qubit specs / scalar caps
        @test_throws ArgumentError simulate([("H", true)])
        @test_throws ArgumentError simulate([("H", [true])])
        @test_throws ArgumentError simulate([("H", "1")])
        @test_throws ArgumentError simulate([("H", [1.0])])
        @test_throws ArgumentError simulate([("H", [1.5])])
        @test_throws ArgumentError simulate([("H", 1)]; n = true)
        @test_throws ArgumentError simulate([("H", 1)]; max_cccz = true)
        @test_throws ArgumentError simulate([("H", 1)]; max_ccs = true)
        @test_throws ArgumentError simulate([("H", 1)]; max_h = true)
        @test_throws ArgumentError simulate([("H", 1)]; final_h = [true])
        @test_throws ArgumentError simulate([("H", 1)]; final_h = true)
        @test_throws ArgumentError simulate([("H", 1)]; final_h = "1")

        s1 = simulate([("H", 1)])
        @test_throws ArgumentError expect(s1, ("X", true))
        @test_throws ArgumentError expect(s1, [("X", true)])
        @test_throws ArgumentError amplitude(s1, true)
        @test_throws ArgumentError amplitude(s1, 1.0)
        @test_throws ArgumentError amplitude(s1, '1')
        @test_throws ArgumentError amplitude(s1, [1.0])
        @test_throws ArgumentError amplitude(s1, [1 + 0im])
        @test_throws ArgumentError amplitude(s1, 0; max_terms = true)
        @test_throws ArgumentError statevector(s1; max_nonzeros = true)
        @test amplitude(simulate([("H", 1), ("H", 2)]), [true, false]) ≈ 0.5 atol = 1e-12

        # Pair syntax and SizeUnknown filtered generators work cleanly
        s_pair = simulate(["H" => 1, :H => [2]], [:CZ => [1, 2]])
        @test expect(s_pair, :X => 1) ≈ 0.0 atol = 1e-12
        @test expect(s_pair, ["X" => 1, "Z" => 2]) ≈ 1.0 atol = 1e-12

        s_gen = simulate((("H", q) for q in 1:4 if isodd(q)); n = 4)
        @test s_gen.n == 4
        @test count_ones(s_gen.plus) == 2
        @test expect(s_gen, ("X", 1)) == 1.0
        @test expect(s_gen, ("Z", 2)) == 1.0

        # Invalid Pauli arguments fail fast with ArgumentError before building evaluator
        large_mid_h = simulate([("H", 1)], [("H", 1)]; n = 63)
        @test_throws ArgumentError expect(large_mid_h, [("BAD", 1)])
        @test_throws ArgumentError expect(large_mid_h, "Q" * "I"^62)

        # QASM integer overflow produces ArgumentError, not OverflowError
        @test_throws ArgumentError parse_qasm("qreg q[99999999999999999999999];")
        @test_throws ArgumentError parse_qasm("qreg q[2]; x q[99999999999999999999999];")
        @test_throws ArgumentError parse_qasm("qreg q[2]; barrier q[99999999999999999999999];")

        # Structural zeros dropped in BranchSumState statevector
        sv_hh = statevector(simulate([("H", 1)], [("H", 1)]))
        @test nnz(sv_hh) == 1
        @test sv_hh[1] ≈ 1.0 atol = 1e-12

        # Thread-safe lazy evaluator initialization under concurrent expect calls
        sim_t = simulate([("H", q) for q in 1:5],
                         [("CCZ", [1, 2, 3]), ("CZ", [3, 4]), ("T", 5), ("rT", 2)];
                         final_h = [1, 5])
        sim_b = simulate([("H", q) for q in 1:5],
                         [("CCZ", [1, 2, 3]), ("H", 2), ("CZ", [3, 4]), ("T", 5)];
                         final_h = [1, 5])
        paulis = ["XIIII", "IXIII", "IIXII", "IIIXI", "IIIIX", "XYZIZ", "ZZZII", "XXXXX"]
        for sim_par in (sim_t, sim_b)
            results = Vector{Float64}(undef, length(paulis))
            Threads.@threads for i in eachindex(paulis)
                results[i] = expect(sim_par, paulis[i])
            end
            for i in eachindex(paulis)
                @test results[i] == expect(sim_par, paulis[i])
            end
        end
    end
end
