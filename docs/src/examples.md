```@meta
CurrentModule = PhasePoly
```

# Examples

```@contents
Pages = ["examples.md"]
Depth = 3
```

Runnable versions of all examples are located in the [`examples/`](https://github.com/aydindeger/PhasePoly.jl/tree/main/examples)
directory of the repository (`julia --project=. examples/<file>.jl`). Below are curated
highlights executed directly during the documentation build.

## 1. Bell State, Entanglement & Physical Measures

Single-qubit reduced density matrices, Bloch lengths, purities, and entanglement entropies
follow immediately from [`single_qubit_expectations`](@ref) and [`expect`](@ref):

```@example ex_measures
using PhasePoly, Printf

entropy_bits(p) = -sum(x > 0 ? x * log2(x) : 0.0 for x in p)

function qubit1_measures(sim)
    sq = single_qubit_expectations(sim)
    r = sqrt(clamp(sq.X[1]^2 + sq.Y[1]^2 + sq.Z[1]^2, 0.0, 1.0))
    purity = (1 + r^2) / 2
    S = entropy_bits(((1 + r) / 2, (1 - r) / 2))
    return (X = sq.X[1], Y = sq.Y[1], Z = sq.Z[1], purity = purity, entropy = S)
end

states = [
    ("|+⟩",   simulate([("H", 1)])),
    ("Bell",  simulate([("H", 1)], [("CX", [1, 2])])),
    ("GHZ",   simulate([("H", 1)], [("CX", [1, 2]), ("CX", [1, 3])])),
    ("T|+⟩",  simulate([("H", 1)], [("T", 1)])),
    ("CCZ",   simulate([("H", q) for q in 1:3], [("CCZ", [1, 2, 3])])),
]

println("state    ⟨X₁⟩      ⟨Y₁⟩      ⟨Z₁⟩     purity   S(ρ₁) [bits]")
for (name, s) in states
    m = qubit1_measures(s)
    @printf("%-6s % .5f  % .5f  % .5f  %.5f   %.5f\n",
            name, m.X, m.Y, m.Z, m.purity, m.entropy)
end
```

## 2. Scaling Beyond Statevectors: A 65-Qubit CCZ Star

Consider a hypergraph "CCZ star" coupling one central qubit (`q = 1`) to ``r`` disjoint leaf
pairs ``(2j, 2j + 1)`` via `CCZ` gates on ``n = 2r + 1`` qubits. Each leaf pair halves the
central ``\langle X_1 \rangle`` coherence, giving ``\langle X_1 \rangle = 2^{-r}``.

At ``r = 32`` (``n = 65`` qubits), a dense statevector has ``2^{65} \approx 3.7 \times 10^{19}``
amplitudes and cannot even be indexed by a 64-bit `Int`, yet `PhasePoly.jl` evaluates the
exact central-qubit observables in milliseconds:

```@example ex_star
using PhasePoly, Printf

entropy_bits(p) = -sum(x > 0 ? x * log2(x) : 0.0 for x in p)

println(" r   n       ⟨X₁⟩          purity₁       S(ρ₁) [bits]")
for r in (1, 2, 4, 8, 32)
    n = 2r + 1
    star = simulate([("H", q) for q in 1:n],
                    [("CCZ", [1, 2j, 2j + 1]) for j in 1:r])
    x = expect(star, ("X", 1))
    y = expect(star, ("Y", 1))
    z = expect(star, ("Z", 1))
    bloch = sqrt(x^2 + y^2 + z^2)
    purity = (1 + bloch^2) / 2
    S = entropy_bits(((1 + bloch) / 2, (1 - bloch) / 2))
    @printf("%2d  %2d   %12.6e   %12.9f   %12.9f\n", r, n, x, purity, S)
end
```

## 3. Code-Compiled Logical `CCZ` on the `[[8,3,2]]` Cube Code

In the 8-qubit ``[[8,3,2]]`` cube code (see `examples/9_code_compiled_reference.jl` and
Deger et al., [arXiv:2607.08396](https://arxiv.org/abs/2607.08396)), eight transversal onsite
`T`/`Tdg` gates implement a logical `CCZ` across the three encoded logical qubits:

```@example ex_cube
using PhasePoly, Printf

function cube_preparation()
    gates = Tuple{String,Vector{Int}}[("H", [q]) for q in (1, 2, 3, 5)]
    for (control, targets) in ((2, (4, 6, 8)), (3, (4, 7, 8)), (5, (6, 7, 8)))
        append!(gates, [("CX", [control, target]) for target in targets])
    end
    append!(gates, [("CX", [1, target]) for target in 2:8])
    return gates
end

transversal_t() = [(q in (1, 4, 6, 7) ? "T" : "Tdg", [q]) for q in 1:8]

physical = simulate(cube_preparation(), transversal_t(); n = 8)

for stab in ("XXXXXXXX", "ZZZZIIII", "IIIIZZZZ", "ZZIIZZII", "ZIZIZIZI")
    @printf("⟨%s⟩ = % .6f\n", stab, expect(physical, stab))
end
# Logical X₁ representative is X₁X₂X₃X₄; matches logical CCZ|+++⟩ ⟨X₁⟩ = 0.5
@printf("Logical ⟨X̄₁⟩ = ⟨XXXXIIII⟩ = % .6f\n", expect(physical, "XXXXIIII"))
```

## 4. Pauli Expectations on a Random Monomial Circuit

```@example ex_random
using PhasePoly, Random

rng = MersenneTwister(2026)
n = 20
gateset = [(:X, 1), (:Z, 1), (:S, 1), (:T, 1), (:rT, 1),
           (:CX, 2), (:SWAP, 2), (:CZ, 2), (:CS, 2), (:CT, 2), (:CCZ, 3)]
psi = [("H", q) for q in 1:n]
circuit = [(g, randperm(rng, n)[1:a]) for _ in 1:40 for (g, a) in (rand(rng, gateset),)]

sim = simulate(psi, circuit)
sq = single_qubit_expectations(sim)
(state = sim, mean_abs_X = round(sum(abs, sq.X) / n; digits = 4), X1Z3Y5 = expect(sim, [("X", 1), ("Z", 3), ("Y", 5)]))
```

## Repository Example Scripts

| Script | Topic |
|:-------|:------|
| `examples/1_statevector.jl` | Materialising sparse statevectors and inspecting nonzeros |
| `examples/2_expectations.jl` | Single-qubit, single-term, list, and full-string Pauli expectations |
| `examples/3_input_states.jl` | Preparing `\|0⟩`, `\|1⟩`, `\|±⟩`, `\|±i⟩`, `T\|+⟩`, `√T\|+⟩`, and hypergraph inputs |
| `examples/4_root_t.jl` | Level-4 phases, Bell-pair correlators and 80 odd terms on disjoint triples |
| `examples/5_load_qasm.jl` | Loading and parsing OpenQASM 2.0 files and strings |
| `examples/6_random_circuit.jl` | Random monomial circuits on `\|+…+⟩` and Pauli expectations |
| `examples/7_final_hadamard.jl` | Trailing `H · D · H` layer via `final_h` and individual amplitudes |
| `examples/8_physical_measures.jl` | Probabilities, correlators, reduced density matrices, entropies, magic, and 65-qubit CCZ star |
| `examples/9_code_compiled_reference.jl` | `[[8,3,2]]` cube-code logical `CCZ` and signed logical Pauli DFE table |
