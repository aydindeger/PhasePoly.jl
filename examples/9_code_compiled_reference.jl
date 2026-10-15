# A code-compiled ideal reference and its logical DFE coefficients.
# Run: julia --project=. examples/9_code_compiled_reference.jl
# Source: Deger et al., arXiv:2607.08396v1, Secs. IV.4.2 and X.
# https://arxiv.org/html/2607.08396v1#S4.SS4.SSS2
#
# This small [[8,3,2]] example uses native PhasePoly Pauli queries. The encoder,
# logical-Pauli map, and exhaustive DFE table below are example-level recipes.
# There is no hardware connection, measurement sampler, MPS backend, or native
# noise-channel simulation here. The final noise example is deterministic algebra.
module CodeCompiledReference

using PhasePoly
using LinearAlgebra
using Printf

const PAULIS = ('I', 'X', 'Y', 'Z')
const X_SUPPORTS = ((1, 2, 3, 4), (1, 2, 5, 6), (1, 3, 5, 7))
const Z_SUPPORTS = ((1, 5), (1, 3), (1, 2))
const STABILIZERS = ("XXXXXXXX", "ZZZZIIII", "IIIIZZZZ", "ZZIIZZII", "ZIZIZIZI")

"""CNOT portion of the cube encoder; seeds (u,x3,x2,x1) occupy (1,2,3,5)."""
function cube_encoder()
    gates = Tuple{String,Vector{Int}}[]
    for (control, targets) in ((2, (4, 6, 8)), (3, (4, 7, 8)), (5, (6, 7, 8)))
        append!(gates, [("CX", [control, target]) for target in targets])
    end
    append!(gates, [("CX", [1, target]) for target in 2:8])
    gates
end

"""Prepare the encoded three-logical-qubit plus state from eight zero qubits."""
cube_preparation() = vcat([("H", [q]) for q in (1, 2, 3, 5)], cube_encoder())

"""Onsite phase pattern implementing logical CCZ on the cube codespace."""
transversal_t() = [(q in (1, 4, 6, 7) ? "T" : "Tdg", [q]) for q in 1:8]

# Explicit local multiplication table, independent of PhasePoly internals.
const NONTRIVIAL_PRODUCTS = Dict(
    ('X', 'Y') => (im, 'Z'), ('Y', 'X') => (-im, 'Z'),
    ('Y', 'Z') => (im, 'X'), ('Z', 'Y') => (-im, 'X'),
    ('Z', 'X') => (im, 'Y'), ('X', 'Z') => (-im, 'Y'),
)

function multiply_paulis(a, b)
    length(a) == length(b) || throw(ArgumentError("Pauli lengths differ"))
    phase, chars = 1 + 0im, Char[]
    for (x, y) in zip(a, b)
        if x == 'I'
            push!(chars, y)
        elseif y == 'I'
            push!(chars, x)
        elseif x == y
            push!(chars, 'I')
        else
            local_phase, char = NONTRIVIAL_PRODUCTS[(x, y)]
            phase *= local_phase
            push!(chars, char)
        end
    end
    phase, String(chars)
end

"""Return (sign, pauli) with encoded logical P = sign * physical Pauli.

The input is a three-character logical Pauli string in qubit order 1,2,3.
Logical Y is i*Xbar*Zbar. Products across overlapping physical supports must
retain their phases; merely combining supports loses signs for mixed strings.
The chosen representatives use the three cube faces incident on vertex 1.
"""
function encoded_pauli(logical::AbstractString)
    length(logical) == 3 && all(p -> p in PAULIS, logical) ||
        throw(ArgumentError("provide three characters from I,X,Y,Z"))
    phase, physical = 1 + 0im, "IIIIIIII"
    for (j, p) in enumerate(logical)
        if p in ('X', 'Y')
            factor = String([q in X_SUPPORTS[j] ? 'X' : 'I' for q in 1:8])
            local_phase, physical = multiply_paulis(physical, factor)
            phase *= local_phase
        end
        if p in ('Z', 'Y')
            factor = String([q in Z_SUPPORTS[j] ? 'Z' : 'I' for q in 1:8])
            local_phase, physical = multiply_paulis(physical, factor)
            phase *= local_phase
        end
        p == 'Y' && (phase *= im)
    end
    @assert imag(phase) == 0 && abs(real(phase)) == 1
    (sign = Int(real(phase)), pauli = physical)
end

"""All 4^3 logical ideal Pauli coefficients and DFE relevance weights.

For each logical Q, r_Q = sign * expect(physical,P) and w_Q = r_Q^2/8.
This exhaustive three-qubit table demonstrates the reference-value interface;
it is not an efficient sampler for a large code family.
"""
function ideal_dfe_table(physical)
    rows = NamedTuple[]
    for label in 0:63
        logical = String([PAULIS[((label >> (2 * (j - 1))) & 3) + 1] for j in 1:3])
        encoded = encoded_pauli(logical)
        r = encoded.sign * expect(physical, encoded.pauli)
        push!(rows, (logical = logical, physical = encoded.pauli,
                     sign = encoded.sign, ideal = r, weight = r^2 / 8))
    end
    rows
end

# The codeword isometry below writes out the encoded basis states explicitly.
# Integer basis labels use bit q-1 for qubit q, as in PhasePoly statevectors.
function cube_word(x, u)
    x1, x2, x3 = x
    (u, u ⊻ x3, u ⊻ x2, u ⊻ x2 ⊻ x3,
     u ⊻ x1, u ⊻ x1 ⊻ x3, u ⊻ x1 ⊻ x2, u ⊻ x1 ⊻ x2 ⊻ x3)
end
basis_index(bits) = 1 + sum(Int(b) << (q - 1) for (q, b) in enumerate(bits))

function cube_isometry()
    encoder = zeros(ComplexF64, 256, 8)
    for w in 0:7, u in 0:1
        x = [(w >> (j - 1)) & 1 for j in 1:3]
        encoder[basis_index(cube_word(x, u)), w + 1] = inv(sqrt(2))
    end
    encoder
end

function run_example()
    physical = simulate(cube_preparation(), transversal_t(); n = 8)
    logical = simulate([("H", [q]) for q in 1:3], [("CCZ", [1, 2, 3])])
    table = ideal_dfe_table(physical)

    # Encoding the logical CCZ|+++> state reproduces the physical state that
    # eight onsite T/Tdg gates prepare on the encoded |+++>.
    encoded = cube_isometry() * Vector(statevector(logical))
    println("Cube code: eight onsite T/Tdg gates implement logical CCZ.")
    @printf("  |<encoded CCZ|+++> | physical state>| = %.6f\n",
            abs(dot(encoded, Vector(statevector(physical)))))
    for stabilizer in STABILIZERS
        @printf("  <%s> = % .6f\n", stabilizer, expect(physical, stabilizer))
    end

    println("\n logical  sign  physical Pauli    ideal r_Q    weight r_Q^2/8")
    for p in ("III", "XII", "YYZ", "YYY")
        row = only(row for row in table if row.logical == p)
        @printf(" %-7s %+2d    %-8s        % .6f       %.6f\n",
                row.logical, row.sign, row.physical, row.ideal, row.weight)
    end
    nonidentity = [row.weight for row in table if row.logical != "III" && abs(row.ideal) > 1e-10]
    lo, hi = extrema(nonidentity)
    @printf("DFE weights: identity %.5f; %d nonidentity weights in [%.5f, %.5f]; %d zero; total %.6f.\n",
            only(row.weight for row in table if row.logical == "III"), length(nonidentity), lo, hi,
            length(table) - 1 - length(nonidentity), sum(row.weight for row in table))

    # Synthetic logical depolarization is applied to coefficients outside
    # PhasePoly: s_I=1, s_Q=(1-p)r_Q for Q!=I, and F=(1/8)sum_Q r_Q s_Q.
    println("Synthetic logical depolarization:")
    for p in (0.0, 0.2, 1.0)
        s = [row.logical == "III" ? 1.0 : (1 - p) * row.ideal for row in table]
        fidelity = sum(row.ideal * value for (row, value) in zip(table, s)) / 8
        @printf("  p = %.1f: F = %.6f\n", p, fidelity)
    end
    println("This is an exhaustive ideal-reference table, not sampled hardware DFE.")
    (physical = physical, logical = logical, table = table)
end

end # module CodeCompiledReference

if abspath(PROGRAM_FILE) == @__FILE__
    CodeCompiledReference.run_example()
end
