# Recipes for physical measures built on the PhasePoly API:
#   julia --project=. examples/8_physical_measures.jl
#
# Only simulate, amplitude, expect, single_qubit_expectations, and statevector
# below are PhasePoly APIs. All functions in this module are explanatory recipes.
# They describe a noiseless pure state; they do not perform measurement sampling.
module PhysicalMeasures

using PhasePoly
using LinearAlgebra
using Printf

const PAULIS = ('I', 'X', 'Y', 'Z')
const MATRICES = (
    ComplexF64[1 0; 0 1], ComplexF64[0 1; 1 0],
    ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1],
)

"""One outcome probability, with bit q-1 of w representing qubit q."""
probability(sim, w) = abs2(amplitude(sim, w))

# Exhaustive recipes are intentionally restricted to small systems. Even an
# explicit override must keep 4^k representable as a positive machine integer.
function check_small_size(k, max_qubits)
    0 <= k <= max_qubits || throw(ArgumentError("exhaustive recipe needs $k qubits; max_qubits=$max_qubits"))
    k < (Sys.WORD_SIZE - 1) / 2 || throw(ArgumentError("4^$k exceeds machine indexing"))
end

"""Marginal probability for specified computational bits on selected qubits.

`qubits[j]` has outcome `bits[j]`. The projector expansion evaluates 2^k
Z-type Pauli means and does not materialize a statevector. Defaults to k<=8.
"""
function marginal_probability(sim, qubits, bits; max_qubits::Integer = 8)
    k = length(qubits)
    check_small_size(k, max_qubits)
    all(q -> 1 <= q <= sim.n, qubits) || throw(ArgumentError("qubit out of range"))
    allunique(qubits) || throw(ArgumentError("qubits must be distinct"))
    length(bits) == k && all(b -> b in (0, 1), bits) || throw(ArgumentError("provide one binary outcome per qubit"))
    total = 0.0
    for mask in 0:((1 << k) - 1)
        selected = [j for j in 1:k if (mask >> (j - 1)) & 1 == 1]
        sign = isodd(sum(bits[j] for j in selected; init = 0)) ? -1 : 1
        total += sign * expect(sim, [("Z", qubits[j]) for j in selected])
    end
    total / (1 << k)
end

"""Shannon entropy in bits, with 0 log(0) interpreted as zero."""
entropy_bits(p) = -sum(x > 0 ? x * log2(x) : 0.0 for x in p)

"""Bloch-vector length, reduced-state purity, and entropy of every qubit.

The entropy is entanglement entropy between that qubit and the rest only when
the global state is pure (as for the unitary circuits simulated here).
"""
function local_measures(sim)
    sq = single_qubit_expectations(sim)
    map(1:sim.n) do q
        r2 = sq.X[q]^2 + sq.Y[q]^2 + sq.Z[q]^2
        @assert -1e-10 <= r2 <= 1 + 1e-10
        r = sqrt(clamp(r2, 0, 1))
        purity = (1 + r^2) / 2
        (bloch_length = r, purity = purity,
         entropy = entropy_bits(((1 + r) / 2, (1 - r) / 2)),
         linear_entropy = 1 - purity, renyi2_entropy = -log2(purity))
    end
end

"""Connected two-site Pauli correlator; the two sites must be distinct."""
function connected(sim, p, q, r, s)
    q != s || error("connected requires two distinct sites")
    expect(sim, [(p, q), (r, s)]) - expect(sim, (p, q)) * expect(sim, (r, s))
end

# P_a P_b = phase * P_c, retaining the i factors of noncommuting Paulis.
function pauli_product(a::AbstractString, b::AbstractString)
    length(a) == length(b) || error("Pauli lengths differ")
    result = Char[]
    phase = 1.0 + 0.0im
    for (x, y) in zip(a, b)
        x in PAULIS && y in PAULIS || error("invalid Pauli character")
        if x == 'I'
            push!(result, y)
        elseif y == 'I'
            push!(result, x)
        elseif x == y
            push!(result, 'I')
        else
            z = only(setdiff(['X', 'Y', 'Z'], [x, y]))
            phase *= (x, y) in (('X', 'Y'), ('Y', 'Z'), ('Z', 'X')) ? im : -im
            push!(result, z)
        end
    end
    phase, String(result)
end

"""Mean and variance of H = sum(c * P), for real c and full Pauli strings.

This direct recipe takes L expectation calls for the mean and L^2 for H^2.
It does not assume that the Hamiltonian terms commute.
"""
function energy_moments(sim, terms)
    energy = sum(c * expect(sim, p) for (c, p) in terms)
    second = 0.0 + 0.0im
    for (c, p) in terms, (d, q) in terms
        c isa Real && d isa Real || error("Hamiltonian coefficients must be real")
        phase, pq = pauli_product(p, q)
        second += c * d * phase * expect(sim, pq)
    end
    @assert abs(imag(second)) < 1e-10 * max(1, abs(second))
    variance = real(second) - energy^2
    @assert variance >= -1e-10 * max(1, abs(second))
    (energy = energy, variance = max(0.0, variance))
end

"""Reconstruct a k-qubit reduced density matrix from 4^k Pauli means.

The first entry of `qubits` is the least-significant matrix basis bit. For
example, [1, 3] orders basis states as |q3 q1> = |00>, |01>, |10>, |11>.
The recipe stores a dense 2^k by 2^k matrix, so use it only for small subsystems.
`max_qubits=8` guards exhaustive enumeration and may be explicitly overridden.
"""
function reduced_density_matrix(sim, qubits; max_qubits::Integer = 8)
    all(q -> 1 <= q <= sim.n, qubits) || error("subsystem qubit out of range")
    allunique(qubits) || error("subsystem qubits must be distinct")
    k = length(qubits)
    check_small_size(k, max_qubits)
    rho = zeros(ComplexF64, 1 << k, 1 << k)
    for label in 0:(4^k - 1)
        digits4 = [((label >> (2 * (j - 1))) & 3) + 1 for j in 1:k]
        ops = [(string(PAULIS[d]), q) for (d, q) in zip(digits4, qubits)]
        matrix = ones(ComplexF64, 1, 1)
        for d in digits4
            matrix = kron(MATRICES[d], matrix)
        end
        rho .+= expect(sim, ops) .* matrix ./ (1 << k)
    end
    Hermitian(rho)
end

"""Von Neumann entropy in bits of a small reconstructed density matrix."""
function von_neumann_entropy(rho)
    values = eigvals(Hermitian(rho))
    @assert minimum(values) >= -1e-10
    @assert isapprox(sum(values), 1; atol = 1e-10)
    entropy_bits(clamp.(values, 0, 1))
end

"""Pure-state stabilizer Renyi-2 entropy in bits (a small-system recipe).

M2 = -log2(2^-n * sum_P <P>^4), including the identity in all 4^n Paulis.
This is an exhaustive calculation, not an efficient native package routine.
The pure-state normalization is checked through 2^-n sum_P <P>^2 = 1.
This is not a mixed-state measure. `max_qubits=8` guards the exhaustive sum.
"""
function stabilizer_renyi2(sim; max_qubits::Integer = 8)
    check_small_size(sim.n, max_qubits)
    second, fourth = 0.0, 0.0
    for label in 0:(4^sim.n - 1)
        p = String([PAULIS[((label >> (2 * (q - 1))) & 3) + 1] for q in 1:sim.n])
        r = expect(sim, p)
        second += r^2
        fourth += r^4
    end
    isapprox(second / 2.0^sim.n, 1; atol = 1e-8, rtol = 1e-8) ||
        error("stabilizer Renyi-2 recipe requires a normalized pure state")
    -log2(fourth / 2.0^sim.n)
end

function run_examples()
    plus = simulate([("H", [1])], [])
    bell = simulate([("H", [1])], [("CX", [1, 2])])
    ghz = simulate([("H", [1])], [("CX", [1, 2]), ("CX", [1, 3])])
    magic = simulate([("H", [1])], [("T", [1])])
    ccz = simulate([("H", [q]) for q in 1:3], [("CCZ", [1, 2, 3])])

    println("All entropy values below use logarithm base 2 (bits).")
    println("state     <X1>       <Y1>       <Z1>       purity1    S(rho1)    M2         H_Z        IPR")
    for (name, sim) in (("plus", plus), ("Bell", bell), ("GHZ", ghz), ("T|+>", magic), ("CCZ", ccz))
        sq = single_qubit_expectations(sim)
        local1 = local_measures(sim)[1]
        _, amplitudes = findnz(statevector(sim))
        probabilities = abs2.(amplitudes)
        @printf("%-7s %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f %10.6f\n",
                name, sq.X[1], sq.Y[1], sq.Z[1], local1.purity, local1.entropy,
                stabilizer_renyi2(sim), entropy_bits(probabilities), sum(abs2, probabilities))
    end

    # Bitstring strings/vectors list qubits 1,2,... from left to right;
    # integer labels instead use qubit 1 as the least-significant bit.
    marker = simulate([("X", [1])], []; n = 3)
    @printf("\nX1|000>: p(\"100\") = %.3f, p([1,0,0]) = %.3f, p(1) = %.3f\n",
            probability(marker, "100"), probability(marker, [1, 0, 0]), probability(marker, 1))

    xx, yy, zz = expect(bell, "XX"), expect(bell, "YY"), expect(bell, "ZZ")
    println("\nBell state (|00> + |11>)/sqrt(2):")
    @printf("  p(00) = %.3f, p(11) = %.3f, p(01) = %.3f\n",
            probability(bell, 0), probability(bell, 3), probability(bell, 1))
    @printf("  marginals: p(q1=0) = %.3f, p(q1=1, q2=1) = %.3f\n",
            marginal_probability(bell, [1], [0]), marginal_probability(bell, [2, 1], [1, 1]))
    @printf("  <XX> = %.3f, <YY> = %.3f, <ZZ> = %.3f, connected Czz = %.3f\n",
            xx, yy, zz, connected(bell, "Z", 1, "Z", 2))
    # H = -X1 X2 - Z1 Z2 has the Bell state as a ground state.
    moments = energy_moments(bell, [(-1.0, "XX"), (-1.0, "ZZ")])
    @printf("  H = -XX - ZZ: E = %.3f, Var(H) = %.3f\n", moments.energy, moments.variance)
    rho1 = reduced_density_matrix(bell, [1])
    @printf("  rho1: Tr(rho1^2) = %.3f, S(rho1) = %.3f\n", real(tr(rho1 * rho1)), von_neumann_entropy(rho1))
    # Fidelity with a known target, from the statevector or from three Pauli means.
    target_bell = ComplexF64[1, 0, 0, 1] / sqrt(2)
    @printf("  fidelity with the target: %.3f (statevector), %.3f (Bell projector)\n",
            abs2(dot(target_bell, statevector(bell))), (1 + xx - yy + zz) / 4)

    # Noncommuting terms: (X + Z)^2 = 2I.
    moments = energy_moments(plus, [(1.0, "X"), (1.0, "Z")])
    @printf("\n|+>, H = X + Z: E = %.3f, Var(H) = %.3f\n", moments.energy, moments.variance)

    # The two-site mutual information is S(1) + S(3) - S(1,3).
    s13 = von_neumann_entropy(reduced_density_matrix(ghz, [1, 3]))
    loc = local_measures(ghz)
    @printf("GHZ: S(rho13) = %.3f, I(1:3) = %.3f bits\n", s13, loc[1].entropy + loc[3].entropy - s13)

    # Scalable application: a CCZ star couples one central qubit to r
    # disjoint leaf pairs. Each pair halves the central X coherence.
    # Only three central Pauli queries are used, including at n=65 where
    # the package cannot represent an explicit statevector basis index.
    println("\nCCZ star: central-qubit quantities from three Pauli queries.")
    println(" r   n       <X1>          purity1      S(rho1)")
    for r in (1, 2, 4, 8, 32)
        n = 2r + 1
        star = simulate([("H", [q]) for q in 1:n],
                        [("CCZ", [1, 2j, 2j + 1]) for j in 1:r])
        x = expect(star, ("X", 1))
        y = expect(star, ("Y", 1))
        z = expect(star, ("Z", 1))
        bloch_length = sqrt(x^2 + y^2 + z^2)
        purity = (1 + bloch_length^2) / 2
        entropy = entropy_bits(((1 + bloch_length) / 2, (1 - bloch_length) / 2))
        @printf("%2d  %2d   %12.6e   %12.9f   %12.9f\n", r, n, x, purity, entropy)
    end
end

end # module PhysicalMeasures

if abspath(PROGRAM_FILE) == @__FILE__
    PhysicalMeasures.run_examples()
end
