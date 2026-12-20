```@meta
CurrentModule = PhasePoly
```

# Hadamard Layers & Level-4 Phases

```@contents
Pages = ["hadamards.md"]
Depth = 3
```

Because Hadamard gates are non-monomial, where they appear in a circuit determines how
`PhasePoly.jl` handles them and what the computational cost is.

## The Three Places Hadamards Can Appear

### 1. Leading Preparation Layer (`psi`)

Any `H` gates at the start of `psi` select the ``m`` free variables prepared in ``|+\rangle``.
Repeated leading `H` gates on the same qubit cancel in pairs. Leading `H` gates never create
branches; they define the domain ``\{0, 1\}^m`` of the phase polynomial.

All `H` gates in `psi` must appear before any other non-identity gates.

### 2. Trailing Hadamard Layer (`final_h`)

Circuits of the IQP / Clifford-magic sandwich form

```math
|\psi\rangle = H_{\text{final}} \cdot U_{\text{monomial}} \cdot H_{\text{init}} |0\dots 0\rangle
```

are simulated by passing the trailing Hadamard qubits via the `final_h` keyword argument
(rather than listing those `H` gates in `circuit`):

```@example finalh
using PhasePoly

psi     = [("H", 1), ("H", 2), ("H", 3)]
circuit = [("CZ", [1, 2]), ("T", 1), ("CS", [2, 3]), ("S", 2)]
sim     = simulate(psi, circuit; final_h = [1, 2, 3])
```

- **Expectations**: `final_h` is folded directly into the measured Pauli by conjugation
  (``H X H = Z``, ``H Z H = X``, ``H Y H = -Y``) with **zero extra branches**. Note that
  swapping ``X \leftrightarrow Z`` on `final_h` qubits can change which ``\sqrt{T}`` parities
  survive when level-4 gates are present.
- **Amplitudes**. When `final_h` covers every qubit, `amplitude(sim, w)`
  sums over all free inputs. The example above has three free bits, giving
  eight terms. A [`ContractionState`](@ref) also includes auxiliary inputs.
- **Statevectors**: `statevector(sim)` applies `final_h` qubit-by-qubit using a sparse
  Hadamard butterfly, cancelling exact zeros at each step and enforcing `max_nonzeros`.

```@example finalh
(
    Z1Z2  = expect(sim, [("Z", 1), ("Z", 2)]),
    amp_5 = amplitude(sim, 0b101),
    sv_nnz = nnz(statevector(sim)),
)
```

!!! note "Distinct qubits in `final_h`"
    `final_h` specifies a single trailing layer of Hadamards, so duplicate qubit indices in
    `final_h` are rejected with an `ArgumentError`.

### 3. Mid-Circuit Hadamards (`circuit`)

PhasePoly counts every `H` in `circuit`, including one at the start of this
argument. Leading `H` gates in `psi` and gates in `final_h` are excluded.

| Internal Hadamards ``h`` | Default result of [`simulate`](@ref) |
|---|---|
| 0 | [`AffinePhaseState`](@ref) |
| 1–12 | [`BranchSumState`](@ref) with ``2^h`` branches |
| 13 or more | [`ContractionState`](@ref) with ``h`` auxiliary bits |

With one internal Hadamard, the identity ``H=(X+Z)/\sqrt{2}`` gives two branches.

```@example midh
using PhasePoly

psi     = [("H", 1)]
circuit = [("CX", [1, 2]), ("T", 2), ("H", 2), ("CZ", [1, 2])]
sim     = simulate(psi, circuit)
```

```@example midh
(
    branches = length(sim.branches),
    ZZ       = expect(sim, "ZZ"),
    amp_00   = amplitude(sim, 0),
)
```

For a [`BranchSumState`](@ref), `expect` and `single_qubit_expectations` normally cache
the sparse statevector before `final_h`, with a limit of ``2^{24}`` entries throughout
construction. The `max_nonzeros` keyword on `statevector` applies only to that call.
`amplitude` sums each branch independently.

When ``n>62`` on a 64-bit system or the branches together cover more than
``2^{24}`` distinct basis states before interference, expectations use a
monomial circuit with one fresh plus qubit per internal Hadamard.
For one such gate, apply CZ between the data and auxiliary qubits, then SWAP.
Projecting the auxiliary onto plus at readout gives the matrix element
``(-1)^{xy}/2=H_{yx}/\sqrt{2}`` from input bit ``x`` to output bit ``y``.
The success probability is therefore one half. Expanding the projector
``(I+X)/2`` and dividing by this probability gives the sum of the two Pauli
expectations with auxiliary operators `I` and `X`. For ``h`` internal Hadamards
the sum has ``2^h`` terms, each subject to the single-branch cost below.

The evaluator can check the combined support without enumerating it. Varying
the initial bits and auxiliary bits reaches every output string of every
branch. If the data rows of this affine map have binary rank ``r``, their
image contains ``2^r`` strings. For example, with 24 prepared plus qubits,
an internal Hadamard on a fresh qubit gives two disjoint supports of size
``2^{24}``. Their union has ``2^{25}`` strings. Acting on an existing plus
qubit gives two overlapping supports with just ``2^{24}`` distinct strings.
Interference can further reduce the final support.

## [Bounded-width contraction](@id contraction)

Consider a chain of 70 qubits. Prepare each qubit in ``|+\rangle``, apply
`rT` followed by `H` on every site, then apply `CZ` between neighbours.
The Hadamards are internal because the entangling layer follows them.
PhasePoly stores one auxiliary bit for each of the 70 gates and sums their
contributions jointly when you call `expect`.

```@example chain
using PhasePoly
n = 70
psi = [(:H, q) for q in 1:n]
body = vcat([(:rT, q) for q in 1:n], psi, [(:CZ, [q, q+1]) for q in 1:n-1])
sim = simulate(psi, body)
```

Before the `CZ` gates, each qubit has ``\langle Z\rangle=\cos(\pi/8)``
and ``\langle Y\rangle=-\sin(\pi/8)``. The `CZ` layer commutes with the
product of all ``Z`` operators. Conjugating ``Y_1`` back through the same
layer gives ``Y_1 Z_2``. The state before that layer is a product, so both
predictions follow from the single-qubit values.

```@example chain
all_z = expect(sim, "Z"^n)
y1 = expect(sim, (:Y, 1))
@assert all_z ≈ cospi(1/8)^n
@assert y1 ≈ -sinpi(1/8) * cospi(1/8)
(all_z=all_z, y1=y1)
```

### What sets the width?

For each Pauli, PhasePoly solves the binary equations matching the data
outputs of the bra and ket. The auxiliary outputs are free. Subtracting the
two phases cancels unchanged terms. Expanding each remaining XOR gives a
coefficient ``(-2)^{k-1}`` for a product of ``k`` bits. In units of
``\pi/8`` the coefficients are taken modulo 16, so only products of up to
four bits remain.

Each product gives a small table of phases. PhasePoly picks a bit with the
fewest remaining neighbours, multiplies the tables containing it and sums
over its two values. With ``w`` neighbours this step needs a table of
``2^{w+1}`` entries. Integer coefficients of the sixteenth roots of unity
keep cancellations exact until the final conversion.

For a small example, `CCZ` on three plus qubits assigns the sign
``(-1)^{x_1x_2x_3}``. The identity observable cancels that sign completely.
Flipping bit 1 with ``X_1`` leaves ``(-1)^{x_2x_3}``. Eliminating bit 2
requires keeping bit 3, so the width is one. The four assignments give
three plus signs and one minus sign, hence ``\langle X_1\rangle=1/2``.

```@example width
using PhasePoly
psi = [(:H, q) for q in 1:3]
body = [(:CCZ, [1, 2, 3])]
sim = simulate(psi, body; max_width=1)
identity_value = expect(sim, "III")
x1 = expect(sim, "XII")
@assert identity_value == 1 && x1 == 0.5
(identity=identity_value, x1=x1)
```

With `max_width=0` the identity still succeeds, while `expect(sim, "XII")`
raises a width error. PhasePoly checks the width at query time.

### Choosing limits

- Leave `max_h` and `max_width` unset for automatic selection. The automatic
  contraction limit is 16 neighbours. A single-branch query can also reach
  contraction through the [level-4 fallback](@ref parity-example).
- Set `max_width` to request contraction directly for any number of internal
  Hadamards. Increasing the limit by one doubles the largest allowed
  elimination table. The greedy order can exceed the limit even when a
  better order exists.
- Setting `max_h` alone keeps explicit branch expansion for internal Hadamards.
  Raising it can allocate ``2^h`` branches. With both keywords, `simulate`
  checks the `max_h` cap first and then selects contraction.
- Phase expansion has a separate 64 MiB estimated term budget. Increasing
  `max_width` leaves this budget unchanged. The tables and integer
  coefficients require additional memory.

Only Pauli expectations use contraction. For a lifted state, `max_nonzeros`
limits the number of paths before summing over auxiliary outputs, and
`max_terms` bounds the free assignments in an amplitude query.

## Level-4 Phases (`√T` Rung)

`PhasePoly.jl` supports all level-4 diagonal gates whose inclusion-exclusion expansion stays
on the ``\pi/8`` (`√T`) grid:

| Gate | Arity ``d`` | Full Angle | Single-Parity ``\sqrt{T}`` Terms (``2^d - 1``) |
|:-----|:-----------:|:----------:|:----------------------------------------------:|
| `rT`, `rTdg` | 1 | ``\pm \pi/8`` | 1 |
| `CT`, `CTdg` | 2 | ``\pm \pi/4`` | 3 |
| `CCS`, `CCSdg` | 3 | ``\pm \pi/2`` | 7 |
| `CCCZ` | 4 | ``\pi`` | 15 |

```@example lvl4
using PhasePoly

# √T|+⟩ = (|0⟩ + e^{iπ/8}|1⟩)/√2
srt = simulate([("H", 1)], [("rT", 1)])
(X = expect(srt, "X"), cos_pi8 = cospi(1 / 8), Y = expect(srt, "Y"), sin_pi8 = sinpi(1 / 8))
```

```@example lvl4
# CCCZ on |++++⟩
ccz4 = simulate([("H", q) for q in 1:4], [("CCCZ", [1, 2, 3, 4])])
@assert expect(ccz4, "XXXX") ≈ 3/4
(XXXX = expect(ccz4, "XXXX"), ZZZZ = expect(ccz4, "ZZZZ"))
```

The 15 terms in the table count the expansion of a single `CCCZ` before
aggregation. For `XXXX`, flipping all four bits changes only the eight parities
with odd support size. You can also check the result directly. The gate changes
the sign of `1111` alone, and `XXXX` exchanges that string with `0000`. Two of
the 16 strings therefore contribute a minus sign, giving ``(14-2)/16=3/4``.

### [How parity relations reduce the cost](@id parity-example)

For a single branch, `expect` and `single_qubit_expectations` use the same evaluator.
It combines phases on identical parities modulo ``2\pi``. For each Pauli, only the odd
multiples of ``\pi/8`` on parities flipped by that Pauli count towards ``t``. Pure
`I` and `Z` strings after `final_h` conjugation have ``t=0`` and cost ``O(nW)`` after
factorization, with ``W=\max(1,\lceil m/64\rceil)`` words per mask.

Consider three independent plus bits. Put a phase ``\theta=\pi/8`` on each bit and
on their XOR. Flipping all three bits flips all four parities. Their XOR vanishes,
so in the Fourier expansion only the empty selection and the
selection of all four parities survive averaging. Together they give
``\cos^4\theta+(-i\sin\theta)^4=3/4``.

Repeat this on 20 disjoint triples. The 80 surviving parities give 20 independent
relations. Each acts on its own four terms, so the evaluator multiplies 20 small sums.

```@example lvl4
prep = [(:H, q) for q in 1:60]
gates = [(:rT, [q]) for q in 1:60]
for j in 1:3:60
    # Compute the XOR on the last bit, apply the phase, then restore the bit.
    append!(gates, [(:CX, [j, j+2]), (:CX, [j+1, j+2]), (:rT, [j+2]),
                    (:CX, [j+1, j+2]), (:CX, [j, j+2])])
end
value = expect(simulate(prep, gates), "X"^60)
@assert isapprox(value, 0.75^20; rtol=1e-12)
(computed=value, predicted=0.75^20)
```

### Shared parities and explicit branching

For ``t\geq 8`` the evaluator first tries to fit the quadratic phase using
the surviving parity masks. It then solves a binary linear system to find
which products contribute to the expectation. If the phase contributes only
a sign, the evaluator skips the fit and budgets for ``m`` equations. When a
quadratic fit is needed, the estimate allows for ``m(m+1)/2`` equations.
The evaluator skips the solves if the estimated payload of the equation and
kernel masks exceeds 32 MiB. Total memory also includes solver temporaries.

When the binary method fails or exceeds its limits, a free bit appearing only
as a sign ``(-1)^{x_i}`` makes the expectation zero because the two values
of that bit cancel. Otherwise the evaluator looks for a
nonzero mask ``f`` such that every surviving mask ``u`` has a partner ``u\oplus f``.
The pairs need not be independent. For instance, the following 128 masks share
the last bit. If that bit is zero, every phase cancels. Otherwise each data
qubit acquires a T phase up to a constant, giving a factor ``1/\sqrt{2}`` per X.

```@example lvl4
prep = [(:H, q) for q in 1:65]
pairs = Tuple{Symbol,Vector{Int}}[]
for q in 1:64
    append!(pairs, [(:rT, [q]), (:CX, [65,q]), (:rTdg, [q]), (:CX, [65,q])])
end
value = expect(simulate(prep, pairs), "X"^64 * "I")
@assert isapprox(value, (1 + 2.0^-32) / 2; atol=1e-14)
value
```

The shared parity calculation uses four Gauss sums.
If no pairing exists, the evaluator uses ``2^t`` Gauss sums for ``t<20``
and [bounded-width contraction](@ref contraction) for larger sets.
Queries with ``t<8`` use the Gauss sums directly.

Separately, `simulate` checks raw gate counts before processing any observables.
The defaults are `max_cccz=4` and `max_ccs=8`. You can pass larger values
such as `max_cccz=6` when you have checked the expected query cost.
