```@meta
CurrentModule = PhasePoly
```

# Observables & Amplitudes

```@contents
Pages = ["observables.md"]
Depth = 3
```

`PhasePoly.jl` provides four query operations on a simulator state returned by
[`simulate`](@ref): [`expect`](@ref), [`single_qubit_expectations`](@ref),
[`amplitude`](@ref), and [`statevector`](@ref).

## Pauli Expectation Values (`expect`)

[`expect`](@ref) evaluates ``\langle \psi | P | \psi \rangle \in [-1, 1]`` for any tensor
product of Pauli operators ``P = \bigotimes_{q=1}^n P_q`` with ``P_q \in \{I, X, Y, Z\}``.
Three input formats are accepted:

1. **Full Pauli string** (length `sim.n`, case-insensitive, character `q` acts on qubit `q`):
   `expect(sim, "XIZY")`
2. **Single term** `(op, qubit)` with `String`, `Symbol`, or `Char`:
   `expect(sim, ("X", 1))`, `expect(sim, (:Y, 2))`, `expect(sim, ('Z', 3))`
3. **Sparse term list** (unlisted qubits act as `I`; empty list equals the identity):
   `expect(sim, [("X", 1), ("Z", 3)])`

Each qubit may appear at most once in a term list; duplicate qubits raise an `ArgumentError`.

```@example obs
using PhasePoly

psi = [("H", q) for q in 1:4]
circuit = [("CCZ", [1, 2, 3]), ("CZ", [2, 4]), ("T", 1), ("CS", [3, 4])]
sim = simulate(psi, circuit)

(
    X1       = expect(sim, ("X", 1)),
    X1Z3     = expect(sim, [("X", 1), ("Z", 3)]),
    full_str = expect(sim, "XIZI"),
    identity = expect(sim, Tuple{String,Int}[]),
)
```

### Evaluator Caching

For an [`AffinePhaseState`](@ref), the first call to [`expect`](@ref) or
[`single_qubit_expectations`](@ref) computes and caches the GF(2) pivot factorization of the
affine map ``A`` together with the split even / ``\sqrt{T}`` phase tables. Subsequent
expectation calls on the same `sim` reuse this cached evaluator with no repeated matrix
inversion. For level-4 phases, the surviving parities depend on the observable.
Both functions perform the [parity calculation](@ref parity-example) for each eligible
query using these cached tables.

For a [`BranchSumState`](@ref), the evaluator normally caches the sparse sum before
`final_h`. When the register or the union of branch supports exceeds its size limit, it
caches the affine factorization of the circuit with auxiliary qubits described
under [Hadamard Layers & Level-4 Phases](@ref).

For a [`ContractionState`](@ref), each query reuses the compiled phase polynomial
and solves the binary constraints for the requested Pauli. The surviving terms
determine the [elimination order and width](@ref contraction) for that query.
If you need just one single-qubit value, `expect` avoids computing the other
``3n-1`` values, some of which may exceed the width limit.

## Single-Qubit Expectations (`single_qubit_expectations`)

[`single_qubit_expectations`](@ref) computes ``\langle X_q \rangle``, ``\langle Y_q \rangle``,
and ``\langle Z_q \rangle`` for every qubit ``q \in 1:n``, returning a `NamedTuple`
`(X = Vector{Float64}, Y = Vector{Float64}, Z = Vector{Float64})`:

```@example obs
sq = single_qubit_expectations(sim)
for q in 1:sim.n
    println("q$q:  ⟨X⟩=$(round(sq.X[q]; digits=4))  ⟨Y⟩=$(round(sq.Y[q]; digits=4))  ⟨Z⟩=$(round(sq.Z[q]; digits=4))")
end
```

## Single Amplitudes (`amplitude`)

[`amplitude`](@ref) computes an individual computational-basis amplitude
``\langle w | \psi \rangle`` (including any `final_h` layer and exact global phase) without
materialising the full statevector. It works even for large registers (``n > 62``) where
[`statevector`](@ref) cannot construct an `Int`-indexed vector.

### Bit Ordering Conventions

Be careful with the distinction between integer labels and string/vector labels:

- **Integer `w`**: bit ``q - 1`` is qubit ``q`` (qubit 1 = least significant bit).
  For ``n = 3``, `w = 1` (`0b001`) means ``q_1 = 1, q_2 = 0, q_3 = 0``.
- **String or vector `w`** (length `sim.n`): entry `q` is qubit `q` (left-to-right).
  For ``n = 3``, `"100"` and `[1, 0, 0]` both mean ``q_1 = 1, q_2 = 0, q_3 = 0`` (integer `1`).

```@example amp
using PhasePoly

marker = simulate([("X", 1)]; n = 3)
(
    int_form = amplitude(marker, 1),
    str_form = amplitude(marker, "100"),
    vec_form = amplitude(marker, [1, 0, 0]),
)
```

### Cost and `max_terms` Guard

Output bits outside `final_h` impose binary linear constraints. Let ``r`` be
their rank. A feasible amplitude sums over ``2^k`` assignments.

| Representation | Free bits after imposing constraints |
|:---|:---|
| [`AffinePhaseState`](@ref) or each branch of [`BranchSumState`](@ref) | ``k=m-r`` |
| [`ContractionState`](@ref) | ``k=m+h-r`` |

Here ``m`` counts the plus bits from preparation and ``h`` counts internal
Hadamards. In a contraction state each internal Hadamard adds a free input
bit. Its auxiliary output is summed over, so even with an empty `final_h`
several assignments can contribute to one amplitude.

Within each branch, the possible phases occur in opposite pairs. `amplitude`
counts the two signs of each pair in integers before converting the sum to
`ComplexF64`. This avoids accumulating roundoff from many copies of the same phase.

By default, `amplitude` refuses to enumerate more than `max_terms = 1 << 24` terms per branch;
pass `amplitude(sim, w; max_terms = ...)` to override.

For example, two Hadamards on one qubit return it to ``|0\rangle``. In the
auxiliary representation there are four paths in total. Two paths reach each
data output. They add for ``|0\rangle`` and cancel for ``|1\rangle``.

```@example paths
using PhasePoly
sim = simulate([(:H, 1)], [(:H, 1)]; max_width=1)
@assert amplitude(sim, 0; max_terms=2) == 1
@assert amplitude(sim, 1; max_terms=2) == 0
statevector(sim; max_nonzeros=4)
```

## Sparse Statevector (`statevector`)

[`statevector`](@ref) materialises the simulated state as a `SparseVector{ComplexF64,Int}` of
length ``2^n`` (using the same LSB convention: 0-based index `i` has qubit `q` in bit `q - 1`,
stored at Julia 1-based position `i + 1`). `PhasePoly` re-exports `SparseVector`, `nnz`, and
`findnz` from `SparseArrays`.

After interference between branches or a trailing Hadamard layer, `nnz` counts
stored entries. Tiny residuals from floating-point cancellation can remain in
the vector even when the mathematical amplitude vanishes.

```@example sv
using PhasePoly

# Only 2 |+⟩ qubits inside a 24-qubit register -> only 4 stored nonzeros
bigsim = simulate([("H", 1), ("H", 2)], [("CZ", [1, 2]), ("X", 24)])
ψ = statevector(bigsim)
idx, vals = findnz(ψ)
(length = length(ψ), nonzeros = nnz(ψ), first_amp = vals[1])
```

### Size Guards

`statevector(sim; max_nonzeros = 1 << 24)` raises an error when:

- `sim.n >= Sys.WORD_SIZE - 1` (`n > 62` on 64-bit systems), because ``2^n`` overflows `Int`.
- For a [`ContractionState`](@ref), the ``2^{m+h}`` paths exceed `max_nonzeros`
  or the `Int` index range. PhasePoly checks this before merging paths with
  the same data output, even if the final vector has only one nonzero entry.
- A single branch has ``2^m > \text{max\_nonzeros}``, a mid-circuit-`H` branch sum exceeds
  `max_nonzeros`, or any qubit step of the sparse `final_h` Hadamard butterfly exceeds
  `max_nonzeros`.
