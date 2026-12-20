```@meta
CurrentModule = PhasePoly
```

# Mathematical Foundations

```@contents
Pages = ["theory.md"]
Depth = 3
```

This page describes the mathematical representation and exact evaluation algorithms used inside
`PhasePoly.jl`.

## 1. Free-Variable Affine Phase-Polynomial Representation

Consider an ``n``-qubit circuit starting from ``|0\dots 0\rangle``, followed by a leading
Hadamard layer on ``m`` distinct qubits (the free variables ``x \in \{0, 1\}^m``) and a
sequence of affine basis permutations (`X`, `CX`, `SWAP`) and diagonal phase gates up to
level 4 of the Clifford hierarchy.

At every point during execution, the quantum state has the exact form

```math
|\phi\rangle = e^{i \frac{\pi}{16} g} \cdot 2^{-m/2} \sum_{x \in \{0,1\}^m}
    e^{i \varphi(x)} \, |A x \oplus b\rangle,
```

where:

- ``A \in \mathbb{F}_2^{n \times m}`` has full column rank ``m`` and ``b \in \mathbb{F}_2^n``,
  stored row-wise as `rows[q] = (mask, flip)` representing bit ``q`` of ``A x \oplus b`` as
  ``r_q(x) = \langle \text{mask}_q, x \rangle \oplus \text{flip}_q``.
- ``\varphi(x)`` is stored in **canonical single-parity (Fourier) form**:
  ```math
  \varphi(x) = \frac{\pi}{8} \sum_{\alpha \in \mathbb{F}_2^m \setminus \{0\}}
      c_\alpha \langle \alpha, x \rangle \pmod{2\pi}, \qquad c_\alpha \in \{0, \dots, 15\}.
  ```
  Only masks with nonzero coefficients are stored.
- ``g \in \mathbb{Z}_{32}`` tracks the exact global phase in ``\pi/16`` units.

Because ``x`` is restricted to the ``m`` free ``|+\rangle`` variables from the start, any
qubit whose current parity has ``\text{mask}_q = 0`` is deterministic (identically ``0`` or
``1``).

### Canonical Inclusion-Exclusion for Diagonal Phase Gates

Every supported ``d``-qubit diagonal phase gate ``C^{d-1} P(\theta)`` has angle
``\theta = 2^{d-1} u \cdot (\pi / 8)`` with integer ``u \in \mathbb{Z}_{16}``. Using the
exact Boolean inclusion-exclusion identity

```math
\prod_{j=1}^d r_j = 2^{-(d-1)} \sum_{\emptyset \neq S \subseteq \{1,\dots,d\}}
    (-1)^{|S|+1} \bigoplus_{j \in S} r_j,
```

the gate phase ``\theta \prod_{j=1}^d r_{q_j}(x)`` equals

```math
\frac{\pi}{8} \sum_{\emptyset \neq S \subseteq \{1,\dots,d\}}
    (-1)^{|S|+1} u \cdot \left(\bigoplus_{j \in S} r_{q_j}(x)\right).
```

Whenever a subset parity has ``\text{flip} = 1``, the identity
``c \cdot (1 - \langle \alpha, x \rangle) = c - c \langle \alpha, x \rangle`` folds the
constant ``2c`` (in ``\pi/16`` units) directly into ``g`` and adds ``-c \pmod{16}`` to
``c_\alpha``.

Furthermore:
- If any control qubit has ``r_q \equiv 0``, the gate is identically the identity.
- Each control qubit with ``r_q \equiv 1`` reduces the effective arity ``d \to d - 1`` and
  doubles ``u \to 2u`` (or adds ``2^{d} u`` to ``g`` if all controls are pinned to ``1``).
- Identical parity masks ``\alpha`` aggregate modulo ``16``, automatically cancelling
  redundant or opposing phase terms.

## 2. Pauli Expectation Reduction

Write any ``n``-qubit Pauli operator as ``P = i^{\#(a \wedge c)} X_a Z_c`` with
``a, c \in \mathbb{F}_2^n``. A trailing `final_h` layer on mask `fh` is absorbed first by
conjugation: ``H X H = Z``, ``H Z H = X``, ``H Y H = -Y``.

Evaluating ``\langle \phi | X_a Z_c | \phi \rangle`` gives

```math
\langle \phi | X_a Z_c | \phi \rangle
= 2^{-m} \sum_{x, y \in \{0,1\}^m} e^{i(\varphi(y) - \varphi(x))} (-1)^{\langle c, A y \oplus b \rangle}
    \langle A x \oplus b \mid A y \oplus b \oplus a \rangle.
```

The basis states overlap exactly when ``A(x \oplus y) = a``. Since ``A`` has full column
rank, the equation ``A a' = a`` has at most one solution. If none exists the expectation
vanishes. Otherwise only the pairs with ``x = y \oplus a'`` contribute.
Each mask occupies ``W=\max(1,\lceil m/64\rceil)`` machine words. Inverting the pivot
submatrix ``A_P`` once costs ``O(nmW)`` word operations. Each query then computes
``a' = A_P^{-1} a_P`` and checks the ``n - m`` non-pivot rows directly.

When feasible, setting ``u = A^\top c = \bigoplus_{q : c_q = 1} \text{mask}_q`` and
``b_c = \langle b, c \rangle`` yields

```math
\langle \phi | X_a Z_c | \phi \rangle
= (-1)^{b_c} \cdot 2^{-m} \sum_{y \in \{0,1\}^m}
    e^{i(\varphi(y) - \varphi(y \oplus a'))} (-1)^{\langle u, y \rangle}.
```

Two immediate simplifications follow:

1. **Pure ``Z``-type observables (``a' = 0``)**: ``\varphi(y) - \varphi(y) = 0``, so all
   phases cancel identically (even level-4 phases!) and the expectation equals
   ``(-1)^{b_c} \cdot \mathbf{1}[u = 0]``. Combining up to ``n`` row masks costs
   ``O(nW)`` word operations after the factorization.
2. **Phase difference of canonical parities**: Split each coefficient as
   ``c_\alpha = 2 e_\alpha + o_\alpha`` with ``e_\alpha \in \{0, \dots, 7\}`` (level-3 even
   part) and ``o_\alpha \in \{0, 1\}`` (level-4 ``\sqrt{T}`` part). For every parity
   ``\alpha``:
   - If ``\langle \alpha, a' \rangle = 0``, then ``\langle \alpha, y \oplus a' \rangle = \langle \alpha, y \rangle``
     and the term cancels completely.
   - If ``\langle \alpha, a' \rangle = 1``, then
     ``\langle \alpha, y \rangle - \langle \alpha, y \oplus a' \rangle = 2 \langle \alpha, y \rangle - 1``.

Thus each surviving even term contributes

```math
\frac{\pi}{4} e_\alpha (2 \langle \alpha, y \rangle - 1)
= \frac{\pi}{2} e_\alpha \langle \alpha, y \rangle - \frac{\pi}{4} e_\alpha,
```

which is already a linear parity over ``\mathbb{Z}_4`` (units of ``\pi/2``) plus a constant
offset ``-e_\alpha`` in ``\pi/4`` units.

## 3. Exact Iterative ``\mathbb{Z}_4`` Quadratic Gauss Sum

Using the ``\mathbb{Z}_4`` parity identity

```math
\bigoplus_{j \in S} y_j \equiv \sum_{j \in S} y_j + 2 \sum_{\substack{a < b \\ a, b \in S}} y_a y_b \pmod{4},
```

every level-3 Pauli expectation reduces to a normalized ``\mathbb{Z}_4`` quadratic Gauss sum

```math
\mathcal{G}(v, U, k_8)
= e^{i \frac{\pi}{4} k_8} \cdot 2^{-m} \sum_{y \in \{0,1\}^m}
    i^{\kappa + v^\top y + 2\sum_{a < b} U_{ab} y_a y_b},
```

where ``v \in \mathbb{Z}_4^m`` stores the linear coefficients. The constant ``\kappa``
starts at zero and collects constant terms modulo four during elimination.
The symmetric binary matrix ``U`` has zero diagonal and records each pair in both rows
so the solver can find the neighbours of either variable. The sum counts each pair once.

For example, take just one pair ``U_{12}=U_{21}=1`` with all other terms zero.
Its phase ``i^{2y_1y_2}`` changes sign only for ``y_1=y_2=1``, so the normalized
sum is ``(1+1+1-1)/4=1/2``. Counting the pair twice would erase that sign.

To eliminate ``y_k``, let ``P=\{j \neq k : U_{jk}=1\}`` be its neighbours and
``\ell_P(y)=\bigoplus_{j\in P}y_j`` their parity. There are two cases.

1. **Even ``v_k = 2h`` (``h \in \{0, 1\}``)**:
   ```math
   \frac{1}{2} \sum_{y_k \in \{0,1\}} i^{2 y_k (h + \sum_{j \in P} y_j)}
   = \mathbf{1}\!\left[\bigoplus_{j \in P} y_j = h\right].
   ```
   - If ``P = \emptyset``: the sum vanishes if ``h = 1``, or simply drops ``y_k`` if ``h = 0``.
   - If ``P \neq \emptyset``: pick a pivot ``p \in P``, let ``R = P \setminus \{p\}``, and
     substitute ``y_p = h \oplus \bigoplus_{j \in R} y_j`` into the remaining form. Both
     ``y_k`` and ``y_p`` are eliminated, contributing a factor of ``1/2 = 2^{-2/2}``, and the
     quadratic cross-term update ``Q R^\top + R Q^\top \pmod 2`` (where ``Q = U[p] \setminus \{k\}``)
     is performed by word-parallel bitmask XORs.

2. **Odd ``v_k \in \{1, 3\}``**:
   ```math
   \frac{1}{2} \sum_{y_k \in \{0,1\}} i^{y_k(v_k + 2 \ell_P(y))}
   = \frac{1 + i^{v_k}}{2} \, i^{(-v_k)\,\ell_P(y)}
   = 2^{-1/2} e^{\pm i \pi/4} \, i^{(-v_k)\,\ell_P(y)},
   ```
   eliminating ``y_k`` and adding ``(-v_k)\,\ell_P(y)`` to ``(v, U)``.

Consequently, every quadratic Gauss sum over ``\{0,1\}^m`` is **either identically ``0`` or
exactly ``2^{-r/2} e^{i (\pi/4) \phi}``** for integers ``r \ge 0`` and ``\phi \in \{0,\dots,7\}``.
Tracking ``(r, \phi)`` with integers avoids forming ``2^m`` during elimination.
The final conversion to `ComplexF64` can still round very small values to zero.

## 4. Level-4 phases

### [Summing over parity relations](@id parity-sum)

The input bits are uniform. A factor ``(-1)^{w^\top y}`` therefore averages to zero
unless ``w=0``. The evaluator uses this fact to select contributing products before
summing them.

Let the columns of the binary matrix ``B`` be the ``t`` surviving odd masks and
write ``b_j=\langle\alpha_j,y\rangle`` modulo two. Start with ``v,U,k_8`` from
Section 3, including the Pauli sign. First find a binary vector ``p`` satisfying

```math
B\operatorname{diag}(p)B^\top = U+\operatorname{diag}(v\bmod 2)
\quad\text{over }\mathbb F_2.
```

By the XOR identity in Section 3, a selected mask contributes one linear
coefficient to each bit in its support and a quadratic coefficient of two
to each pair. The off-diagonal equations match the quadratic part. The
diagonal equations ensure that ``v-Bp`` is even. Define the residual sign
mask ``r=(v-Bp)/2\bmod 2``, using ordinary integer arithmetic before reduction.
When ``U=0`` and every entry of ``v`` is even, ``p=0`` already solves the first
system. The evaluator takes ``r=v/2\bmod 2`` directly in this case.

Each selected factor ``i^{b_j}`` combines with the odd phase. With
``\theta_j=(1+2p_j)\pi/8``, the resulting identity is

```math
i^{p_j b_j}e^{i\pi(2b_j-1)/8}
= e^{i\pi p_j/4}
\left[\cos\theta_j-i\sin\theta_j(-1)^{b_j}\right].
```

Let ``z_j=1`` select the sine term. The remaining sign is
``(-1)^{(Bz+r)^\top y}``. Averaging gives the following expression for
the raw ``X_aZ_c`` expectation before restoring the Pauli convention for `Y`.

```math
e^{i\pi(k_8+\sum_j p_j)/4}
\sum_{z:\,Bz=r}\ \prod_{j=1}^t
\begin{cases}
\cos\theta_j & z_j=0,\\
-i\sin\theta_j & z_j=1.
\end{cases}
```

If the first system has no solution, the evaluator tries the shared parity calculation
below. If the first system is solved but ``Bz=r`` has no solution, the expectation
is zero. Otherwise the solutions are one offset plus combinations of a basis of
``\ker B``. Each basis vector toggles a group of factors whose parity masks XOR to zero.

The evaluator considers these vectors in increasing order of Hamming weight,
keeping disjoint supports and setting aside the overlapping vectors. For each
assignment of the ``g`` remaining choices, each disjoint group contributes the
sum of its two possible products. This takes ``O(t2^g)`` arithmetic operations
after the binary solves. The greedy grouping depends on the basis. It need
not minimize ``g``. The identity is exact and the implementation evaluates
products and sums in `ComplexF64`. See [the example](@ref parity-example) for
the selection heuristics and the limits on explicit enumeration.

### [Conditioning on a shared parity](@id shared-parity)

If the binary method cannot finish, try pairing the surviving masks. A partner
of the first mask determines a candidate nonzero XOR ``f``. Testing each candidate
against a hash set takes at most ``O(t^2)`` membership checks. For a valid pairing,
write ``b=\langle u,y\rangle`` and ``s=\langle f,y\rangle``. The two odd factors give

```math
e^{i\pi[b+(b\oplus s)-1]/4} =
\begin{cases}
e^{-i\pi/4} i^b & s=0,\\
1 & s=1.
\end{cases}
```

On either sector the remaining phase is quadratic over ``\mathbb Z_4``.
Let ``G_s`` average the sector's phase over **all** inputs, and ``G_s^f`` average
the same phase multiplied by ``(-1)^{\langle f,y\rangle}``. Projecting onto each
sector gives ``(G_0+G_0^f+G_1-G_1^f)/2``. The sign only changes the linear
coefficients by ``2f``, so all four terms use the same Gauss sum routine.
The result holds for any other quadratic phase and any dependencies among pairs.

### Explicit Gauss sum expansion

Each surviving odd parity ``\alpha_j`` (``j = 1, \dots, t``) contributes
``\frac{\pi}{8}(2\langle \alpha_j, y \rangle - 1) = \frac{\pi}{4}\langle \alpha_j, y \rangle - \frac{\pi}{8}``.
Expanding the ``\pi/4`` phase via the exact binary identity (with ``\zeta_8 = e^{i\pi/4}``)

```math
e^{i \frac{\pi}{4} b}
= \frac{1}{2} \sum_{z \in \{0,1\}} \bigl(1 + (-1)^z \zeta_8\bigr) (-1)^{z b}, \qquad b \in \{0,1\},
```

across all ``t`` surviving parities gives

```math
\prod_{j=1}^t e^{i \left(\frac{\pi}{4} \langle \alpha_j, y \rangle - \frac{\pi}{8}\right)}
= e^{-i \frac{\pi}{8} t} \, 2^{-t} \sum_{z \in \{0,1\}^t}
    \left(\prod_{j=1}^t \bigl(1 + (-1)^{z_j} \zeta_8\bigr)\right)
    i^{2 \left\langle \bigoplus_{j : z_j = 1} \alpha_j,\; y \right\rangle}.
```

Because the coefficient ``2`` is even, each branch ``z \in \{0,1\}^t`` shifts **only the
linear vector ``v``** (by ``+2 \pmod 4`` on the bits of ``\bigoplus_{z_j=1} \alpha_j``) and
leaves ``U`` unchanged. The parity of each entry of ``v`` also stays the same.
Thus the elimination in Section 3 chooses the same pivots in every nonzero
branch. All nonzero sums share the factor ``2^{-r/2}``. The evaluator combines
their weighted phases first and applies ``2^{-t-r/2}`` once, so small terms
can add up before the final floating-point rounding.

## 5. Single-Amplitude Subspace Reduction

For an output bitstring ``w \in \{0,1\}^n`` after a trailing Hadamard layer on `fh`,

```math
\langle w | H_{\text{fh}} | \phi \rangle
= e^{i \frac{\pi}{16} g} \, 2^{-(m + |\text{fh}|)/2}
  \sum_{\substack{x \in \{0,1\}^m \\ (A x \oplus b)_q = w_q \; \forall q \notin \text{fh}}}
  (-1)^{\langle w_{\text{fh}}, (A x \oplus b)_{\text{fh}} \rangle} \, e^{i \varphi(x)}.
```

The constraints on ``q \notin \text{fh}`` form a linear system over ``\mathbb{F}_2^m`` whose
solution set (when feasible) is an affine subspace ``x_0 \oplus \operatorname{span}(B)`` of
dimension ``k = m - \operatorname{rank}``. Meanwhile, the final-Hadamard sign simplifies to a
single linear parity ``\langle u_w, x \rangle \oplus f_w`` with
``u_w = \bigoplus_{q \in \text{fh},\, w_q = 1} \text{mask}_q`` and
``f_w = \bigoplus_{q \in \text{fh},\, w_q = 1} \text{flip}_q``. `amplitude` traverses the
``2^k`` elements of ``x_0 \oplus \operatorname{span}(B)`` in Gray-code order so each step
updates ``x`` with a single bitwise XOR.
