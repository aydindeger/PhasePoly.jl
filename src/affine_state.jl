# Compact monomial-state representation.
#
# A parity is an affine GF(2) form `(mask, flip)`, representing
# `parity(mask & x) ⊻ flip`.  A simulator state stores:
# - `rows[q]`: the parity giving output bit q of the affine basis label.
# - `phase`: phase-polynomial terms in pi/8 units, so `sqrt(T)` is exact.
# - `gp`: a constant global phase in pi/16 units mod 32.  It is exact integer data,
#   invisible to every expectation (it cancels against its conjugate) and applied only
#   by `statevector`/`amplitude`.  It carries the i of Y = i·X·Z and the e^{-iθ/2} of
#   QASM `rz(θ)` (which is `p(θ)` up to that phase), so amplitudes match the standard
#   conventions.  The internal gate (:GP, [k]) adds k pi/16 units.

ebit(q) = big(1) << (q - 1)
parityb(v) = isodd(count_ones(v))
bitlist(mask, n) = [i for i in 1:n if (mask >> (i - 1)) & 1 == 1]
xorpar(p, r) = (mask = p.mask ⊻ r.mask, flip = p.flip ⊻ r.flip)
fullmask(n) = (big(1) << n) - 1

# Mask-type-generic helpers, used by the expectation kernel on either BigInt or `Bits`.
hasbit(x::Integer, q) = (x >> (q - 1)) & 1 == 1
ebit(::Type{BigInt}, q) = ebit(q)
fullmask(::Type{M}, n) where {M} = foldl(|, (ebit(M, q) for q in 1:n); init = zero(M))

# Fixed-width GF(2) mask: bit q lives in chunk (q - 1) >> 6 + 1.  The state keeps its
# masks as BigInt; `expect` converts them to `Bits{cld(n, 64)}` once per evaluator, so
# the per-call Gauss-sum path does no GMP allocation.  (Julia 1.12.1 counts every GMP
# limb malloc as a live byte but never credits the matching finalizer free, so
# per-call BigInt churn ratchets `gc_live_bytes`, stretches the GC interval, and the
# process heap grows across `expect` calls even though nothing is retained.)
struct Bits{K}
    c::NTuple{K,UInt64}
end

const _LIMB_BITS = 8 * sizeof(Base.GMP.Limb)

# Read the 64-bit chunks straight from the GMP limbs, as Base's `hash(::BigInt)` does.
function Bits{K}(x::BigInt) where {K}
    (!signbit(x) && ndigits(x, base = 2) <= 64K) ||
        throw(ArgumentError("mask $x does not fit in $(64K) bits"))
    per = 64 ÷ _LIMB_BITS
    GC.@preserve x Bits{K}(ntuple(Val(K)) do k
        w = UInt64(0)
        for j in 0:per - 1
            i = (k - 1) * per + j + 1
            i <= x.size && (w |= UInt64(unsafe_load(x.d, i)) << (j * _LIMB_BITS))
        end
        w
    end)
end

Base.zero(::Type{Bits{K}}) where {K} = Bits{K}(ntuple(_ -> UInt64(0), Val(K)))
Base.zero(::Bits{K}) where {K} = zero(Bits{K})
Base.:&(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> x.c[k] & y.c[k], Val(K)))
Base.:|(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> x.c[k] | y.c[k], Val(K)))
Base.xor(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> x.c[k] ⊻ y.c[k], Val(K)))
Base.iszero(x::Bits) = all(iszero, x.c)
Base.count_ones(x::Bits) = sum(count_ones, x.c)
Base.hash(x::Bits, h::UInt) = hash(x.c, h)

# Same order as the BigInt values, so sorted parity keys match the BigInt kernel.
function Base.isless(x::Bits{K}, y::Bits{K}) where {K}
    for k in K:-1:1
        x.c[k] == y.c[k] || return x.c[k] < y.c[k]
    end
    false
end

hasbit(x::Bits, q) = (x.c[(q - 1) >> 6 + 1] >> ((q - 1) & 63)) & 1 == 1
ebit(::Type{Bits{K}}, q) where {K} =
    Bits{K}(ntuple(k -> k == (q - 1) >> 6 + 1 ? UInt64(1) << ((q - 1) & 63) : UInt64(0), Val(K)))

function bitlist(x::Bits, n)
    out = Int[]
    for (k, w) in enumerate(x.c)
        while w != 0
            i = 64 * (k - 1) + trailing_zeros(w) + 1
            i <= n && push!(out, i)
            w &= w - 1
        end
    end
    out
end

newstate(n) = (
    n = n,
    rows = [(mask = ebit(q), flip = false) for q in 1:n],
    phase = NamedTuple[],
    gp = Ref(0),
)

flipx!(s, q) = (s.rows[q] = (mask = s.rows[q].mask, flip = !s.rows[q].flip))
cx!(s, ctl, tgt) = (s.rows[tgt] = xorpar(s.rows[tgt], s.rows[ctl]))
swap!(s, i, j) = ((s.rows[i], s.rows[j]) = (s.rows[j], s.rows[i]))
adddiag!(s, coeff, qs) = push!(s.phase, (coeff = mod(coeff, 16), pars = [s.rows[q] for q in qs]))

# Diagonal phases in pi/8 units mod 16:
# Z=pi, S=pi/2, T=pi/4, rT=sqrt(T)=pi/8.
const PHASE = Dict(
    :Z => 8,
    :S => 4,
    :Sdg => 12,
    :T => 2,
    :Tdg => 14,
    :rT => 1,
    :rTdg => 15,
    :CZ => 8,
    :CS => 4,
    :CSdg => 12,
    :CCZ => 8,
)

function apply!(s, g::Symbol, qs)
    if g === :X
        flipx!(s, qs[1])
    elseif g === :CX
        cx!(s, qs[1], qs[2])
    elseif g === :SWAP
        swap!(s, qs[1], qs[2])
    elseif g === :GP
        s.gp[] = mod(s.gp[] + qs[1], 32)
    elseif haskey(PHASE, g)
        adddiag!(s, PHASE[g], qs)
    else
        error("internal error: gate $g is not monomial and cannot be applied")
    end
    s
end

amat(s) = [s.rows[q].mask for q in 1:s.n]

function bvec(s)
    out = zero(s.rows[1].mask)
    for q in 1:s.n
        s.rows[q].flip && (out |= ebit(typeof(out), q))
    end
    out
end

function applyA(A, x)
    y = zero(x)
    for i in 1:length(A)
        parityb(A[i] & x) && (y |= ebit(typeof(x), i))
    end
    y
end

function ATc(A, c)
    n = length(A)
    out = zero(c)
    for j in 1:n
        bit = 0
        for i in 1:n
            if hasbit(A[i], j) && hasbit(c, i)
                bit ⊻= 1
            end
        end
        bit == 1 && (out |= ebit(typeof(c), j))
    end
    out
end

function invA(A)
    n = length(A)
    M = copy(A)
    I = [ebit(eltype(A), i) for i in 1:n]
    for col in 1:n
        piv = findfirst(r -> r >= col && hasbit(M[r], col), 1:n)
        piv === nothing && error("the circuit's affine map is not invertible")
        if piv != col
            M[col], M[piv] = M[piv], M[col]
            I[col], I[piv] = I[piv], I[col]
        end
        for r in 1:n
            if r != col && hasbit(M[r], col)
                M[r] ⊻= M[col]
                I[r] ⊻= I[col]
            end
        end
    end
    I
end
