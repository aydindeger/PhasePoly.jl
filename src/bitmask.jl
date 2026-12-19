# Fixed-width GF(2) bitmask types for zero-GMP bitwise linear algebra.
#
# Bit `q` (1-based) lives in word `(q - 1) >> 6 + 1` at offset `(q - 1) & 63`.
# For up to 2048 bits (`K <= 32` 64-bit words) we use stack-allocated `Bits{K}`
# backed by an `NTuple{K,UInt64}`; beyond that we fall back to `BitWords{K}`
# backed by a `Vector{UInt64}` so compile times stay O(1) while avoiding GMP
# (`BigInt`) allocations in hot loops.

const _MAX_TUPLE_WORDS = 32

struct Bits{K}
    c::NTuple{K,UInt64}
end

struct BitWords{K}
    c::Vector{UInt64}
end

"""Choose the compact fixed-width mask type capable of holding `m` bits."""
@inline function mask_type(m::Integer)
    k = max(1, cld(Int(m), 64))
    return k <= _MAX_TUPLE_WORDS ? Bits{k} : BitWords{k}
end

@inline function _chunk_bit(q::Int)
    return ((q - 1) >> 6) + 1, UInt64(1) << ((q - 1) & 63)
end

# ---------------------------------------------------------------------
#  Bits{K} (stack-allocated NTuple{K,UInt64})
# ---------------------------------------------------------------------

Base.zero(::Type{Bits{K}}) where {K} = Bits{K}(ntuple(_ -> UInt64(0), Val(K)))
Base.zero(::Bits{K}) where {K} = zero(Bits{K})
Base.:&(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] & y.c[k]), Val(K)))
Base.:|(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] | y.c[k]), Val(K)))
Base.xor(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] ⊻ y.c[k]), Val(K)))
Base.iszero(x::Bits) = all(iszero, x.c)
Base.count_ones(x::Bits) = sum(count_ones, x.c)
Base.hash(x::Bits, h::UInt) = hash(x.c, h)

function Base.isless(x::Bits{K}, y::Bits{K}) where {K}
    for k in K:-1:1
        xk = @inbounds x.c[k]
        yk = @inbounds y.c[k]
        xk == yk || return xk < yk
    end
    return false
end

@inline function ebit(::Type{Bits{K}}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return Bits{K}(ntuple(k -> k == w ? b : UInt64(0), Val(K)))
end

@inline function hasbit(x::Bits{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return (@inbounds x.c[w] & b) != 0
end

@inline function setbit(x::Bits{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return Bits{K}(ntuple(k -> k == w ? (@inbounds(x.c[k]) | b) : @inbounds(x.c[k]), Val(K)))
end

@inline function clearbit(x::Bits{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return Bits{K}(ntuple(k -> k == w ? (@inbounds(x.c[k]) & ~b) : @inbounds(x.c[k]), Val(K)))
end

@inline function togglebit(x::Bits{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return Bits{K}(ntuple(k -> k == w ? (@inbounds(x.c[k]) ⊻ b) : @inbounds(x.c[k]), Val(K)))
end

@inline function parityb(x::Bits{K}) where {K}
    acc = UInt64(0)
    @inbounds for k in 1:K
        acc ⊻= x.c[k]
    end
    return isodd(count_ones(acc))
end

@inline function parity_and(x::Bits{K}, y::Bits{K}) where {K}
    acc = UInt64(0)
    @inbounds for k in 1:K
        acc ⊻= x.c[k] & y.c[k]
    end
    return isodd(count_ones(acc))
end

@inline function firstbit(x::Bits{K}) where {K}
    @inbounds for k in 1:K
        w = x.c[k]
        w != 0 && return 64 * (k - 1) + trailing_zeros(w) + 1
    end
    return 0
end

@inline function for_each_bit(f, x::Bits{K}) where {K}
    @inbounds for k in 1:K
        w = x.c[k]
        base = 64 * (k - 1) + 1
        while w != 0
            f(base + trailing_zeros(w))
            w &= w - 1
        end
    end
    return nothing
end

# ---------------------------------------------------------------------
#  BitWords{K} (heap-allocated Vector{UInt64} for wide registers, m > 2048)
# ---------------------------------------------------------------------

Base.zero(::Type{BitWords{K}}) where {K} = BitWords{K}(zeros(UInt64, K))
Base.zero(::BitWords{K}) where {K} = zero(BitWords{K})
Base.:(==)(x::BitWords{K}, y::BitWords{K}) where {K} = x.c == y.c
Base.hash(x::BitWords, h::UInt) = hash(x.c, h)
Base.iszero(x::BitWords) = all(iszero, x.c)
Base.count_ones(x::BitWords) = sum(count_ones, x.c)

function Base.isless(x::BitWords{K}, y::BitWords{K}) where {K}
    @inbounds for k in K:-1:1
        x.c[k] == y.c[k] || return x.c[k] < y.c[k]
    end
    return false
end

function Base.:&(x::BitWords{K}, y::BitWords{K}) where {K}
    out = Vector{UInt64}(undef, K)
    @inbounds for k in 1:K
        out[k] = x.c[k] & y.c[k]
    end
    return BitWords{K}(out)
end

function Base.:|(x::BitWords{K}, y::BitWords{K}) where {K}
    out = Vector{UInt64}(undef, K)
    @inbounds for k in 1:K
        out[k] = x.c[k] | y.c[k]
    end
    return BitWords{K}(out)
end

function Base.xor(x::BitWords{K}, y::BitWords{K}) where {K}
    out = Vector{UInt64}(undef, K)
    @inbounds for k in 1:K
        out[k] = x.c[k] ⊻ y.c[k]
    end
    return BitWords{K}(out)
end

function ebit(::Type{BitWords{K}}, q::Int) where {K}
    w, b = _chunk_bit(q)
    out = zeros(UInt64, K)
    @inbounds out[w] = b
    return BitWords{K}(out)
end

@inline function hasbit(x::BitWords{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return (@inbounds x.c[w] & b) != 0
end

function setbit(x::BitWords{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    out = copy(x.c)
    @inbounds out[w] |= b
    return BitWords{K}(out)
end

function clearbit(x::BitWords{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    out = copy(x.c)
    @inbounds out[w] &= ~b
    return BitWords{K}(out)
end

function togglebit(x::BitWords{K}, q::Int) where {K}
    w, b = _chunk_bit(q)
    out = copy(x.c)
    @inbounds out[w] ⊻= b
    return BitWords{K}(out)
end

function parityb(x::BitWords{K}) where {K}
    acc = UInt64(0)
    @inbounds for k in 1:K
        acc ⊻= x.c[k]
    end
    return isodd(count_ones(acc))
end

function parity_and(x::BitWords{K}, y::BitWords{K}) where {K}
    acc = UInt64(0)
    @inbounds for k in 1:K
        acc ⊻= x.c[k] & y.c[k]
    end
    return isodd(count_ones(acc))
end

function firstbit(x::BitWords{K}) where {K}
    @inbounds for k in 1:K
        w = x.c[k]
        w != 0 && return 64 * (k - 1) + trailing_zeros(w) + 1
    end
    return 0
end

function for_each_bit(f, x::BitWords{K}) where {K}
    @inbounds for k in 1:K
        w = x.c[k]
        base = 64 * (k - 1) + 1
        while w != 0
            f(base + trailing_zeros(w))
            w &= w - 1
        end
    end
    return nothing
end

# ---------------------------------------------------------------------
#  Helpers shared with Integer / BigInt masks (e.g., `sim.plus`, `sim.final_h`)
# ---------------------------------------------------------------------

ebit(q::Integer) = big(1) << (Int(q) - 1)
hasbit(x::Integer, q::Integer) = ((x >> (Int(q) - 1)) & 1) == 1
parityb(x::Integer) = isodd(count_ones(x))

function bitlist(x::Union{Bits,BitWords}, n::Int)
    out = Int[]
    for_each_bit(x) do i
        i <= n && push!(out, i)
    end
    return out
end

bitlist(x::Integer, n::Int) = [q for q in 1:n if hasbit(x, q)]
