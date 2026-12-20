# Fixed-width GF(2) bitmask types for zero-GMP bitwise linear algebra.
#
# Bit `q` (1-based) lives in word `(q - 1) >> 6 + 1` at offset `(q - 1) & 63`.
# For up to 2048 bits (`K <= 32` 64-bit words) we use stack-allocated `Bits{K}`
# backed by an `NTuple{K,UInt64}`; beyond that we fall back to `BitWords{K}`
# backed by a `Vector{UInt64}` so compile times stay O(1) while avoiding GMP
# (`BigInt`) allocations in hot loops.

const _MAX_TUPLE_WORDS = 32

abstract type AbstractBitMask{K} end

struct Bits{K} <: AbstractBitMask{K}
    c::NTuple{K,UInt64}
end

struct BitWords{K} <: AbstractBitMask{K}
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
#  Shared AbstractBitMask{K} operations
# ---------------------------------------------------------------------

Base.zero(x::AbstractBitMask) = zero(typeof(x))
Base.iszero(x::AbstractBitMask) = all(iszero, x.c)
Base.count_ones(x::AbstractBitMask) = sum(count_ones, x.c)
Base.hash(x::AbstractBitMask, h::UInt) = hash(x.c, h)

function Base.isless(x::M, y::M) where {K,M<:AbstractBitMask{K}}
    @inbounds for k in K:-1:1
        xk = x.c[k]
        yk = y.c[k]
        xk == yk || return xk < yk
    end
    return false
end

@inline function hasbit(x::AbstractBitMask, q::Int)
    w, b = _chunk_bit(q)
    return (@inbounds x.c[w] & b) != 0
end

@inline function parity_and(x::M, y::M) where {K,M<:AbstractBitMask{K}}
    acc = UInt64(0)
    @inbounds for k in 1:K
        acc ⊻= x.c[k] & y.c[k]
    end
    return isodd(count_ones(acc))
end

@inline function firstbit(x::AbstractBitMask{K}) where {K}
    @inbounds for k in 1:K
        w = x.c[k]
        w != 0 && return 64 * (k - 1) + trailing_zeros(w) + 1
    end
    return 0
end

@inline function for_each_bit(f::F, x::AbstractBitMask{K}) where {F,K}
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
#  Bits{K} (stack-allocated NTuple{K,UInt64})
# ---------------------------------------------------------------------

Base.zero(::Type{Bits{K}}) where {K} = Bits{K}(ntuple(Returns(UInt64(0)), Val(K)))
Base.:&(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] & y.c[k]), Val(K)))
Base.:|(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] | y.c[k]), Val(K)))
Base.xor(x::Bits{K}, y::Bits{K}) where {K} = Bits{K}(ntuple(k -> @inbounds(x.c[k] ⊻ y.c[k]), Val(K)))

@inline function ebit(::Type{Bits{K}}, q::Int) where {K}
    w, b = _chunk_bit(q)
    return Bits{K}(ntuple(k -> k == w ? b : UInt64(0), Val(K)))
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

# ---------------------------------------------------------------------
#  BitWords{K} (heap-allocated Vector{UInt64} for wide registers, m > 2048)
# ---------------------------------------------------------------------

Base.zero(::Type{BitWords{K}}) where {K} = BitWords{K}(zeros(UInt64, K))
Base.:(==)(x::BitWords{K}, y::BitWords{K}) where {K} = x.c == y.c

function _combine(op::F, x::BitWords{K}, y::BitWords{K}) where {F,K}
    out = Vector{UInt64}(undef, K)
    @inbounds for k in 1:K
        out[k] = op(x.c[k], y.c[k])
    end
    return BitWords{K}(out)
end

Base.:&(x::BitWords{K}, y::BitWords{K}) where {K} = _combine(&, x, y)
Base.:|(x::BitWords{K}, y::BitWords{K}) where {K} = _combine(|, x, y)
Base.xor(x::BitWords{K}, y::BitWords{K}) where {K} = _combine(⊻, x, y)

function ebit(::Type{BitWords{K}}, q::Int) where {K}
    w, b = _chunk_bit(q)
    out = zeros(UInt64, K)
    @inbounds out[w] = b
    return BitWords{K}(out)
end

function _update_bit(op::F, x::BitWords{K}, q::Int) where {F,K}
    w, b = _chunk_bit(q)
    out = copy(x.c)
    @inbounds out[w] = op(out[w], b)
    return BitWords{K}(out)
end

setbit(x::BitWords{K}, q::Int) where {K} = _update_bit(|, x, q)
clearbit(x::BitWords{K}, q::Int) where {K} = _update_bit((u, b) -> u & ~b, x, q)
togglebit(x::BitWords{K}, q::Int) where {K} = _update_bit(⊻, x, q)

# ---------------------------------------------------------------------
#  Helpers shared with Integer / BigInt masks (e.g., `sim.plus`, `sim.final_h`)
# ---------------------------------------------------------------------

ebit(q::Integer) = big(1) << (Int(q) - 1)
hasbit(x::Integer, q::Integer) = ((x >> (Int(q) - 1)) & 1) == 1

function bitlist(x::AbstractBitMask, n::Int)
    out = Int[]
    for_each_bit(x) do i
        i <= n && push!(out, i)
    end
    return out
end

bitlist(x::Integer, n::Int) = [q for q in 1:n if hasbit(x, q)]
