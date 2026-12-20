# Exact iterative Z_4 quadratic Gauss-sum evaluator.
#
# Evaluates the normalized sum over `m` binary variables:
#
#     G(v, U, k8) = e^{i (π/4) k8} · 2^{-m} Σ_{x ∈ {0,1}^m} i^{vᵀx + 2 Σ_{a<b} U_{ab} x_a x_b}
#
# where:
# - `v::Vector{UInt8}` holds linear coefficients mod 4,
# - `U::Vector{M}` stores the symmetric zero-diagonal adjacency matrix (mod 2)
#   of quadratic cross terms as fixed-width bitmask rows,
# - `k8` is a constant phase offset in π/4 units (mod 8).
#
# Every quadratic Gauss sum over {0,1}^m is either identically zero or equals
# `2^{-r/2} e^{i (π/4) φ}` for integers `r >= 0` and `φ ∈ {0, …, 7}`.  The
# elimination tracks `(r, φ)` in exact integer arithmetic, converting to
# `ComplexF64` only once at the end — avoiding both 2^m overflow and accumulated
# floating-point phase drift on large registers.

const _INV_SQRT2 = inv(sqrt(2.0))

# Multiply by 2^(-p/2). On wide registers the factor alone can round to
# zero even when the scaled sum is representable. Apply the smallest
# normal power of two last so only the result needs subnormal rounding.
@inline function _normalize_sum(z::ComplexF64, p::Int)
    factor = isodd(p) ? _INV_SQRT2 : 1.0
    e = -(p >> 1)
    emin = exponent(floatmin(Float64))
    if e <= emin
        return (z * ldexp(factor, e - emin)) * floatmin(Float64)
    end
    return z * ldexp(factor, e)
end

# Exact eighth roots of unity e^{i k π/4} for k = 0..7.
const _CIS_PI4 = (
    ComplexF64(1.0, 0.0),
    ComplexF64(_INV_SQRT2, _INV_SQRT2),
    ComplexF64(0.0, 1.0),
    ComplexF64(-_INV_SQRT2, _INV_SQRT2),
    ComplexF64(-1.0, 0.0),
    ComplexF64(-_INV_SQRT2, -_INV_SQRT2),
    ComplexF64(0.0, -1.0),
    ComplexF64(_INV_SQRT2, -_INV_SQRT2),
)

# Exact sixteenth roots of unity e^{i k π/8} for k = 0..15.
const _CIS_PI8 = ntuple(k -> ComplexF64(cospi((k - 1) / 8), sinpi((k - 1) / 8)), 16)

# Add `coeff4 * (⊕_{j ∈ mask} x_j)` mod 4 to `(v, U)` using the Z_4 identity
#     ⊕_{j ∈ S} x_j  ≡  Σ_{j ∈ S} x_j  +  2 Σ_{a < b ∈ S} x_a x_b   (mod 4).
@inline function _add_linear_parity!(v::Vector{UInt8}, U::Vector{M},
                                     coeff4::Int, mask::M) where {M}
    c4 = coeff4 & 3
    c4 == 0 && return nothing
    c4u = UInt8(c4)
    for_each_bit(mask) do j
        @inbounds v[j] = (v[j] + c4u) & UInt8(3)
    end
    if isodd(c4)
        for_each_bit(mask) do j
            @inbounds U[j] = U[j] ⊻ togglebit(mask, j)
        end
    end
    return nothing
end

# Destructively eliminate all `m` variables from `(v, U)` and return
# `(nonzero, half_pow2, phase8)` such that the sum equals
# `nonzero ? 2^{-half_pow2 / 2} * e^{i (π/4) phase8} : 0`.
function _gauss_z4_exact!(v::Vector{UInt8}, U::Vector{M},
                          active::BitVector, phase8_init::Int = 0) where {M}
    m = length(v)
    fill!(active, true)
    κ = 0
    half_pow2 = 0
    phase8 = phase8_init & 7

    for k in m:-1:1
        @inbounds active[k] || continue
        vk = Int(@inbounds v[k] & UInt8(3))
        P = @inbounds U[k]

        if vk == 0 && iszero(P)
            @inbounds active[k] = false
            continue
        end

        # Remove variable `k` from all of its quadratic partners.
        for_each_bit(P) do j
            @inbounds U[j] = togglebit(U[j], k)
        end
        @inbounds U[k] = zero(M)
        @inbounds active[k] = false

        if iseven(vk)
            # Summing over x_k gives indicator 1[⊕_{j ∈ P} x_j = h], where h = vk/2.
            h = (vk >> 1) & 1
            if iszero(P)
                h == 1 && return false, 0, 0
                continue
            end

            # Substitute x_p = h ⊕ (⊕_{j ∈ R} x_j) and eliminate pivot `p` alongside `k`.
            p = firstbit(P)
            R = togglebit(P, p)
            Q = @inbounds U[p]
            for_each_bit(Q) do i
                @inbounds U[i] = togglebit(U[i], p)
            end
            @inbounds U[p] = zero(M)
            @inbounds active[p] = false

            # Linear term v_p · x_p.
            vp = Int(@inbounds v[p] & UInt8(3))
            if h == 1
                κ = (κ + vp) & 3
                vp = (-vp) & 3
            end
            _add_linear_parity!(v, U, vp, R)

            # Quadratic cross terms 2 x_p Σ_{i ∈ Q} x_i ≡ 2h Σ_Q x_i + 2 Σ_{Q × R} x_i x_j.
            if h == 1
                for_each_bit(Q) do i
                    @inbounds v[i] = (v[i] + UInt8(2)) & UInt8(3)
                end
            end
            QR = Q & R
            if !iszero(QR)
                for_each_bit(QR) do i
                    @inbounds v[i] = (v[i] + UInt8(2)) & UInt8(3)
                end
            end
            if !iszero(R)
                for_each_bit(Q) do i
                    @inbounds U[i] = U[i] ⊻ clearbit(R, i)
                end
            end
            if !iszero(Q)
                for_each_bit(R) do j
                    @inbounds U[j] = U[j] ⊻ clearbit(Q, j)
                end
            end
            half_pow2 += 2
        else
            # Odd linear coefficient: (1/2) Σ_{x_k} i^{x_k(vk + 2 ℓ_P)} =
            # (1 + i^{vk})/2 · i^{(-vk) ℓ_P} = 2^{-1/2} e^{±i π/4} i^{(-vk) ℓ_P}.
            half_pow2 += 1
            phase8 = (phase8 + (vk == 1 ? 1 : 7)) & 7
            _add_linear_parity!(v, U, (-vk) & 3, P)
        end
    end

    return true, half_pow2, (phase8 + 2 * κ) & 7
end

@inline function _eval_gauss_z4!(v::Vector{UInt8}, U::Vector{M},
                                 active::BitVector, phase8_init::Int = 0,
                                 scale_exp::Int = 0) where {M}
    nonzero, half_pow2, phase8 = _gauss_z4_exact!(v, U, active, phase8_init)
    nonzero || return ComplexF64(0.0)
    return _normalize_sum(@inbounds(_CIS_PI4[phase8 + 1]), half_pow2 - 2 * scale_exp)
end
