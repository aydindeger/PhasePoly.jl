# Sum a phase polynomial by eliminating one binary variable at a time.
const _DEFAULT_WIDTH = 16

_get_evaluator(sim::ContractionState) = sim

function _eval_pauli(sim::ContractionState, x::BitVector, z::BitVector, n_y::Int, sign::Int)
    s = sim.state
    # Match the data outputs only. All possible bra shifts are δ ⊻ Kλ,
    # where the columns of K span the kernel of the data rows.
    rows = [s.rows[q].mask for q in 1:sim.n]
    ok, δ, K = _solve_gf2(rows, Vector{Bool}(x), s.m)
    ok || return 0.0
    return _contract_pauli(s, z, n_y, sign, δ, K, sim.max_width, 0)
end

function _contract_pauli(s::MonomialState{M}, z, n_y, sign, δ, K, width, scale_exp) where {M}
    # φ(y) - φ(y ⊻ δ ⊻ Kλ) in π/8 units. Combine equal parities before
    # expanding them. In particular every unchanged parity cancels.
    phase = Dict{M,Int}()
    constant = 4n_y
    for (p, coeff) in s.phase
        c = Int(coeff)
        q = p
        for (j, k) in enumerate(K)
            parity_and(p, k) && (q = setbit(q, s.m + j))
        end
        flip = parity_and(p, δ)
        phase[p] = get(phase, p, 0) + c
        phase[q] = get(phase, q, 0) + (flip ? c : -c)
        flip && (constant -= c)
    end
    for i in findall(z)
        r = s.rows[i]
        r.flip && (constant += 8)
        iszero(r.mask) || (phase[r.mask] = get(phase, r.mask, 0) + 8)
    end
    d = s.m + length(K)
    poly = _binary_monomials(phase, d)
    total = _eliminate(poly, d, constant, width)
    # Average the ket bits only. The auxiliary success probabilities
    # cancel the denominators of the plus projections.
    return sign * _real_sum(total, d, s.m - scale_exp)
end

# A product of k distinct bits in an XOR has coefficient (-2)^(k-1).
# Degree five and higher vanish modulo 16. For a cubic sign, accumulate
# all possible third bits by XOR, so long common prefixes cancel cheaply.
function _binary_monomials(phase::Dict{M,Int}, d) where {M}
    poly = Dict{M,Int}()
    triples = Dict{Tuple{Int,Int},M}()
    function add!(mask, c)
        value = (get(poly, mask, 0) + c) & 15
        iszero(value) ? delete!(poly, mask) : (poly[mask] = value)
        # Expansion precedes the width check. Bound its storage as well.
        (length(poly) + length(triples)) * (64 + 8cld(d, 64)) <= 1 << 26 ||
            error("phase expansion exceeds the 64 MiB term budget")
    end
    for (mask, coeff) in phase
        c = coeff & 15
        c == 0 && continue
        bits = bitlist(mask, d)
        for (i, u) in enumerate(bits)
            a = ebit(M, u)
            add!(a, c)
            c == 8 && continue
            for j in 1:i-1
                v = bits[j]
                pair = setbit(a, v)
                add!(pair, -2c)
                if c % 4 == 2
                    triples[u,v] = get(triples, (u,v), zero(M)) ⊻ mask
                elseif isodd(c)
                    for k in 1:j-1
                        tri = setbit(pair, bits[k])
                        add!(tri, 4c)
                        for l in 1:k-1
                            add!(setbit(tri, bits[l]), 8)
                        end
                    end
                end
            end
        end
    end
    for ((u,v), mask) in triples
        pair = setbit(ebit(M, u), v)
        for_each_bit(mask) do k
            k < v && add!(setbit(pair, k), 8)
        end
    end
    return poly
end

# Keep eight integer coefficients of 1, ζ, ..., ζ^7, ζ = exp(iπ/8).
# Multiplication wraps with a minus sign since ζ^8 = -1.
const _RootSum = NTuple{8,BigInt}
_root(k) = ntuple(i -> big(i == (k & 7) + 1 ? (isodd(k >> 3) ? -1 : 1) : 0), 8)

function _root_product(a::_RootSum, b::_RootSum)
    return ntuple(8) do k
        s = big(0)
        for i in 1:8
            x, y = a[i], b[mod1(k-i+1, 8)]
            (iszero(x) || iszero(y)) && continue
            s = i <= k ? s + x*y : s - x*y
        end
        s
    end
end

function _real_sum(c, d, m)
    # Evaluate 2cos(kπ/8) at a common integer scale. Even after adding
    # 2^d paths and dividing by 2^m, errors stay below a Float64 subnormal.
    scale = big(1) << (d - m + 1130)
    r = isqrt(2 * scale^2)
    a = isqrt((2scale + r) * scale)
    b = isqrt((2scale - r) * scale)
    num = 2scale*c[1] + a*(c[2]-c[8]) + r*(c[3]-c[7]) + b*(c[4]-c[6])
    return Float64(num // (scale << (m + 1)))
end

function _eliminate(poly, d, constant, width)
    adj = [BitSet() for _ in 1:d]
    factors = Tuple{Vector{Int},Vector{_RootSum}}[]
    unit = _root(0)
    for (mask, c) in poly
        vars = bitlist(mask, d)
        for i in vars
            union!(adj[i], vars)
            delete!(adj[i], i)
        end
        table = fill(unit, 1 << length(vars))
        table[end] = _root(c)  # a monomial is one only on the all-ones input
        push!(factors, (vars, table))
    end

    total = _root(constant)
    remaining = BitSet(1:d)
    while !isempty(remaining)
        i = argmin(j -> length(adj[j]), remaining)
        delete!(remaining, i)
        neighbours = collect(adj[i])
        w = length(neighbours)
        w <= width || error("contraction needs width $w, exceeding max_width=$width")
        w + 1 < Sys.WORD_SIZE - 1 || error("contraction table exceeds the Int index range")
        for j in neighbours
            union!(adj[j], neighbours)
            delete!(adj[j], i)
            delete!(adj[j], j)
        end

        # Put i in the low bit, multiply the factors containing i, then
        # sum adjacent entries to leave one table over its neighbours.
        vars = [i; neighbours]
        product = fill(unit, 1 << (w + 1))
        for f in reverse(eachindex(factors))
            scope, table = factors[f]
            i in scope || continue
            slots = [findfirst(==(v), vars)::Int - 1 for v in scope]
            for z in 0:length(product)-1
                index = 0
                for j in eachindex(slots)
                    index |= ((z >> slots[j]) & 1) << (j-1)
                end
                value = table[index+1]
                value == unit && continue
                product[z+1] = product[z+1] == unit ? value : _root_product(product[z+1], value)
            end
            deleteat!(factors, f)
        end
        reduced = [product[j] .+ product[j+1] for j in 1:2:length(product)]
        if isempty(neighbours)
            total = _root_product(total, only(reduced))
        else
            push!(factors, (neighbours, reduced))
        end
    end
    return total
end
