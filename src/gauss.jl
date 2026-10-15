# Quadratic Gauss-sum kernel.
#
# For a Pauli `X_a Z_c`, the expectation reduces to a sum over
# `phi(x) - phi(x + a')` plus the Z sign.  For supported level-3 phases, that
# difference is quadratic over GF(2), encoded as:
# - `v`: linear coefficients mod 4.
# - `U`: pair coefficients mod 2.
# - `k8`: constant coefficient mod 8.

pkey(p) = (p.mask, p.flip)
topar(t) = (mask = t[1], flip = t[2])

function diff_parity_poly(s, ap::M) where {M}
    mono = Dict{Vector{Tuple{M,Bool}},Int}()

    function addmono!(ps, c)
        set = Tuple{M,Bool}[]
        for p in ps
            iszero(p.mask) && p.flip == false && return
            iszero(p.mask) && p.flip == true && continue
            push!(set, pkey(p))
        end
        unique!(sort!(set))
        mono[set] = mod(get(mono, set, 0) + c, 8)
    end

    for t in s.phase
        m = length(t.pars)
        d = [parityb(t.pars[i].mask & ap) for i in 1:m]
        D = [i for i in 1:m if d[i]]
        Z = [i for i in 1:m if !d[i]]
        addmono!(t.pars, t.coeff)

        nD = length(D)
        for sub in 0:(1 << nD) - 1
            Tset = [D[b] for b in 1:nD if ((sub >> (b - 1)) & 1) == 1]
            sgn = isodd(length(Tset)) ? -1 : 1
            addmono!([t.pars[i] for i in vcat(Z, Tset)], mod(-sgn * t.coeff, 8))
        end
    end

    mono
end

function add_lin_parity!(v, U, k8, coeff4, par, n)
    S = bitlist(par.mask, n)
    c4 = mod(coeff4, 4)
    if par.flip
        k8[] += 2 * c4
        c4 = mod(-c4, 4)
    end
    for j in S
        v[j] = mod(get(v, j, 0) + c4, 4)
    end
    if isodd(c4)
        for a in 1:length(S), b in a + 1:length(S)
            key = (min(S[a], S[b]), max(S[a], S[b]))
            U[key] = mod(get(U, key, 0) + 1, 2)
        end
    end
end

function add_quad_parity!(v, U, k8, coeff4, p1, p2, n)
    @assert iseven(coeff4)
    S1 = bitlist(p1.mask, n)
    S2 = bitlist(p2.mask, n)
    c1 = Int(p1.flip)
    c2 = Int(p2.flip)
    c4 = mod(coeff4, 4)

    for i in S1, j in S2
        if i == j
            v[i] = mod(get(v, i, 0) + c4, 4)
        elseif c4 == 2
            key = (min(i, j), max(i, j))
            U[key] = mod(get(U, key, 0) + 1, 2)
        end
    end
    c2 == 1 && foreach(i -> v[i] = mod(get(v, i, 0) + c4, 4), S1)
    c1 == 1 && foreach(j -> v[j] = mod(get(v, j, 0) + c4, 4), S2)
    k8[] += 2 * mod(c4 * c1 * c2, 4)
end

function build_form(s, a, c)
    A = amat(s)
    b = bvec(s)
    Ainv = invA(A)
    ap = applyA(Ainv, a)
    u = ATc(A, c)
    bc = parityb(b & c)
    n = s.n

    v = Dict{Int,Int}()
    U = Dict{Tuple{Int,Int},Int}()
    k8 = Ref(0)

    for (set, c8) in diff_parity_poly(s, ap)
        c8 = mod(c8, 8)
        if length(set) == 0
            k8[] += c8
        elseif length(set) == 1
            @assert iseven(c8) "odd one-body pi/4 coefficient survived unexpectedly"
            add_lin_parity!(v, U, k8, div(c8, 2), topar(set[1]), n)
        elseif length(set) == 2
            @assert c8 % 4 == 0 "odd two-body pi/4 coefficient survived unexpectedly"
            add_quad_parity!(v, U, k8, div(c8, 2), topar(set[1]), topar(set[2]), n)
        else
            @assert mod(c8, 8) == 0 "degree >= 3 term survived; this requires an unsupported higher-degree phase"
        end
    end

    add_lin_parity!(v, U, k8, 2, (mask = u, flip = false), n)
    k8[] += 4 * Int(bc)
    return v, U, mod(k8[], 8), ap
end

function add_lin!(v, U, coeff4, S)
    c4 = mod(coeff4, 4)
    for j in S
        v[j] = mod(get(v, j, 0) + c4, 4)
    end
    if isodd(c4)
        for a in 1:length(S), b in a + 1:length(S)
            key = (min(S[a], S[b]), max(S[a], S[b]))
            U[key] = mod(get(U, key, 0) + 1, 2)
        end
    end
end

Uget(U, i, j) = get(U, (min(i, j), max(i, j)), 0) % 2

# Return the normalized sum 2^(-length(vars)) Σ_x i^q(x). Normalizing at each
# elimination step avoids overflow from the unnormalized 2^m sum at large m.
function gauss_Z4(v::Dict, U::Dict, vars::Vector{Int}, κ::Int = 0)::ComplexF64
    isempty(vars) && return im^mod(κ, 4)

    n = vars[end]
    rest = vars[1:end - 1]
    vk = mod(get(v, n, 0), 4)
    partners = [j for j in rest if Uget(U, j, n) == 1]

    if vk == 0 && isempty(partners)
        return gauss_Z4(v, U, rest, κ)
    end

    v = copy(v)
    U = copy(U)
    delete!(v, n)
    for key in collect(keys(U))
        (key[1] == n || key[2] == n) && delete!(U, key)
    end

    if iseven(vk)
        half = mod(div(vk, 2), 2)
        if isempty(partners)
            return half == 0 ? gauss_Z4(v, U, rest, κ) : ComplexF64(0)
        end

        p = partners[1]
        R = [j for j in partners if j != p]
        vp = mod(get(v, p, 0), 4)
        delete!(v, p)
        κ2 = κ
        if half == 1
            κ2 = mod(κ2 + vp, 4)
            vp = mod(-vp, 4)
        end
        add_lin!(v, U, vp, R)

        for key in collect(keys(U))
            if (key[1] == p || key[2] == p) && U[key] % 2 == 1
                i = key[1] == p ? key[2] : key[1]
                delete!(U, key)
                v[i] = mod(get(v, i, 0) + 2 * half, 4)
                for j in R
                    if j == i
                        v[i] = mod(get(v, i, 0) + 2, 4)
                    else
                        kk = (min(i, j), max(i, j))
                        U[kk] = mod(get(U, kk, 0) + 1, 2)
                    end
                end
            end
        end
        return gauss_Z4(v, U, [x for x in rest if x != p], κ2) / 2
    else
        factor = (1 + im^mod(vk, 4)) / 2
        add_lin!(v, U, mod(-vk, 4), partners)
        return factor * gauss_Z4(v, U, rest, κ)
    end
end

function expect_gauss(s, a, c, plus)
    n = s.n
    v, U, k8, ap = build_form(s, a, c)
    !iszero(ap & (fullmask(typeof(plus), n) ⊻ plus)) && return ComplexF64(0)

    for j in 1:n
        hasbit(plus, j) && continue
        delete!(v, j)
        for key in collect(keys(U))
            (key[1] == j || key[2] == j) && delete!(U, key)
        end
    end

    free = bitlist(plus, n)
    cis(2π / 8 * k8) * gauss_Z4(v, U, free)
end
