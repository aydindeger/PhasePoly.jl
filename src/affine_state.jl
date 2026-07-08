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
    out = big(0)
    for q in 1:s.n
        s.rows[q].flip && (out |= ebit(q))
    end
    out
end

function applyA(A, x)
    y = big(0)
    for i in 1:length(A)
        parityb(A[i] & x) && (y |= ebit(i))
    end
    y
end

function ATc(A, c)
    n = length(A)
    out = big(0)
    for j in 1:n
        bit = 0
        for i in 1:n
            if ((A[i] >> (j - 1)) & 1 == 1) && ((c >> (i - 1)) & 1 == 1)
                bit ⊻= 1
            end
        end
        bit == 1 && (out |= ebit(j))
    end
    out
end

function invA(A)
    n = length(A)
    M = copy(A)
    I = [ebit(i) for i in 1:n]
    for col in 1:n
        piv = findfirst(r -> r >= col && ((M[r] >> (col - 1)) & 1) == 1, 1:n)
        piv === nothing && error("the circuit's affine map is not invertible")
        if piv != col
            M[col], M[piv] = M[piv], M[col]
            I[col], I[piv] = I[piv], I[col]
        end
        for r in 1:n
            if r != col && ((M[r] >> (col - 1)) & 1) == 1
                M[r] ⊻= M[col]
                I[r] ⊻= I[col]
            end
        end
    end
    I
end
