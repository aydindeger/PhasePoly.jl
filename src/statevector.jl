"""
    statevector(sim; max_nonzeros = 1 << 24) -> SparseVector{ComplexF64,Int}

Materialise the simulated state as a sparse vector with `2^m` nonzeros, where `m`
is the number of qubits prepared with leading `H` gates.  A `final_h` layer is
applied last (it spreads each amplitude over `2^|final_h|` outputs).

Use [`expect`](@ref) or [`single_qubit_expectations`](@ref) when you only need
Pauli expectations; for single-branch (no mid-circuit-`H`) states those never build
this statevector (mid-circuit-`H` states do build the sparse branch sum internally).
Use [`amplitude`](@ref) for a single post-final-`H` amplitude without materialising
the whole vector.
"""
function statevector(sim; max_nonzeros::Integer = 1 << 24)
    _apply_final_h_sparse(_phi_statevector(sim; max_nonzeros), sim.final_h, sim.n; max_nonzeros)
end

# The state *before* the final-H layer: the affine phase state (or branch sum) that
# the Gauss-sum kernel and the amplitude reader both build on.
function _phi_statevector(sim; max_nonzeros::Integer = 1 << 24)
    _check_statevector_basis(sim.n)
    if hasproperty(sim, :branches)
        acc = spzeros(ComplexF64, 1 << sim.n)
        for st in sim.branches
            acc += sim.coeff * _statevector(st, sim.n, sim.plus; max_nonzeros)
            nnz(acc) <= max_nonzeros ||
                error("the branch-sum statevector has $(nnz(acc)) nonzero amplitudes, exceeding max_nonzeros=$max_nonzeros")
        end
        return acc
    end
    _statevector(sim.state, sim.n, sim.plus; max_nonzeros)
end

# Apply a Hadamard layer on the qubits in mask `fh` to a sparse statevector.  Each
# basis state |w> maps to (1/√2^|fh|) Σ_z (-1)^{w_fh·z} |w with fh bits set to z>.
function _apply_final_h_sparse(ψ, fh, n; max_nonzeros::Integer = 1 << 24)
    fh == 0 && return ψ
    fhi = Int(fh)
    qs = [i - 1 for i in 1:n if (fhi >> (i - 1)) & 1 == 1]   # 0-based bit positions
    nb = length(qs)
    (big(nnz(ψ)) << nb) <= max_nonzeros ||
        error("applying final_h can expand the statevector to up to $(big(nnz(ψ)) << nb) terms, " *
              "exceeding max_nonzeros=$max_nonzeros")
    r = (1 / sqrt(2.0))^nb
    idx, val = findnz(ψ)
    out = Dict{Int,ComplexF64}()
    for k in eachindex(idx)
        w = idx[k] - 1
        v = val[k] * r
        base = w & ~fhi
        for zsub in 0:(1 << nb) - 1
            zidx = base
            pop = 0
            for (bi, q) in enumerate(qs)
                if (zsub >> (bi - 1)) & 1 == 1
                    zidx |= (1 << q)
                    pop += (w >> q) & 1
                end
            end
            s = isodd(pop) ? -1.0 : 1.0
            out[zidx + 1] = get(out, zidx + 1, ComplexF64(0)) + s * v
        end
    end
    sparsevec(collect(keys(out)), collect(values(out)), length(ψ))
end

function _check_statevector_basis(n)
    n <= 62 || error("statevector basis index 2^$n exceeds Int; use expectations for larger n")
end

function _statevector(s, n, plus; max_nonzeros::Integer = 1 << 24)
    _check_statevector_basis(n)

    free = bitlist(plus, n)
    m = length(free)
    (big(1) << m) <= max_nonzeros ||
        error("the statevector has 2^$m nonzero amplitudes, exceeding max_nonzeros=$max_nonzeros")

    A = amat(s)
    b = bvec(s)
    nz = 1 << m
    idxs = Vector{Int}(undef, nz)
    vals = Vector{ComplexF64}(undef, nz)
    nrm = cis(2π / 32 * s.gp[]) / sqrt(2.0^m)   # includes the exact global phase

    for i in 0:nz - 1
        x = big(0)
        for (bi, q) in enumerate(free)
            ((i >> (bi - 1)) & 1) == 1 && (x |= ebit(q))
        end

        label = applyA(A, x) ⊻ b
        ph = 0
        for t in s.phase
            on = true
            for par in t.pars
                parityb(par.mask & x) ⊻ par.flip || (on = false; break)
            end
            on && (ph += t.coeff)
        end

        idxs[i + 1] = Int(label) + 1
        vals[i + 1] = nrm * cis(2π / 16 * ph)
    end

    sparsevec(idxs, vals, 1 << n)
end
