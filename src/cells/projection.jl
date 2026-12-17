########################################
# Projection onto the generating cells #
########################################

# Computation of the splitting x₁|⋯|xₙ₋₁|xₙ ↦ x₁|⋯|xₙ₋₁|yₙ|zₙ for x₁|⋯|xₙ₋₁ a generating cell of the lcm resolution, and xₙ a nontrivial simple such that x₁…xₙ is a simple: yₙ and zₙ are (possibly trivial) simples such that yₙzₙ = xₙ holds and either yₙ = 1, or x₁|⋯|xₙ₋₁|yₙ is a generating cell satisfying some minimality condition
# The projection is computed from this splitting, and it is memoised
# The boundary of a generating cell x of the lcm resolution is given as the projection pd(x) of its boundary in the Garside complex

# Warning: all names here are provisional

"""
    BimoduleTerm(cell::Int32, left::Int32, right::Int32, coef::Int64)

The concrete type of the terms ``c·σ[x]τ`` of a free ``ℤM``-bimodule, where ``M`` is the monoid defined by a germ: the generating cell or the chain ``x`` is given by its index `cell`, the simples ``σ`` and ``τ`` by their indices `left` and `right` (`0` for the identity), and the integer ``c`` by `coef`.
"""
struct BimoduleTerm
    cell::Int32
    left::Int32
    right::Int32
    coef::Int64
end

# Returns the key used to sort the terms by (cell, left, right)
_term_key(t::BimoduleTerm) = (UInt128(UInt32(t.cell)) << 64) | (UInt128(UInt32(t.left)) << 32) | UInt128(UInt32(t.right))

# Puts the vector of terms `buf` in normal form, in place: the terms are sorted by (cell, left, right), the terms with the same (cell, left, right) are summed (with a check of overflow), and the terms with a zero coefficient are removed
function _normalise!(buf::Vector{BimoduleTerm})
    length(buf) <= 1 && return filter!(t -> !iszero(t.coef), buf)
    sort!(buf; by = _term_key)
    k = 0
    for i ∈ eachindex(buf)
        t = buf[i]
        if k > 0 && _term_key(buf[k]) == _term_key(t)
            s = buf[k]
            buf[k] = BimoduleTerm(s.cell, s.left, s.right, Base.checked_add(s.coef, t.coef))
        else
            k += 1
            buf[k] = t
        end
    end
    resize!(buf, k)
    return filter!(t -> !iszero(t.coef), buf)
end

# Returns the product of the simples s and t of G (0 for the identity), which must be a simple (throws an ArgumentError otherwise)
@inline function _mul(G::AbstractGerm, s::Int32, t::Int32)
    iszero(s) && return t
    iszero(t) && return s
    p = product(G, s, t)
    p === nothing && throw(ArgumentError("LCMProjectionData: the product of the simples $s and $t is not a simple"))
    return Int32(p)
end

"""
    lcm_splitting(T::CellTree, h::Integer, σ::Integer) -> (y, z)

Returns the splitting of the last letter of the chain `h|σ`, obtained by appending the letter ``σ`` to the generating cell of index `h`, where ``σ ≠ 1`` is a simple such that ``ωσ`` is a simple, ``ω`` being the weight of `h`.

Let ``y`` be the last letter of the first child of `h`, in the order of the construction, whose atom ``α`` left-divides ``ωσ``, so that ``ωy = ω ∨ α`` holds (see [`CellTree`](@ref)). Then ``y`` left-divides ``σ``, and the result is the pair `(y, z)` such that ``σ = yz``. If no child of `h` has an atom that left-divides ``ωσ``, then the result is `(0, σ)`, where `0` stands for the identity.

The splitting classifies the chain ``x = h|σ``:
- if ``y = σ``, then ``x`` is a generating cell, namely the corresponding child of `h`;
- if ``y = 1``, then ``x`` is *collapsible*, and its projection is ``0``;
- otherwise, ``x`` is *redundant*, and it is matched with the chain ``h|y|z``, whose degree is one more.
"""
function lcm_splitting(T::CellTree, h::Integer, σ::Integer)
    G = T.germ
    ω = cell_weight(T, h)
    ωσ = iszero(ω) ? Int32(σ) : product(G, ω, σ)
    ωσ === nothing && throw(ArgumentError("lcm_splitting: the product of the weight of the generating cell $h and $σ is not a simple"))
    D = left_descents(G, ωσ)
    for c ∈ cell_children(T, h)
        if T.atom[c] ∈ D
            y = T.letter[c]
            z = ldiv(G, y, σ)
            z === nothing && throw(ArgumentError("lcm_splitting: $y does not left-divide $σ"))
            return (Int32(y), Int32(z))
        end
    end
    return (Int32(0), Int32(σ))
end

"""
    LCMProjectionData(T::CellTree)

The concrete type of the data of the projection ``p`` of the Garside complex onto the generating cells of `T`, which are computed and memoised by [`lcm_projection!`](@ref). The constructor `LCMProjectionData(T)` returns these data before any computation. They contain:
- the tree `T` of the generating cells;
- the tree of the chains visited so far (see [`ChainTree`](@ref));
- the memo, which stores the normal form of ``p(x)`` for each chain ``x`` visited so far, as an interval of a single vector of [`BimoduleTerm`](@ref)s.

The boundaries of the generating cells are computed from these data by [`lcm_boundary`](@ref).

The projection is defined recursively, using the matching given by [`lcm_splitting`](@ref). Let ``x`` be a chain of degree ``n``. If ``x`` is a generating cell, then ``p(x) = [x]``. Otherwise, ``x = h|σ``, where ``σ`` is the last letter of ``x``, and:
- if ``h`` is a generating cell and ``x`` is collapsible, then ``p(x) = 0``;
- if ``h`` is a generating cell and ``x`` is redundant, matched with the chain ``ϕx = h|y|z`` of degree ``n + 1``, then ``p(x) = (-1)^{n+1} \\sum_{i ≠ n} (-1)^i p(d_i ϕx)``, where the sum runs over the faces of ``ϕx`` (see [`lcm_boundary`](@ref)) except the ``n``-th one, which is ``[x]``;
- if ``h`` is not a generating cell, then ``p(x) = \\sum λ s·p(c|tσ)``, where the sum runs over the terms ``λ·s[c]t`` of ``p(h)``.

The last case expresses the right invariance of the projection, i.e. that ``p(h|σ) = p(p(h)⊙σ)`` holds, where ``⊙`` is defined on terms by ``s[x₁|⋯|xₙ]t ⊙ σ = s[x₁|⋯|xₙ|tσ]`` and extended by linearity.

The recursion terminates if the matching is acyclic; otherwise, an `ArgumentError` is thrown.
"""
struct LCMProjectionData{G <: AbstractGerm, O <: LCMOrdering}
    tree::CellTree{G, O}
    chains::ChainTree
    memo_start::Vector{Int64}              # memo_start[x]: position of the first term of p(x)
    memo_length::Vector{Int32}             # memo_length[x]: number of terms of p(x) if computed; -1 if not computed yet, or -2 if in progress
    arena::Vector{BimoduleTerm}            # the terms of the computed projections
    buffers::Vector{Vector{BimoduleTerm}}  # temporary vectors of terms, one for each depth of the recursion
end

LCMProjectionData(T::CellTree) =
    LCMProjectionData(T, ChainTree(T), Int64[], Int32[], BimoduleTerm[], Vector{BimoduleTerm}[])

# Adds memo entries, marked as not computed, for the chains added to the tree of chains since the last call
function _sync!(P::LCMProjectionData)
    n = _nchains(P.chains)
    m = length(P.memo_length)
    if m < n
        resize!(P.memo_start, n)
        resize!(P.memo_length, n)
        for x ∈ (m + 1):n
            P.memo_start[x] = 0
            P.memo_length[x] = -1
        end
    end
    return P
end

# Returns the temporary vector of terms of the given depth of the recursion, after emptying it
function _buffer!(P::LCMProjectionData, depth::Int)
    while length(P.buffers) < depth
        push!(P.buffers, BimoduleTerm[])
    end
    b = P.buffers[depth]
    empty!(b)
    return b
end

# Returns the range of the positions of the terms of p(x) in the arena
_memo_range(P::LCMProjectionData, x::Integer) =
    P.memo_start[x]:(P.memo_start[x] + P.memo_length[x] - 1)

# Appends the terms of λ·a·p(y)·b to buf, where p(y) must be in the memo
function _append_scaled!(buf, P::LCMProjectionData, y::Integer, λ::Int64, a::Int32, b::Int32)
    G = P.tree.germ
    for k ∈ _memo_range(P, y)
        t = P.arena[k]
        push!(buf, BimoduleTerm(t.cell, _mul(G, a, t.left), _mul(G, t.right, b), Base.checked_mul(λ, t.coef)))
    end
    return buf
end

# Returns the letter of index k of the chain ϕx = h₁|⋯|hₙ₋₁|y|z, where hl = [h₁, …, hₙ₋₁] contains the letters of h
@inline _phi(hl, y::Int32, z::Int32, k::Int) = k <= length(hl) ? hl[k] : (k == length(hl) + 1 ? y : z)

"""
    lcm_projection!(data::LCMProjectionData, x::Integer) -> AbstractVector{BimoduleTerm}
    lcm_projection!(data::LCMProjectionData, letters::AbstractVector{<:Integer}) -> AbstractVector{BimoduleTerm}

Returns the projection ``p(x)`` of the chain ``x`` of the Garside complex onto the generating cells (see [`LCMProjectionData`](@ref)), as a combination of terms ``c·σ[y]τ``, where the ``y`` are generating cells of the same degree as ``x``. The chain ``x`` is given by its index `x` in the tree of the chains `data.chains`, or by the list of its letters.

The result is in normal form: its terms are sorted, the terms with the same ``σ``, ``y`` and ``τ`` are summed, and no coefficient is zero. The result is a view of the memo, which is valid until the next call. The computation adds the chains that it needs to the tree of the chains, and their projections to the memo.
"""
function lcm_projection!(P::LCMProjectionData, x::Integer)
    _project!(P, Int32(x), 1)
    return view(P.arena, _memo_range(P, x))
end

function lcm_projection!(P::LCMProjectionData, letters::AbstractVector{<:Integer})
    x = _extend!(P.chains, 1, letters, eachindex(letters))
    return lcm_projection!(P, x)
end

# Computes p(x) and stores it in the memo, unless it is already there, using the temporary vector of terms of the given depth of the recursion
function _project!(P::LCMProjectionData, x::Int32, depth::Int)
    _sync!(P)
    ℓ = P.memo_length[x]
    ℓ >= 0 && return nothing
    ℓ == -2 && throw(ArgumentError("LCMProjectionData: the projection of the chain $x depends on itself (the matching is not acyclic)"))
    P.memo_length[x] = -2
    C = P.chains
    T = P.tree
    G = T.germ
    buf = _buffer!(P, depth)
    if x <= C.ncells
        push!(buf, BimoduleTerm(x, 0, 0, 1))
    else
        h = C.parent[x]
        σ = C.letter[x]
        if h <= C.ncells
            y, z = lcm_splitting(T, h, σ)
            iszero(y) || _project_redundant!(buf, P, h, y, z, Int(C.degree[x]), depth)
        else
            _project!(P, h, depth + 1)
            for k ∈ _memo_range(P, h)
                t = P.arena[k]
                c = _child!(C, t.cell, _mul(G, t.right, σ))
                _project!(P, c, depth + 1)
                _sync!(P)
                _append_scaled!(buf, P, c, t.coef, t.left, Int32(0))
            end
        end
        _normalise!(buf)
    end
    _sync!(P)
    P.memo_start[x] = length(P.arena) + 1
    P.memo_length[x] = length(buf)
    append!(P.arena, buf)
    return nothing
end

# Appends to buf the terms of p(x), for a redundant chain x = h|σ of degree n, matched with the chain ϕx = h|y|z of degree n + 1
# Computed by p(x) = (−1)ⁿ⁺¹ Σ_{i ≠ n} (−1)ⁱ p(dᵢϕx)
function _project_redundant!(buf, P::LCMProjectionData, h::Int32, y::Int32, z::Int32, n::Int, depth::Int)
    C = P.chains
    G = P.tree.germ
    hl = _letters(C, h)                 # n − 1 letters
    pre = _prefixes(C, h)               # pre[k + 1]: prefix of h of length k
    sign = isodd(n + 1) ? Int64(-1) : Int64(1)
    for i ∈ 0:(n + 1)
        i == n && continue
        λ = isodd(i) ? -sign : sign
        a = Int32(0)
        b = Int32(0)
        if i == 0                       # ϕ₁[ϕ₂|⋯|ϕₙ₊₁]
            a = _phi(hl, y, z, 1)
            node = Int32(1)
            for k ∈ 2:(n + 1)
                node = _child!(C, node, _phi(hl, y, z, k))
            end
        elseif i == n + 1               # [ϕ₁|⋯|ϕₙ]ϕₙ₊₁, that is, [h|y]z
            node = _child!(C, h, y)
            b = z
        else                            # 1 ≤ i ≤ n − 1: [ϕ₁|⋯|ϕᵢϕᵢ₊₁|⋯|ϕₙ₊₁]
            node = _child!(C, pre[i], _mul(G, _phi(hl, y, z, i), _phi(hl, y, z, i + 1)))
            for k ∈ (i + 2):(n + 1)
                node = _child!(C, node, _phi(hl, y, z, k))
            end
        end
        _project!(P, node, depth + 1)
        _sync!(P)
        _append_scaled!(buf, P, node, λ, a, b)
    end
    return buf
end

"""
    lcm_boundary(data::LCMProjectionData, x::Integer) -> Vector{BimoduleTerm}

Returns the boundary ``dx`` of the generating cell ``x = x_1|⋯|x_n`` of index `x` in the lcm resolution. If ``n ≥ 1``, this boundary is the projection of the boundary of ``x`` in the Garside complex, that is, ``dx = \\sum_{i=0}^{n} (-1)^i p(d_i x)``, where:
- the faces of ``x`` are ``d_0 x = x_1[x_2|⋯|x_n]``, ``d_i x = [x_1|⋯|x_i x_{i+1}|⋯|x_n]`` for ``1 ≤ i ≤ n - 1``, and ``d_n x = [x_1|⋯|x_{n-1}]x_n``;
- the projection ``p`` (see [`LCMProjectionData`](@ref)) is extended by bilinearity, that is, ``p(σ[y]τ) = σ·p(y)·τ``.

The result is a combination of generating cells of degree ``n - 1``, in normal form (see [`lcm_projection!`](@ref)): it is the column of ``x`` in the matrix of the differential of the lcm resolution from degree ``n`` to degree ``n - 1``. If ``n = 0``, then the result is empty.
"""
lcm_boundary(P::LCMProjectionData, x::Integer) = _boundary!(BimoduleTerm[], P, x)

# Computes in out the boundary of the generating cell x, after emptying out
function _boundary!(out::Vector{BimoduleTerm}, P::LCMProjectionData, x::Integer)
    empty!(out)
    T = P.tree
    C = P.chains
    G = T.germ
    1 <= x <= ncells(T) || throw(ArgumentError("lcm_boundary: $x is not the index of a generating cell"))
    n = cell_degree(T, x)
    n == 0 && return out
    xl = _letters(C, x)
    pre = _prefixes(C, x)
    for i ∈ 0:n
        λ = isodd(i) ? Int64(-1) : Int64(1)
        a = Int32(0)
        b = Int32(0)
        if i == 0                       # x₁[x₂|⋯|xₙ]
            a = xl[1]
            node = _extend!(C, 1, xl, 2:n)
        elseif i == n                   # [x₁|⋯|xₙ₋₁]xₙ, the parent of x
            node = C.parent[x]
            b = xl[n]
        else                            # [x₁|⋯|xᵢxᵢ₊₁|⋯|xₙ]
            node = _child!(C, pre[i], _mul(G, xl[i], xl[i + 1]))
            node = _extend!(C, node, xl, (i + 2):n)
        end
        _project!(P, Int32(node), 1)
        _sync!(P)
        _append_scaled!(out, P, node, λ, a, b)
    end
    return _normalise!(out)
end

function Base.show(io::IO, P::LCMProjectionData)
    print(io, "LCMProjectionData: ", ncells(P.tree), " cells, ", _nchains(P.chains),
          " chains, ", length(P.arena), " terms in the memo")
end
