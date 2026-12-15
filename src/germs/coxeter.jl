##########################################
# Lazy germs for classical braid monoids #
##########################################

"""
    CoxeterGerm{n} <: AbstractGerm

The concrete type of lazy germs for classical braid monoids ``B⁺(W)`` of finite crystallographic Coxeter groups ``W`` of rank `n`. This type of germs is used for monoids whose number of simples is too large to compute them all, while the construction of the lcm resolutions requires only a fraction of them. For example, ``B⁺(E₈)`` has 696 729 600 simples, but the computation of its reduced lcm resolution encounters less than a tenth of them.

    CoxeterGerm(C::AbstractMatrix{<:Integer})

Returns the germ of ``B⁺(W)``, computed from the integral Cartan matrix `C` of a finite crystallographic Coxeter group ``W``.

The simples are the elements of ``W``, and they are indexed progressively during computation: the identity has index `0`, the atoms have the indices `1:n` in the order of the rows of `C`, and the other simples follow in the order of the queries, which is not canonical.

At construction, the germ computes and indexes all the roots once and for all: the positive roots, starting from the simple roots and proceeding by increasing height, and then their opposites. The simple roots form a basis of the space on which ``W`` acts (on the right) canonically, so that the indices ``(1^w, …, n^w)`` of the images of the simple roots ``1, …, n`` under the action of an element ``w ∈ W`` determine ``w``: this tuple is called the *key* of ``w``.

The operations on simples are computed using their keys:
- the atom ``i`` left-divides ``w`` if, and only if, ``i^w`` is the index of a negative root;
- the length of ``w`` is the number of positive roots that ``w`` sends to negative roots;
- the products and divisions by an atom use the coordinates of the roots in the basis of the simple roots.

For each simple indexed, the germ keeps only its key and its length. Divisions, words and lexicographic comparisons remove the smallest left descent one at a time, without indexing the intermediate elements. The lcms with the atoms are computed by the recursion of Garside theory (which indexes the new simples encountered), and they are memorised.

Some functions of the germ interface behave as follows:
- [`nsimples`](@ref) is the order of ``W``, computed without enumerating ``W`` using the formula ``|W| = ∏ (eᵢ + 1)``; the exponents ``eᵢ`` of the irreducible components are deduced from the heights of the positive roots (by a theorem of Kostant, the number of exponents that are at least ``k`` is the number of positive roots of height ``k``);
- [`nindexed`](@ref) is the number of simples that have been indexed so far;
- [`simples`](@ref), the list of all simples, is not defined.

A query on the germ may lead to new simples being indexed: a `CoxeterGerm` must not be queried from several threads at once. Two `CoxeterGerm`s are equal only if they are identical, since their indices depend on the history of their queries. The matrix `C` and its transpose give germs of the same monoid, since the Weyl groups of dual root systems are equal.
"""
struct CoxeterGerm{n} <: AbstractGerm
    # The root system is computed at construction. The roots have the indices 1:2N, as follows: the positive roots are in 1:N (the simple roots are in 1:n, then the other roots in n+1:N by increasing height), and the negative roots are in N+1:2N (N + k is the opposite of the root k).
    cartan::Matrix{Int}                      # the Cartan matrix
    npositive::Int                           # the number N of positive roots
    coords::Vector{NTuple{n, Int8}}          # coords[r]: coordinates of the root r in the basis of the simple roots
    heights::Vector{Int16}                   # heights[r]: height of the root r (negative for a negative root)
    root_index::Dict{NTuple{n, Int8}, Int16} # dictionary mapping the coordinates of a root to its index
    reflect::Vector{Vector{Int16}}           # reflect[i][r]: index of the root sᵢ(r) (sᵢ = iᵗʰ simple reflection)
    coxeter::Matrix{Int}                     # coxeter[i, j] = the order mᵢⱼ of sᵢsⱼ
    order::Int                               # the number |W| of simples
    # Information about the simples indexed so far:
    keys::Vector{NTuple{n, Int16}}           # keys[s + 1]: key of the simple s
    lengths::Vector{UInt8}                   # lengths[s + 1]: length of the simple s
    index::Dict{NTuple{n, Int16}, Int32}     # dictionary mapping the key of a simple to its index
    lcm_memo::Dict{Tuple{Int32, Int32}, NTuple{2, Int32}}  # dictionary mapping (ω, a) to (ω ∨ a, ω \ (ω ∨ a))
end

"""
    nindexed(G::CoxeterGerm)

Returns the number of simples indexed so far by the lazy germ `G`. This number never decreases.
"""
function nindexed end

function CoxeterGerm(C::AbstractMatrix{<:Integer})
    n = size(C, 1)
    size(C) == (n, n) && n >= 1 || throw(ArgumentError("CoxeterGerm: the Cartan matrix must be a square matrix"))
    n <= 64 || throw(ArgumentError("CoxeterGerm: the rank $n is larger than 64 (not supported yet)"))
    return _coxeter_germ(Val(n), Matrix{Int}(C))
end

function _coxeter_germ(::Val{n}, C::Matrix{Int}) where {n}
    for i ∈ 1:n, j ∈ 1:n
        if i == j
            C[i, i] == 2 || throw(ArgumentError("CoxeterGerm: invalid diagonal entry (C[$i, $i] = $(C[i, i]) ≠ 2)"))
        else
            C[i, j] <= 0 && (C[i, j] == 0) == (C[j, i] == 0) ||
                throw(ArgumentError("CoxeterGerm: not a Cartan matrix at ($i, $j)"))
        end
    end
    m = [i == j ? 1 : _coxeter_order(C[i, j] * C[j, i]) for i ∈ 1:n, j ∈ 1:n]
    # Positive roots computed by closure of the simple roots under the simple reflections:
    # sᵢ(β) = β − ⟨β, αᵢ^∨⟩ αᵢ with ⟨β, αᵢ^∨⟩ = Σⱼ C[i, j] βⱼ.
    simple = [ntuple(k -> k == i ? 1 : 0, n) for i ∈ 1:n]
    seen = Set(simple)
    queue = copy(simple)
    head = 1
    while head <= length(queue)
        β = queue[head]
        head += 1
        for i ∈ 1:n
            β == simple[i] && continue
            c = sum(C[i, j] * β[j] for j ∈ 1:n)
            γ = ntuple(k -> k == i ? β[k] - c : β[k], n)
            all(>=(0), γ) && !(γ ∈ seen) || continue
            push!(seen, γ)
            push!(queue, γ)
            length(queue) <= 10_000 ||
                throw(ArgumentError("CoxeterGerm: more than 10 000 positive roots (Coxeter group possibly not of finite type)"))
        end
    end
    others = sort!(setdiff(queue, simple); by = β -> (sum(β), β))
    positive = vcat(simple, others)
    N = length(positive)
    maximum(maximum(abs, β) for β ∈ positive) <= typemax(Int8) ||
        throw(ArgumentError("CoxeterGerm: root coordinates too large"))
    coords = [ntuple(k -> Int8(β[k]), n) for β ∈ vcat(positive, [map(-, β) for β ∈ positive])]
    heights = Int16[sum(Int, c) for c ∈ coords]
    root_index = Dict{NTuple{n, Int8}, Int16}(c => Int16(r) for (r, c) ∈ enumerate(coords))
    reflect = [Int16[_root_of(root_index, _reflection(C, i, coords[r], Val(n))) for r ∈ 1:(2N)] for i ∈ 1:n]
    order = _weyl_order(C, positive)
    identity_key = ntuple(j -> Int16(j), Val(n))
    G = CoxeterGerm{n}(C, N, coords, heights, root_index, reflect, m, order,
                       [identity_key], UInt8[0], Dict(identity_key => Int32(0)),
                       Dict{Tuple{Int32, Int32}, NTuple{2, Int32}}())
    for i ∈ 1:n
        _register!(G, ntuple(j -> reflect[i][j], Val(n)), 1) == i ||
            throw(ArgumentError("CoxeterGerm: two simple reflections coincide"))
    end
    return G
end

function _coxeter_order(p)
    p == 0 && return 2
    p == 1 && return 3
    p == 2 && return 4
    p == 3 && return 6
    throw(ArgumentError("CoxeterGerm: Cᵢⱼ·Cⱼᵢ = $p is not 0, 1, 2 or 3 (not of finite crystallographic type)"))
end

_reflection(C, i, β::NTuple{n}, ::Val{n}) where {n} =
    (c = sum(C[i, j] * β[j] for j ∈ 1:n); ntuple(k -> k == i ? β[k] - c : β[k], Val(n)))

function _root_of(root_index, v)
    r = get(root_index, map(Int8, v), Int16(0))
    r == 0 && throw(ArgumentError("CoxeterGerm: $v is not a root"))
    return r
end

# Computation of |W| from the exponents of each irreducible component: the dual partition of the numbers of positive roots of each height (Kostant), degrees = exponents + 1
function _weyl_order(C, positive)
    n = size(C, 1)
    component = collect(1:n)
    root(i) = component[i] == i ? i : (component[i] = root(component[i]))
    for i ∈ 1:n, j ∈ 1:n
        i != j && C[i, j] != 0 && (component[root(i)] = root(j))
    end
    order = big(1)
    for r ∈ unique(root(i) for i ∈ 1:n)
        heights = [sum(β) for β ∈ positive if root(findfirst(!iszero, β)) == r]
        counts = [count(==(k), heights) for k ∈ 1:maximum(heights)]
        rank = counts[1]
        exponents = [count(>=(j), counts) for j ∈ 1:rank]
        order *= prod(big.(exponents) .+ 1)
    end
    order <= typemax(Int) || throw(ArgumentError("CoxeterGerm: |W| = $order too large"))
    return Int(order)
end

# -------- #
# Indexing #
# -------- #

function _register!(G::CoxeterGerm{n}, k::NTuple{n, Int16}, ℓ::Integer) where {n}
    id = get(G.index, k, Int32(-1))
    id >= 0 && return id
    m = length(G.keys)
    m < typemax(Int32) || throw(ArgumentError("CoxeterGerm: too many simples (more than typemax(Int32))"))
    ℓ <= 255 || throw(ArgumentError("CoxeterGerm: length $ℓ larger than 255"))
    push!(G.keys, k)
    push!(G.lengths, UInt8(ℓ))
    G.index[k] = Int32(m)
    return Int32(m)
end

_key(G::CoxeterGerm, s::Integer) = G.keys[Int(s) + 1]

# Returns the key of σ·a, for an atom a, whose iᵗʰ entry is (i^σ)^a
_right_atom(G::CoxeterGerm, k::NTuple, a::Integer) = map(r -> G.reflect[a][r], k)

# Returns the key of a·σ, for an atom a, whose iᵗʰ entry is the index of the root σ(αᵢ − ⟨αᵢ, αₐ^∨⟩ αₐ)
function _left_atom(G::CoxeterGerm{n}, k::NTuple{n, Int16}, a::Integer) where {n}
    ca = G.coords[k[a]]
    return ntuple(Val(n)) do j
        c = G.cartan[a, j]
        cj = G.coords[k[j]]
        G.root_index[ntuple(i -> Int8(cj[i] - c * ca[i]), Val(n))]
    end
end

# Returns the key of σ·τ, whose iᵗʰ entry is (i^σ)^τ
function _product_key(G::CoxeterGerm{n}, kσ::NTuple{n, Int16}, kτ::NTuple{n, Int16}) where {n}
    return ntuple(Val(n)) do j
        c = G.coords[kσ[j]]
        v = ntuple(i -> sum(Int(c[l]) * G.coords[kτ[l]][i] for l ∈ 1:n), Val(n))
        G.root_index[map(Int8, v)]
    end
end

# Returns the length of the element of key k, i.e. the number of positive roots sent to negative roots
function _length_of(G::CoxeterGerm{n}, k::NTuple{n, Int16}) where {n}
    h = map(r -> Int(G.heights[r]), k)
    ℓ = 0
    for r ∈ 1:G.npositive
        β = G.coords[r]
        sum(Int(β[l]) * h[l] for l ∈ 1:n) < 0 && (ℓ += 1)
    end
    return ℓ
end

# --------- #
# Interface #
# --------- #

natoms(G::CoxeterGerm{n}) where {n} = n
nsimples(G::CoxeterGerm) = G.order
nindexed(G::CoxeterGerm) = length(G.keys)
Base.length(G::CoxeterGerm, s::Integer) = Int(G.lengths[Int(s) + 1])

# The first line is counted only by some compiled instances in the coverage of Julia
function left_descents(G::CoxeterGerm{n}, s::Integer) where {n}  # COV_EXCL_LINE
    k = _key(G, s)
    N = G.npositive
    return StaticBitSet{1}(i for i ∈ 1:n if k[i] > N)
end

function product(G::CoxeterGerm{n}, s::Integer, t::Integer) where {n}
    x, y = Int32(s), Int32(t)
    iszero(y) && (_key(G, x); return x)
    iszero(x) && (_key(G, y); return y)
    ℓ = length(G, x) + length(G, y)
    k = y <= n ? _right_atom(G, _key(G, x), y) : _product_key(G, _key(G, x), _key(G, y))
    id = get(G.index, k, Int32(-1))
    if id >= 0
        return length(G, id) == ℓ ? id : nothing
    end
    return _length_of(G, k) == ℓ ? _register!(G, k, ℓ) : nothing
end

# Returns the smallest left descent of the element of key k, and 0 for the identity
# Uses a loop rather than findfirst with a closure, which would box a key reassigned in the callers' loops
@inline function _first_descent(k::NTuple{n, Int16}, N) where {n}
    for i ∈ 1:n
        k[i] > N && return i
    end
    return 0
end

# Returns the right complement s \ t if s ≼ t, and nothing otherwise
# Computed by induction on the smallest word representing s, using the following fact:
# If a is the smallest left descent of s, then s ≼ t if, and only if, a ≼ t and a \ s ≼ a \ t, and, in that case, s \ t = (a \ s) \ (a \ t)
# The induction is unrolled as a loop on the keys of s and t, and only the final result is indexed in the germ, not the intermediate complements a \ s and a \ t
function ldiv(G::CoxeterGerm{n}, s::Integer, t::Integer) where {n}
    x, y = Int32(s), Int32(t)
    kx = _key(G, x)
    iszero(x) && (_key(G, y); return y)
    x == y && return Int32(0)
    ℓx, ℓy = length(G, x), length(G, y)
    ℓx < ℓy || return nothing
    ky = _key(G, y)
    N = G.npositive
    for _ ∈ 1:ℓx
        a = _first_descent(kx, N)
        ky[a] > N || return nothing         # case a ⋠ y
        kx = _left_atom(G, kx, a)
        ky = _left_atom(G, ky, a)
    end
    return _register!(G, ky, ℓy - ℓx)
end

# Returns the smallest word representing s
# Computed on the keys, without indexing any simple
function word(G::CoxeterGerm{n}, s::Integer) where {n}
    k = _key(G, s)
    N = G.npositive
    w = Vector{Int32}(undef, length(G, s))
    for i ∈ eachindex(w)
        a = _first_descent(k, N)
        w[i] = a
        k = _left_atom(G, k, a)
    end
    return w
end

# Tests whether s is smaller than t for the lexicographic order on their smallest words
# Computed on the keys, without indexing any simple
function isless_lex(G::CoxeterGerm{n}, s::Integer, t::Integer) where {n}
    kx, ky = _key(G, s), _key(G, t)
    e = G.keys[1]
    N = G.npositive
    while true
        kx == ky && return false
        ky == e && return false
        kx == e && return true
        a = _first_descent(kx, N)
        b = _first_descent(ky, N)
        a == b || return a < b
        kx = _left_atom(G, kx, a)
        ky = _left_atom(G, ky, b)
    end
end

# The first line is counted only by some compiled instances in the coverage of Julia
function lcm_atom(G::CoxeterGerm{n}, ω::Integer, a::Integer) where {n}  # COV_EXCL_LINE
    1 <= a <= n || throw(BoundsError(1:n, a))
    x = Int32(ω)
    _key(G, x)
    m, τ = get!(G.lcm_memo, (x, Int32(a))) do
        m = _lcm(G, x, Int32(a))
        (m, ldiv(G, x, m)::Int32)
    end
    return (lcm = m, complement = τ)
end

# Returns the right lcm of the simples x and y
# Computed by induction, from the lcms of pairs of atoms a ∨ b = a(bab…), , where bab… is the alternating word of length mₐ_b − 1
function _lcm(G::CoxeterGerm{n}, x::Int32, y::Int32) where {n}
    is_left_divisor(G, y, x) && return x
    is_left_divisor(G, x, y) && return y
    if y <= n                                           # an atom a = y, a ⋠ x
        a = y
        b = Int32(first(left_descents(G, x)))           # x = b·x′, b ≠ a
        x′ = ldiv(G, b, x)::Int32
        c = _alternating(G, a, b, G.coxeter[a, b] - 1)  # b ∨ a = b·c
        return product(G, b, _lcm(G, x′, c))::Int32
    end
    y₁ = Int32(first(left_descents(G, y)))              # y = y₁·y′
    y′ = ldiv(G, y₁, y)::Int32
    z = _lcm(G, x, y₁)                                  # x ∨ y = (x ∨ y₁) ∨ y
    z′ = ldiv(G, y₁, z)::Int32
    return product(G, y₁, _lcm(G, z′, y′))::Int32
end

# The simple aba… of length `len`
function _alternating(G::CoxeterGerm, a::Int32, b::Int32, len::Integer)
    s = Int32(0)
    for i ∈ 1:len
        s = product(G, s, isodd(i) ? a : b)::Int32
    end
    return s
end

opposite(G::CoxeterGerm) = CoxeterGerm(G.cartan)

Base.show(io::IO, G::CoxeterGerm{n}) where {n} =
    print(io, "CoxeterGerm of rank ", n, ", ", nindexed(G), " of ", nsimples(G), " simples indexed")
