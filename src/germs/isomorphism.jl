#########################
# Isomorphisms of germs #
#########################

"""
    germ_isomorphism(G::AbstractGerm, H::AbstractGerm; limit::Integer = 10^6)
        -> Union{Vector{Int32}, Nothing}

If the germs `G` and `H` are isomorphic, returns an isomorphism `φ` from `G` to `H`, given by the images of the atoms: `φ[α]` is the atom of `H` that is the image of the atom `α` of `G`. Returns `nothing` otherwise.

An isomorphism of germs is a bijection ``φ`` from the atoms of `G` to the atoms of `H` that extends to a bijection between their simples, and such that the following holds: for every simple ``σ`` and every atom ``α`` of `G`, the product ``σα`` is a simple of `G` if, and only if, ``φ(σ)φ(α)`` is a simple of `H`, and in that case ``φ(σα) = φ(σ)φ(α)`` holds. Such an isomorphism preserves the lengths, the left divisibility, the right complements, the right lcms and the Garside elements.

The search of an isomorphism proceeds by backtracking. For an atom ``α`` of `G`, let ``r(α)`` be the number of atoms ``β`` such that ``αβ`` is a simple of `G`, and ``l(α)`` the number of atoms ``β`` such that ``βα`` is a simple of `G`; the same notations are used in `H`. The atoms of `G` are ordered as ``α_1, …, α_N`` by decreasing ``r(α)``, and by increasing index in case of a tie.

For ``1 ≤ t ≤ N``, an injective map ``φ`` from ``\\{α_1, …, α_t\\}`` to the atoms of `H` is a *partial isomorphism* if the following conditions hold for all atoms ``α``, ``β``, ``γ`` and ``δ`` in ``\\{α_1, …, α_t\\}``:
- ``r(φ(α)) = r(α)`` and ``l(φ(α)) = l(α)``;
- ``αβ`` is a simple of `G` if, and only if, ``φ(α)φ(β)`` is a simple of `H`;
- if ``αβ`` and ``γδ`` are simples of `G`, then ``αβ = γδ`` holds if, and only if, ``φ(α)φ(β) = φ(γ)φ(δ)`` holds.

At step ``t``, the search starts from a partial isomorphism ``φ`` on ``\\{α_1, …, α_{t-1}\\}``, and tries the atoms of `H` that are not images yet as possible values for ``φ(α_t)``, in increasing order. For each possible value that extends ``φ`` to a partial isomorphism on ``\\{α_1, …, α_t\\}``, the search goes on to step ``t + 1``; if step ``t + 1`` fails, the next possible value for ``φ(α_t)`` is tried; if no possible value remains, step ``t`` fails, and the search comes back to step ``t - 1``. At step ``N``, instead of going on to a step ``N + 1``, the search checks whether ``φ`` extends to an isomorphism of germs, by computing the images of the simples by induction on their length, using ``φ(σα) = φ(σ)φ(α)``: if it does, ``φ`` is returned; otherwise, the next possible value of ``φ(α_N)`` is tried. If step ``1`` fails, the germs are not isomorphic, and `nothing` is returned.

The keyword argument `limit`, which must be at least 1, bounds the number of trials, i.e. the total number of possible images ``φ(α_t)`` tested for all atoms ``α_t``. When the limit is reached, an `ArgumentError` is thrown, so that the result `nothing` always means that the germs are not isomorphic.

If `G` and `H` have different numbers of atoms or of simples, the function returns `nothing` without search. Otherwise, the computation uses products of simples of `G` and `H` with atoms; as a consequence, for a lazy germ such as a [`CoxeterGerm`](@ref), all the simples may get indexed during the search.
"""
function germ_isomorphism(G::AbstractGerm, H::AbstractGerm; limit::Integer = 10^6)
    limit >= 1 || throw(ArgumentError("germ_isomorphism: the limit must be at least 1 (limit = $limit)"))
    N = natoms(G)
    (natoms(H) == N && nsimples(G) == nsimples(H)) || return nothing
    PG, PH = _atom_products(G), _atom_products(H)
    rightG, rightH = _defined_counts(PG, 2), _defined_counts(PH, 2)
    leftG, leftH = _defined_counts(PG, 1), _defined_counts(PH, 1)
    order = sortperm(rightG; rev = true)  # stable sort: the smaller index first in case of a tie
    search = _IsomorphismSearch(PG, PH, rightG, rightH, leftG, leftH, order,
                                zeros(Int32, N), falses(N), zeros(Int32, nsimples(G)),
                                zeros(Int32, nsimples(H)), Int32[], 0, Int(limit))
    _place_atom!(search, G, H, 1) || return nothing
    return search.φ
end

# Returns the matrix P of the products of two atoms: P[a, b] = ab if it is a simple, and -1 otherwise
function _atom_products(G::AbstractGerm)
    N = natoms(G)
    P = fill(Int32(-1), N, N)
    for a ∈ 1:N, b ∈ 1:N
        p = product(G, a, b)
        p === nothing || (P[a, b] = p)
    end
    return P
end

# Returns the vector whose entry a is the number of atoms b such that the product ab (dims = 2) or ba (dims = 1) is a simple
_defined_counts(P::Matrix{Int32}, dims::Integer) = vec(count(>=(0), P; dims))

# State of the backtracking search of germ_isomorphism
mutable struct _IsomorphismSearch
    # The value 0 marks an image that is not set yet (no confusion is possible with the identity, which cannot be the image of an atom or of a simple of length 2)
    # At step t of the search, the atoms order[1:t-1] are the "placed" atoms, that is, the atoms whose images are chosen, and φ restricted to them is a partial isomorphism (see germ_isomorphism)
    PG::Matrix{Int32}        # products of two atoms of G (see _atom_products)
    PH::Matrix{Int32}        # products of two atoms of H
    rightG::Vector{Int}      # rightG[a]: number of atoms b such that ab is a simple of G
    rightH::Vector{Int}      # rightH[b]: the same in H
    leftG::Vector{Int}       # leftG[a]: number of atoms b such that ba is a simple of G
    leftH::Vector{Int}       # leftH[b]: the same in H
    order::Vector{Int}       # the atoms of G, in the order in which they are placed
    φ::Vector{Int32}         # φ[a]: image of the atom a of G
    used::BitVector          # used[b]: whether the atom b of H is the image of an atom of G
    image::Vector{Int32}     # image[σ + 1]: image of the simple σ of length 2 of G
    preimage::Vector{Int32}  # preimage[τ + 1]: preimage of the simple τ of length 2 of H
    added::Vector{Int32}     # the simples of length 2 of G whose images were set, in order (for undoing)
    trials::Int              # number of trials so far
    limit::Int               # maximal number of trials
end

# Places the atoms order[t:end], assuming that the atoms order[1:t-1] are already placed
# Returns true if an isomorphism extending the current placement is found (it is then in search.φ), and false otherwise
function _place_atom!(search::_IsomorphismSearch, G::AbstractGerm, H::AbstractGerm, t::Int)
    N = length(search.φ)
    t > N && return _extends_to_simples(search.φ, G, H)
    a = search.order[t]
    for b ∈ 1:N
        (search.used[b] || search.rightH[b] != search.rightG[a] ||
         search.leftH[b] != search.leftG[a]) && continue
        search.trials += 1
        search.trials > search.limit &&
            throw(ArgumentError("germ_isomorphism: search limit $(search.limit) reached"))
        mark = length(search.added)
        if _consistent!(search, a, b)
            search.φ[a] = b
            search.used[b] = true
            _place_atom!(search, G, H, t + 1) && return true
            search.φ[a] = 0
            search.used[b] = false
        end
        _undo!(search, mark)
    end
    return false
end

# Tests whether sending the atom a to the atom b gives a partial isomorphism (see germ_isomorphism), assuming that φ is a partial isomorphism on the placed atoms
# Only the products ac and ca need to be checked, for every placed atom c and for c = a; the new images of products are recorded in search.added
function _consistent!(search::_IsomorphismSearch, a::Int, b::Int)
    for c ∈ 1:length(search.φ)
        d = c == a ? b : Int(search.φ[c])
        d == 0 && continue
        _match!(search, search.PG[a, c], search.PH[b, d]) || return false
        _match!(search, search.PG[c, a], search.PH[d, b]) || return false
    end
    return true
end

# Tests whether the product x of G (-1 if it is not a simple) can be sent to the product y of H (-1 if it is not a simple), and records the image if it is new
function _match!(search::_IsomorphismSearch, x::Int32, y::Int32)
    (x < 0) == (y < 0) || return false
    x < 0 && return true
    current = search.image[x + 1]
    current != 0 && return current == y
    search.preimage[y + 1] != 0 && return false
    search.image[x + 1] = y
    search.preimage[y + 1] = x
    push!(search.added, x)
    return true
end

# Removes the images recorded in search.added after its first `mark` entries
function _undo!(search::_IsomorphismSearch, mark::Int)
    while length(search.added) > mark
        x = pop!(search.added)
        search.preimage[search.image[x + 1] + 1] = 0
        search.image[x + 1] = 0
    end
    return nothing
end

# Tests whether the bijection φ of the atoms extends to an isomorphism of germs ψ from G to H
# Computed by induction on the length, starting with ψ(1) = 1: for every simple σ of G and every atom a, the product σa must be a simple of G if, and only if, ψ(σ)φ(a) is a simple of H; in that case, ψ(σa) = ψ(σ)φ(a) must not depend on the choice of σ and a, and ψ must be injective
# The vector f stores ψ: f[σ + 1] = ψ(σ), or -1 if not computed yet
function _extends_to_simples(φ::Vector{Int32}, G::AbstractGerm, H::AbstractGerm)
    N = length(φ)
    f = fill(Int32(-1), nsimples(G))
    taken = falses(nsimples(H))
    f[one(G) + 1] = one(H)
    taken[one(H) + 1] = true
    layer, next = Int32[one(G)], Int32[]
    reached = 1
    while !isempty(layer)
        empty!(next)
        for σ ∈ layer, a ∈ 1:N
            p = product(G, σ, a)
            q = product(H, f[σ + 1], φ[a])
            (p === nothing) == (q === nothing) || return false
            p === nothing && continue
            if f[p + 1] >= 0
                f[p + 1] == q || return false
            else
                taken[q + 1] && return false
                f[p + 1] = q
                taken[q + 1] = true
                reached += 1
                push!(next, p)
            end
        end
        layer, next = next, layer
    end
    return reached == nsimples(G)
end
