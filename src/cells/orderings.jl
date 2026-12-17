####################################
# Orderings of the lcm resolutions #
####################################

# The preorders on the right lcms with the atoms, which, together with the order of the atoms at the root, determine the generating cells of the resolution and their matching

"""
    AbstractLCMPreorder

The abstract type of the preorders of an [`LCMOrdering`](@ref). Such a preorder gives, for every simple ``ω``, a total preorder on the right lcms ``ω ∨ α`` of ``ω`` with the atoms ``α`` that do not left-divide ``ω``. These right lcms are seen as elements of the interval ``[ω, Δ]``, that is, through their right complements ``ω \\backslash (ω ∨ α)``.

A preorder is given by the function [`precedes`](@ref)`(preorder, G, ω, x, y)`, where `x` and `y` are results of [`lcm_atom`](@ref)`(G, ω, α)`: this function tests whether `x` strictly precedes `y`. It must define a strict weak order on these results, that is, a relation that is irreflexive and transitive, and whose incomparability relation is also transitive. Two results such that neither precedes the other are *tied* (the construction of the lcm resolution then keeps the inherited order between them).

The preorder is *compatible with divisibility* at ``ω`` if, for all atoms ``α`` and ``β`` that do not left-divide ``ω``, the strict left divisibility ``ω ∨ α ≺ ω ∨ β`` implies that ``ω ∨ α`` strictly precedes ``ω ∨ β``. With a preorder that is compatible with divisibility, the construction keeps exactly one atom for each minimal right lcm, which gives the reduced construction (see [`extends_divisibility`](@ref)).

GarsideHomology provides three preorders: [`ComplementDeglex`](@ref) (the default), [`TrivialPreorder`](@ref) and [`FunctionPreorder`](@ref). A new preorder is defined as a subtype of `AbstractLCMPreorder` with a method of `precedes`.
"""
abstract type AbstractLCMPreorder end

"""
    precedes(preorder::AbstractLCMPreorder, G::AbstractGerm, ω::Integer, x, y) -> Bool

Tests whether `x` strictly precedes `y` for `preorder` at the simple `ω`. Here, `x` and `y` are results `(lcm = ω ∨ α, complement = ω \\ (ω ∨ α))` of [`lcm_atom`](@ref)`(G, ω, α)`, for atoms `α` that do not left-divide `ω`.
"""
function precedes end

"""
    ComplementDeglex() <: AbstractLCMPreorder

The concrete type of the preorder that compares the right lcms by the deglex order of their right complements: `x` strictly precedes `y` if [`isless_deglex`](@ref)`(G, x.complement, y.complement)` holds, that is, if the right complement of `x` is shorter than that of `y`, or if they have the same length and the representative word of the first one is smaller in the lexicographic order. This is the default preorder of an [`LCMOrdering`](@ref).

Since the lengths are additive, that is, ``ℓ(ω ∨ α) = ℓ(ω) + ℓ(ω \\backslash (ω ∨ α))`` holds, this preorder is compatible with divisibility (see [`AbstractLCMPreorder`](@ref)). Two atoms are tied only if they have the same right lcm with ``ω``, so that the inherited order only chooses which atom represents this right lcm. This preorder gives the reduced lcm resolution.

At the identity, the right complements are the atoms themselves, so that two distinct atoms are never tied: with this preorder, the order of the root has no effect on the generating cells (see [`LCMOrdering`](@ref)).

Comparing the right lcms themselves in the deglex order would not be appropriate: the smallest representative word of ``ω ∨ α`` often starts with ``α``, so that this order would follow the order of the atoms, rather than the structure of the interval ``[ω, Δ]``.
"""
struct ComplementDeglex <: AbstractLCMPreorder end

precedes(::ComplementDeglex, G::AbstractGerm, ω::Integer, x, y) =
    isless_deglex(G, x.complement, y.complement)

"""
    TrivialPreorder() <: AbstractLCMPreorder

The concrete type of the preorder in which all the right lcms are tied, so that the construction keeps the order of the root everywhere. If `atoms` lists the atoms in increasing order, then `LCMOrdering(TrivialPreorder(); root_order = atoms)` gives the order resolution of Dehornoy and Lafont for this order. This preorder is compatible with divisibility only at the simples ``ω`` such that no two right lcms ``ω ∨ α`` and ``ω ∨ β`` satisfy ``ω ∨ α ≺ ω ∨ β``.
"""
struct TrivialPreorder <: AbstractLCMPreorder end

# Called by the tests, but each call is replaced by the constant false by the compiler, so that the coverage of Julia never counts the line
precedes(::TrivialPreorder, G::AbstractGerm, ω::Integer, x, y) = false  # COV_EXCL_LINE

"""
    FunctionPreorder(lt) <: AbstractLCMPreorder

The concrete type of the preorders given by a function: `x` strictly precedes `y` if `lt(G, ω, x, y)` holds, where the function `lt` must return a `Bool` and define a strict weak order (see [`AbstractLCMPreorder`](@ref)). This type is meant for exploring other preorders; for example, the lexicographic order of the right complements is given by `FunctionPreorder((G, ω, x, y) -> GarsideHomology.isless_lex(G, x.complement, y.complement))`.

A preorder that is not compatible with divisibility may give a resolution that is not reduced. The resulting resolution should then be checked, for example by [`certify`](@ref), which checks that ``d² = 0`` holds and checks the Euler characteristic of each weight.
"""
struct FunctionPreorder{F} <: AbstractLCMPreorder
    lt::F
end

precedes(P::FunctionPreorder, G::AbstractGerm, ω::Integer, x, y) = P.lt(G, ω, x, y)::Bool

# --------- #
# Orderings #
# --------- #

"""
    LCMOrdering(preorder::AbstractLCMPreorder = ComplementDeglex(); root_order = nothing)

The concrete type of the orderings of lcm resolutions. An lcm ordering contains the data that determine the generating cells of the lcm resolution of a germ and their matching:
- a preorder on the right lcms with the atoms (see [`AbstractLCMPreorder`](@ref));
- the *order of the root*, a total order on the atoms, given by the keyword argument `root_order` as the list of the atoms in increasing order, which must be a permutation of `1:N` (the default value `nothing` stands for the order `1:N` of the atoms in the germ).

The generating cells are built as a tree, by induction on the degree (see [`CellTree`](@ref)). Each generating cell ``x`` comes with a list of *admissible atoms*, in the *inherited order*: for the generating cell of degree ``0``, this list contains all the atoms, in the order of the root. If ``x`` has weight ``ω`` and admissible atoms ``α_1, …, α_k``, in the inherited order, then the children of ``x`` are obtained as follows:
1. the list ``α_1, …, α_k`` is sorted by the preorder at ``ω``, tied atoms keeping the inherited order; let ``γ_1, …, γ_k`` be the sorted list;
1. the atom ``γ_j`` is kept if no atom ``γ_i`` with ``i < j`` left-divides ``ω ∨ γ_j``;
1. if ``β_1, …, β_m`` are the kept atoms, in that order, then, for every ``1 ≤ j ≤ m``, the atom ``β_j`` gives a child of ``x`` of weight ``ω ∨ β_j``, whose last letter is the right complement ``ω \\backslash (ω ∨ β_j)``, and whose admissible atoms are ``β_1, …, β_{j-1}``, in that order.

The same data determine the matching of the chains of the Garside complex used by the projection (see [`lcm_splitting`](@ref)).

The two main lcm orderings are:
- `LCMOrdering()`, the default, which gives the reduced lcm resolution (see [`ComplementDeglex`](@ref));
- `LCMOrdering(TrivialPreorder(); root_order = atoms)`, which gives the order resolution of Dehornoy and Lafont for the order on the atoms given by `atoms` (see [`TrivialPreorder`](@ref)).

The order of the root is only used at step 1 for the generating cell of degree ``0``, where it orders the atoms that are tied by the preorder at the identity. The lists of admissible atoms of the other generating cells inherit their order from the comparisons made at the previous degrees. In particular:
- with `TrivialPreorder`, all the atoms are tied at every simple, and the order of the root is kept everywhere;
- with `ComplementDeglex`, two distinct atoms are never tied at the identity, since the right complements are then the atoms themselves, compared in the order `1:N` of the atoms in the germ: hence the order of the root has no effect on the generating cells.
"""
struct LCMOrdering{P <: AbstractLCMPreorder}
    preorder::P
    root_order::Union{Nothing, Vector{Int32}}
    function LCMOrdering{P}(preorder::P, root_order) where {P <: AbstractLCMPreorder}
        return new{P}(preorder, root_order === nothing ? nothing : _permutation(root_order))
    end
end

LCMOrdering(preorder::P = ComplementDeglex(); root_order = nothing) where {P <: AbstractLCMPreorder} =
    LCMOrdering{P}(preorder, root_order)

# Returns the list p as a vector of Int32, after checking that it is a permutation of 1:n (throws an ArgumentError otherwise)
function _permutation(p)
    q = Int32[]
    for x ∈ p
        x isa Integer || throw(ArgumentError("LCMOrdering: root_order contains $x, which is not an integer"))
        push!(q, Int32(x))
    end
    sort(q) == 1:length(q) ||
        throw(ArgumentError("LCMOrdering: root_order = $(Int.(q)) is not a permutation of 1:$(length(q))"))
    return q
end

# Returns the atoms of G in the order of the root of the ordering S
function _root_order(S::LCMOrdering, G::AbstractGerm)
    N = natoms(G)
    S.root_order === nothing && return collect(Int32(1):Int32(N))
    length(S.root_order) == N ||
        throw(ArgumentError("LCMOrdering: root_order has $(length(S.root_order)) atoms, but the germ has $N atoms"))
    return copy(S.root_order)
end

Base.:(==)(S::LCMOrdering, T::LCMOrdering) = S.preorder == T.preorder && S.root_order == T.root_order
Base.hash(S::LCMOrdering, h::UInt) = hash(S.root_order, hash(S.preorder, hash(:LCMOrdering, h)))

function Base.show(io::IO, S::LCMOrdering)
    print(io, "LCMOrdering(")
    show(io, S.preorder)
    S.root_order === nothing || print(io, "; root_order = ", Int.(S.root_order))
    print(io, ")")
end

# ------------------------------- #
# Compatibility with divisibility #
# ------------------------------- #

"""
    extends_divisibility(preorder::AbstractLCMPreorder, G::AbstractGerm, ωs = _simple_indices(G)) -> Bool

Tests whether `preorder` is compatible with divisibility (see [`AbstractLCMPreorder`](@ref)) at every simple `ω` of `ωs` (by default, all the simples of `G`), that is, whether, for all atoms ``α`` and ``β`` that do not left-divide ``ω``, the strict left divisibility ``ω ∨ α ≺ ω ∨ β`` implies that ``ω ∨ α`` strictly precedes ``ω ∨ β``.

If the preorder of an ordering is compatible with divisibility, then the construction keeps exactly one atom for each minimal right lcm. The test does not depend on the tree of the construction: a preorder that is not compatible with divisibility may still give a reduced resolution, if the pairs of atoms that break the condition never appear in the same list of admissible atoms.

The test is computed by brute force, with ``N^2`` comparisons for each simple, where ``N`` is the number of atoms; it is meant for developers. For a lazy germ, whose simples are not all indexed, the simples to test must be given as `ωs`.
"""
function extends_divisibility(P::AbstractLCMPreorder, G::AbstractGerm, ωs = _simple_indices(G))
    N = natoms(G)
    for ω ∈ ωs
        D = left_descents(G, ω)
        for a ∈ 1:N
            a ∈ D && continue
            x = lcm_atom(G, ω, a)
            for b ∈ 1:N
                (b == a || b ∈ D) && continue
                y = lcm_atom(G, ω, b)
                # ω ∨ a ≼ ω ∨ b if, and only if, a ≼ ω ∨ b, since ω ≼ ω ∨ b
                x.lcm != y.lcm && a ∈ left_descents(G, y.lcm) || continue
                precedes(P, G, ω, x, y) || return false
            end
        end
    end
    return true
end
