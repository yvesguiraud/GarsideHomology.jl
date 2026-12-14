############################
# Germs of Garside monoids #
############################

"""
    AbstractGerm <: GarsideHomology.Complexes.AbstractMonoid

`AbstractGerm` is the supertype of the germs of Garside monoids, in the sense of [Dehornoy, Digne, Godelle, Krammer, Michel, *Foundations of Garside Theory* (2015), Chapter VI]. A germ contains the simples, fixing their indices, and operations on them: the partial product, the right complements and right lcms.

# Indices of the simples

In the germ, the simples are indexed by integers of type `Int32`: the identity has index `0`, and the atoms have the indices `1:N`. For a germ built from a monoid `M` produced by Chevie, the order of the atoms is that of `M.atoms`.

A tabulated germ indexes the simples in the deglex order of their smallest representative words (see [`word`](@ref)). Its last simple is always the Garside element Δ.

A lazy germ indexes the simples as it meets them, after the identity and the atoms.

# Properties of the germs

- *Homogeneity*: the atoms have length ``1``, every reduced word of a simple ``σ`` has length ``ℓ(σ)``, and ``ℓ(στ) = ℓ(σ) + ℓ(τ)`` holds when ``στ`` is simple.

- *Boundedness*: for a simple ``ω`` and an atom ``α``, the right lcm ``ω ∨ α`` exists, and it is a simple; if ``σ`` and ``τ`` are simples, with ``σ ≼ τ``, then ``σ \\backslash τ`` is simple; the simples are the divisors of ``Δ``.

- *Side convention*: `≼` stands for left divisibility, and the complements and lcms are right complements and right lcms (see function [`opposite`](@ref) to obtain the opposite convention).

- *Mutability*: a query in a lazy germ may add new elements to the list of known simples, so that concurrent queries are unsafe, unless the germ is documented as immutable.

# Interface

The functions of the interface fall into three groups:

- required for every germ: [`natoms`](@ref), `length(G, σ)` (a method of `Base.length`, which gives `ℓ(σ)`), [`product`](@ref), [`ldiv`](@ref), [`left_descents`](@ref), [`lcm_atom`](@ref) and [`opposite`](@ref);

- required for a germ whose simples are all indexed (a tabulated germ), and optional otherwise: [`nsimples`](@ref), and the internal method `GarsideHomology._simple_indices(G)`, which returns the range `Int32(0):Int32(nsimples(G) - 1)` and from which [`simples`](@ref) and [`elements`](@ref) are derived;

- derived, with a generic method that a germ may replace: `one(G)`, `isone(G, σ)`, [`atoms`](@ref), [`is_left_divisor`](@ref), [`word`](@ref), [`isless_lex`](@ref) and [`isless_deglex`](@ref).

The arguments that are simples accept any integer. Simples are returned as `Int32`, and lengths and counts as `Int`.

A germ is callable, as in `G(1, 2, 1)`, `G("121")`, or `G()`. The germ elements are returned as [`GermElement`](@ref)s.
"""
abstract type AbstractGerm <: AbstractMonoid end

# ------------------ #
# Required functions #
# ------------------ #

"""
    natoms(G::AbstractGerm) -> Int

Returns the number `N` of atoms of `G`. The atoms are the simples `1:N`.
"""
function natoms end

"""
    nsimples(G::AbstractGerm) -> Int

Returns the number of simples of `G`, including the identity. This number is defined for every tabulated germ, whose simples are the elements of the range `0:nsimples(G)-1`. For a lazy germ, the number is defined only if the germ can determine it without enumerating the simples.
"""
function nsimples end

# `_simple_indices` returns the range `Int32(0):Int32(nsimples(G) - 1)` of the indices of the simples of a tabulated germ. This is the internal method from which `simples(G)` and `elements(G)` are derived, and through which the simples are read. The function is never defined for a lazy germ.
function _simple_indices end

"""
    product(G::AbstractGerm, σ::Integer, τ::Integer) -> Union{Int32, Nothing}

Returns the simple `στ` if the product of the simples `σ` and `τ` is itself a simple, and `nothing` otherwise. When the product is known to exist, one can write `product(G, σ, τ)::Int32` to check that fact.
"""
function product end

"""
    ldiv(G::AbstractGerm, σ::Integer, τ::Integer) -> Union{Int32, Nothing}

If `σ ≼ τ`, returns the right complement `σ \\ τ` of `σ` in `τ`, that is, the simple `ω` such that `σω = τ`. Returns `nothing` otherwise (if `σ ⋠ τ`).
"""
function ldiv end

"""
    left_descents(G::AbstractGerm, σ::Integer) -> AbstractSet{Int}

Returns the set of atoms `α` such that `α ≼ σ` holds. The generic methods expect two properties of this set:
- it is iterated in increasing order, so that its first element is the smallest atom that left-divides `σ` (used by [`word`](@ref) and [`isless_lex`](@ref));
- its membership test `in` takes constant time (used by [`is_left_divisor`](@ref)).
The germs of the package, of type [`TableGerm`](@ref) or [`CoxeterGerm`](@ref), return a [`StaticBitSet`](@ref), which has both properties; another type of germ can return, for instance, a `BitSet`.
"""
function left_descents end

"""
    lcm_atom(G::AbstractGerm, ω::Integer, α::Integer) -> NamedTuple{(:lcm, :complement), NTuple{2, Int32}}

Returns the right lcm `ω ∨ α` of the simple `ω` and the atom `α`, together with the right complement `τ = ω \\ (ω ∨ α)`, that is, the simple `τ` such that `ωτ = ω ∨ α`. The result is the named tuple `(lcm = ω ∨ α, complement = τ)`; in the special case where `α ≼ ω` holds, the result is `(lcm = ω, complement = 0)`.
"""
function lcm_atom end

"""
    opposite(G::AbstractGerm)

Returns the germ of the opposite monoid `Mᵒᵖ`, which has the same atoms, in the same order, and the reversed product `x ·ᵒᵖ y = yx`. The left divisibility of `Mᵒᵖ` is the right divisibility of `M`, and its right complements and right lcms are the left complements and left lcms of `M`.
- If the simples of `G` are all indexed, the result is a tabulated germ, whose indices follow the deglex order of `Mᵒᵖ` (the words of `Mᵒᵖ` are the reversed words of `M`). For a tabulated germ `G`, `opposite(opposite(G)) == G` holds.
- For a lazy germ of a classical braid monoid, the result is a new lazy germ of the same monoid, since `B⁺(W)ᵒᵖ` is isomorphic to `B⁺(W)` by an isomorphism that fixes the atoms (the braid relations are palindromes).
"""
function opposite end

# ----------------- #
# Derived functions #
# ----------------- #

"""
    one(G::AbstractGerm) -> Int32

Returns the identity of (the monoid described by) `G`, which is the simple `0`.
"""
Base.one(::AbstractGerm) = Int32(0)

"""
    isone(G::AbstractGerm, σ::Integer) -> Bool

Tests whether the simple `σ` is the identity.
"""
Base.isone(::AbstractGerm, σ::Integer) = iszero(σ)

"""
    atoms(G::AbstractGerm)

Returns the atoms of `G`, as the range `Int32(1):Int32(natoms(G))`.
"""
atoms(G::AbstractGerm) = Int32(1):Int32(natoms(G))

"""
    is_left_divisor(G::AbstractGerm, σ::Integer, τ::Integer) -> Bool

Tests whether `σ ≼ τ` holds. The generic method calls [`ldiv`](@ref), unless one of the following cases applies: `σ` is the identity, `σ` is equal to `τ`, `σ` is an atom (it then uses [`left_descents`](@ref)), or `ℓ(σ)` is not smaller than `ℓ(τ)`.
"""
function is_left_divisor(G::AbstractGerm, σ::Integer, τ::Integer)
    iszero(σ) && return true
    σ == τ && return true
    σ <= natoms(G) && return Int(σ) in left_descents(G, τ)
    length(G, σ) < length(G, τ) || return false
    return ldiv(G, σ, τ) !== nothing
end

"""
    word(G::AbstractGerm, σ::Integer) -> Vector{Int32}

Returns the lexicographically smallest reduced word representing the simple `σ`. If `σ` is the identity, the result is the empty vector. Otherwise, the result is obtained by taking the smallest left descent `α` of `σ` (i.e. the smallest atom that left-divides `σ`), and then repeating the process on the right complement of `α` in `σ`, until the identity is reached.
"""
function word(G::AbstractGerm, σ::Integer)
    n = length(G, σ)
    w = Vector{Int32}(undef, n)
    τ = Int32(σ)
    for k in 1:n
        D = left_descents(G, τ)
        isempty(D) && throw(ArgumentError("simple $τ of length > 0 without left descent"))
        a = Int32(first(D))
        w[k] = a
        τ = ldiv(G, a, τ)::Int32
    end
    iszero(τ) || throw(ArgumentError("length($σ) = $n, but $n left divisions leave the simple $τ"))
    return w
end

"""
    isless_lex(G::AbstractGerm, σ::Integer, τ::Integer) -> Bool

Tests whether `word(G, σ)` is lexicographically smaller than `word(G, τ)`. The generic method compares the words letter by letter, without allocating: it does not compute the whole words, only the left descents and the right complements until the result is reached.

Tabulated germs precompute the lexicographic rank of the words `word(G, σ)`, for all simples `σ`, at construction: their specific `isless_lex` method just compares those ranks.
"""
function isless_lex(G::AbstractGerm, σ::Integer, τ::Integer)
    x, y = Int32(σ), Int32(τ)
    while true
        x == y && return false
        iszero(y) && return false
        iszero(x) && return true
        a = Int32(first(left_descents(G, x)))
        b = Int32(first(left_descents(G, y)))
        a == b || return a < b
        x = ldiv(G, a, x)::Int32
        y = ldiv(G, b, y)::Int32
    end
end

"""
    isless_deglex(G::AbstractGerm, σ::Integer, τ::Integer) -> Bool

Tests whether `word(G, σ)` is smaller for the degree-lexicographic (deglex) order than `word(G, τ)`: the deglex order first compares the lengths, and then uses the lexicographic order [`isless_lex`](@ref) on vectors of the same length.

Tabulated germs index the simples in the deglex order at construction: their specific `isless_deglex` method just compares the integers representing the simples.
"""
function isless_deglex(G::AbstractGerm, σ::Integer, τ::Integer)
    ℓσ, ℓτ = length(G, σ), length(G, τ)
    ℓσ == ℓτ || return ℓσ < ℓτ
    return isless_lex(G, σ, τ)
end

# _thread_safe(G) tells whether concurrent queries on G are safe: it is `true` only for a germ documented as immutable (see the method for TableGerm). Its methods are excluded from the coverage (COV_EXCL_LINE): the compiler replaces each call by its constant result, so that their lines are never counted as executed, although the tests use them.
_thread_safe(::AbstractGerm) = false  # COV_EXCL_LINE

# ----------------------------------- #
# Names of functions to compute germs #
# ----------------------------------- #

# Only the names of functions are declared here, so that they can be exported. The methods are added by the Chevie extension of the package.

"""
    germ(M::BraidMonoid)
    germ(M::DualBraidMonoid)

Returns the germ of the monoid `M`.

The methods are defined by the Chevie extension of the package: `M` can be either the braid monoid of a finite irreducible Coxeter group, or the dual braid monoid of a finite irreducible Coxeter group or of a well-generated irreducible complex reflection group.

The type of the computed germ depends on the number of simples:
- if it is at most 5·10⁵, the result is a tabulated germ ([`TableGerm`](@ref));
- otherwise, the result is a lazy germ ([`CoxeterGerm`](@ref)) for a braid monoid, and an `ArgumentError` for a dual braid monoid (lazy germs are not implemented yet for dual braid monoids).

If the other type of germ is needed, `TableGerm(M)` always computes the tabulated germ for `M`, while `CoxeterGerm(cartan(W))` always gives the lazy germ of `BraidMonoid(W)`.

    germ(W::FiniteCoxeterGroup)
    germ(W::PermRootGroup)

Returns the germ of the braid monoid of `W`, if `W` is encoded (in Chevie) as a finite Coxeter group, and throws an `ArgumentError` for another type of reflection group.

The methods are defined by the Chevie extension of the package. They compute `germ(BraidMonoid(W))` if `W` is a Coxeter group built by the Chevie functions `coxgroup` or `coxsym`, or by the function `crg` with an argument that gives a Coxeter group (such as `crg(23)` for `coxgroup(:H, 3)`). For another reflection group of Chevie (a `PermRootGroup`, such as `crg(4)`), `germ(W)` throws an `ArgumentError`; one should compute the germ of the dual braid monoid of `W` instead, using [`dual_germ`](@ref).
"""
function germ end

"""
    dual_germ(W::ReflectionGroup; c = nothing)

Returns the germ of the dual braid monoid of a finite irreducible Coxeter group or of a well-generated irreducible complex reflection group `W`, for the Coxeter element `c` given as a word in the generators of `W`.

The methods are added by the Chevie extension of the package: with Chevie loaded, `W` may be a finite Coxeter group (`coxgroup`) or a complex reflection group (`crg`). The same threshold as for [`germ`](@ref) applies.

The germ depends on `c` only up to isomorphism. By default (if `c = nothing`), the Coxeter element `c` is chosen as follows: the words obtained by taking the product of one copy of each generator of `W` are investigated, by increasing order for the lexicographic order (thus starting from `1:n` if `n` is the number of generators). The first product that is a Coxeter element is taken for `c` (to recognise such a `c`, we use Springer's criterion: `c` is a Coxeter element if, and only if, it is a regular element whose order is the Coxeter number ``h`` of `W`). For most of the tested groups `W`, the value `c = 1:n` is a Coxeter element; if another value is taken for `c`, a message displays it (e.g. `[1, 2, 4, 3]` for G₂₉); if no Coxeter element is found, an `ArgumentError` is thrown.

The dual braid monoid itself is not built by `dual_germ`: if `W` is a real reflection group, the simples of the dual braid monoid are found by the criterion of Brady and Watt; if `W` is a complex reflection group, they are found by computing the Hurwitz orbit of a reduced decomposition of `c` (see [`hurwitz_orbit`](@ref)). This leads to significant speedups for large complex reflection groups, for which computing the dual braid monoid in Chevie can be long (e.g. about 4 minutes for G₃₄), while `dual_germ(W)` takes a fraction of a second.

"""
function dual_germ end
