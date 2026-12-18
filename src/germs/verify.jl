########################################
# Verification and invariants of germs #
########################################

# For germs whose simples are all indexed: verification (the germ is well defined), counts of multichains, fingerprints, and Möbius function

# Calls f(ν) for each right multiple ν of ω (including ω), by increasing length: the multiples of length ℓ + 1 are obtained as right covers of the multiples of length ℓ
# Uses `marks` (one entry per simple) and `tag` to visit each multiple only once
function _foreach_multiple(f, G::AbstractGerm, ω::Int32, marks::Vector{Int32}, tag::Int32,
                           layer::Vector{Int32}, next::Vector{Int32})
    N = natoms(G)
    empty!(layer)
    push!(layer, ω)
    marks[ω + 1] = tag
    f(ω)
    while !isempty(layer)
        empty!(next)
        for m ∈ layer, a ∈ 1:N
            p = product(G, m, a)
            (p === nothing || marks[p + 1] == tag) && continue
            marks[p + 1] = tag
            push!(next, p)
            f(p)
        end
        layer, next = next, layer
    end
    return nothing
end

# Calls f(σ, ν) for each pair σ ≼ ν of simples
function _foreach_interval(f, G::AbstractGerm)
    marks = zeros(Int32, nsimples(G))
    layer, next = Int32[], Int32[]
    for σ ∈ _simple_indices(G)
        _foreach_multiple(ν -> f(σ, ν), G, σ, marks, σ + Int32(1), layer, next)
    end
    return nothing
end

"""
    count_multichains(G::AbstractGerm, m::Integer) -> Int

Returns the number of chains ``σ_1 ≼ σ_2 ≼ ⋯ ≼ σ_m`` of simples of `G`. The simples of `G` must all be indexed, and `m` must be at least 1 (an `ArgumentError` is thrown otherwise).

For `m = 1`, the result is just the number of simples. For the dual braid monoid of a well-generated complex reflection group ``W``, the result is the Fuss–Catalan number ``∏ (d_i + mh)/d_i``, where the ``d_i`` are the degrees of ``W`` and ``h`` is its Coxeter number.

The count makes ``m - 1`` passes over the pairs ``σ ≼ τ``, in ``O(n)`` memory, where ``n`` is the number of simples. An `OverflowError` is thrown if the count exceeds `typemax(Int)`, instead of returning a wrong count.
"""
function count_multichains(G::AbstractGerm, m::Integer)
    m >= 1 || throw(ArgumentError("count_multichains: m must be at least 1 (m = $m)"))
    f = ones(Int, nsimples(G))
    for _ ∈ 2:m
        f = _multichain_step(G, f)
    end
    return foldl(Base.checked_add, f; init = 0)
end

# Returns the vector g such that g[τ + 1] is the sum of the values f[σ + 1] over the simples σ ≼ τ
function _multichain_step(G::AbstractGerm, f::Vector{Int})
    g = zeros(Int, length(f))
    _foreach_interval(G) do σ, ν
        g[ν + 1] = Base.checked_add(g[ν + 1], f[σ + 1])
    end
    return g
end

"""
    verify(G::AbstractGerm; full::Bool = false)

Checks the consistency of the germ `G`, whose simples must all be indexed, and throws an `ArgumentError` naming the first defect found. With `n` simples and `N` atoms, the following properties are checked, in ``O(nN)`` calls to the functions of the germ interface:
- the indices of the simples form the range `0:n-1`;
- the identity has length ``0`` and no left descent;
- each atom ``α`` has length ``1``, its representative word is ``[α]``, and its only left descent is ``α``;
- for every simple ``σ`` and every atom ``α``, ``α`` is a left descent of ``σ`` if, and only if, the right complement ``α \\backslash σ`` exists, and, in that case, ``ℓ(α \\backslash σ) = ℓ(σ) - 1`` and ``α(α \\backslash σ) = σ`` hold;
- for every simple ``σ`` and every atom ``α`` such that ``σα`` is a simple, ``ℓ(σα) = ℓ(σ) + 1`` and ``σ \\backslash σα = α``;
- for every simple ``σ`` and every atom ``α``, the result ``(ω, τ)`` of [`lcm_atom`](@ref) satisfies ``στ = ω`` and ``α ≼ ω``, and this result is ``(σ, 0)`` if ``α ≼ σ``;
- there is a single simple ``Δ`` without right cover, and every simple left-divides ``Δ``;
- the representative word of each simple ``σ`` has length ``ℓ(σ)``, the simples are indexed in the deglex order of their words, and [`isless_lex`](@ref) agrees with the lexicographic order of the words for consecutive indices.

With `full = true`, the minimality of the right lcms with the atoms is also checked: for every simple ``ω`` and every atom ``α``, the right lcm ``ω ∨ α`` must left-divide every common right multiple of ``ω`` and ``α``. The check visits every pair ``ω ≼ τ`` of simples, and tests whether ``ω ∨ α ≼ τ`` holds for every atom ``α`` that left-divides ``τ``, in ``O(N)`` operations for each pair ``ω ≼ τ``.
"""
function verify(G::AbstractGerm; full::Bool = false)
    fail(msg) = throw(ArgumentError("verify: " * msg))
    S = _simple_indices(G)
    n, N = length(S), natoms(G)
    S == 0:(n - 1) || fail("the indices of the simples are not 0:$(n - 1)")
    length(G, 0) == 0 && isempty(left_descents(G, 0)) || fail("the identity has a nonzero length or it admits a left descent")
    for a ∈ 1:N
        length(G, a) == 1 && word(G, a) == [a] && collect(left_descents(G, a)) == [a] ||
            fail("wrong length, word or left descents for the atom $a")
    end
    maximal = [s for s ∈ S if all(a -> product(G, s, a) === nothing, 1:N)]
    length(maximal) == 1 || fail("$(length(maximal)) simples without right cover (instead of 1)")
    Δ = only(maximal)
    previous = (0, Int32[])
    for s ∈ S
        ℓ = length(G, s)
        D = left_descents(G, s)
        for a ∈ 1:N
            q = ldiv(G, a, s)
            (q !== nothing) == (a ∈ D) || fail("left_descents($s) disagrees with the division by the atom $a")
            q === nothing || (length(G, q) == ℓ - 1 && product(G, a, q) == s) ||
                fail("wrong right complement of the atom $a in $s")
            p = product(G, s, a)
            p === nothing || (length(G, p) == ℓ + 1 && ldiv(G, s, p) == a) ||
                fail("wrong product of $s by the atom $a")
            r = lcm_atom(G, s, a)
            product(G, s, r.complement) == r.lcm && is_left_divisor(G, a, r.lcm) ||
                fail("lcm_atom($s, $a) = $r is not a common multiple")
            a ∈ D && !(r.lcm == s && iszero(r.complement)) && fail("lcm_atom($s, $a) is not ($s, 0), although $a ≼ $s")
        end
        is_left_divisor(G, s, Δ) || fail("$s does not left-divide Δ = $Δ")
        w = word(G, s)
        length(w) == ℓ || fail("word($s) has length $(length(w)) ≠ $ℓ")
        if s > 0
            previous < (ℓ, w) || fail("the simples are not in the deglex order (at $s)")
            isless_lex(G, s - 1, s) == isless(previous[2], w) || fail("isless_lex($(s - 1), $s) disagrees with the words")
        end
        previous = (ℓ, w)
    end
    full && _verify_lattice(G)
    return nothing
end

# Checks that each ω ∨ a left-divides every right multiple of ω that a left-divides, and throws an ArgumentError otherwise
function _verify_lattice(G::AbstractGerm)
    marks = zeros(Int32, nsimples(G))
    layer, next = Int32[], Int32[]
    for ω ∈ _simple_indices(G)
        _foreach_multiple(G, ω, marks, ω + Int32(1), layer, next) do m
            for a ∈ left_descents(G, m)
                is_left_divisor(G, lcm_atom(G, ω, a).lcm, m) ||
                    throw(ArgumentError("verify: lcm_atom($ω, $a) does not left-divide the common multiple $m"))
            end
        end
    end
    return nothing
end

# ------------ #
# Fingerprints #
# ------------ #

"""
    GermFingerprint

The concrete type of the fingerprints of germs, computed by [`fingerprint`](@ref). A fingerprint is an invariant of germs up to isomorphism: isomorphic germs have equal fingerprints, whatever the indices of their simples and atoms.

A fingerprint contains:
- the number of atoms and the length of ``Δ``;
- the number of simples of each length;
- the numbers of chains ``σ_1 ≼ ⋯ ≼ σ_m`` of simples, for ``m = 2`` and ``m = 3`` (see [`count_multichains`](@ref));
- the profile of the left descents: `descent_profile[ℓ + 1, d + 1]` is the number of simples of length `ℓ` with `d` left descents;
- the value ``μ(1, Δ)`` of the Möbius function of the lattice of simples.

Two fingerprints are compared by `==`. A fingerprint is not a complete invariant, but it is enough in practice to detect an error of construction or of convention between two presentations of a germ.
"""
struct GermFingerprint
    natoms::Int
    delta_length::Int
    simples_by_length::Vector{Int}
    multichains::NTuple{2, Int}
    descent_profile::Matrix{Int}
    mobius::Int
end

const _FINGERPRINT_FIELDS = fieldnames(GermFingerprint)

Base.:(==)(a::GermFingerprint, b::GermFingerprint) =
    all(getfield(a, f) == getfield(b, f) for f ∈ _FINGERPRINT_FIELDS)
Base.hash(a::GermFingerprint, h::UInt) =
    foldl((h, f) -> hash(getfield(a, f), h), _FINGERPRINT_FIELDS; init = hash(GermFingerprint, h))

Base.show(io::IO, a::GermFingerprint) =
    print(io, "GermFingerprint(", a.natoms, " atoms, ℓ(Δ) = ", a.delta_length, ", ",
          sum(a.simples_by_length), " simples by length ", a.simples_by_length, ", multichains ",
          a.multichains, ", μ(1, Δ) = ", a.mobius, ")")

"""
    fingerprint(G::AbstractGerm) -> GermFingerprint

Returns the [`GermFingerprint`](@ref) of the germ `G`, whose simples must all be indexed. The computation takes ``O(N)`` operations for each pair ``σ ≼ τ`` of simples, where `N` is the number of atoms. An `ArgumentError` is thrown if several simples have the maximal length.
"""
function fingerprint(G::AbstractGerm)
    S = _simple_indices(G)
    N = natoms(G)
    lengths = [length(G, s) for s ∈ S]
    L = maximum(lengths)
    top = findall(==(L), lengths)
    length(top) == 1 || throw(ArgumentError("fingerprint: $(length(top)) simples of maximal length $L (instead of 1)"))
    profile = zeros(Int, L + 1, N + 1)
    for s ∈ S
        profile[lengths[s + 1] + 1, length(left_descents(G, s)) + 1] += 1
    end
    return GermFingerprint(N, L, [count(==(ℓ), lengths) for ℓ ∈ 0:L],
                           (count_multichains(G, 2), count_multichains(G, 3)), profile,
                           _mobius_values(G, lengths)[top[1]])
end

# --------------- #
# Möbius function #
# --------------- #

# Returns the vector μ such that μ[σ + 1] = μ(1, σ) for every simple σ of a germ whose simples are all indexed
# Computed in the order of the lengths, from μ(1, 1) = 1 and μ(1, σ) = −Σ_{ρ ≺ σ} μ(1, ρ): each σ adds its value to the accumulators of its strict right multiples, in O(N) operations for each pair σ ≼ τ
function _mobius_values(G::AbstractGerm, lengths::Vector{Int} = [length(G, s) for s ∈ _simple_indices(G)])
    n = length(lengths)
    acc = zeros(Int, n)
    μ = zeros(Int, n)
    marks = zeros(Int32, n)
    layer, next = Int32[], Int32[]
    for (k, i) ∈ enumerate(sortperm(lengths))
        σ = Int32(i - 1)
        m = iszero(σ) ? 1 : -acc[i]
        μ[i] = m
        _foreach_multiple(G, σ, marks, Int32(k), layer, next) do ν
            ν == σ || (acc[ν + 1] = Base.checked_add(acc[ν + 1], m))
        end
    end
    return μ
end

# Returns the dictionary of the nonzero values μ(1, ω), for any germ, including lazy germs (μ(1, ω) = 0 for the simples ω that are not keys)
# Computed by the crosscut theorem of Rota: μ(1, ω) is the sum of (−1)^|J| over the sets J of atoms whose right lcm ∨J is ω, the empty set giving μ(1, 1) = 1
# The 2^N sets J are enumerated depth first, using ∨(J ∪ {a}) = (∨J) ∨ a, computed by lcm_atom
function _mobius_crosscut(G::AbstractGerm)
    μ = Dict{Int32, Int}()
    _crosscut!(μ, G, one(G), 1, natoms(G), 1)
    filter!(p -> !iszero(p.second), μ)
    return μ
end

# Adds the contributions of the sets J ∪ K to μ, for all the sets K ⊆ first_atom:N, where J is a set of atoms smaller than first_atom such that ∨J = ω, and sign = (−1)^|J|
function _crosscut!(μ::Dict{Int32, Int}, G::AbstractGerm, ω::Int32, first_atom::Int, N::Int, sign::Int)
    μ[ω] = get(μ, ω, 0) + sign
    for a ∈ first_atom:N
        _crosscut!(μ, G, Int32(lcm_atom(G, ω, a).lcm), a + 1, N, -sign)
    end
    return μ
end
