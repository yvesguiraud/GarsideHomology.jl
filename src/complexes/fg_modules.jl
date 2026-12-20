##############################
# Finitely generated modules #
##############################

# Finitely generated modules over a principal ideal domain
# Used for the results of the homology

"""
    FinitelyGeneratedModule{T}(rank::Integer, torsion::AbstractVector = T[])

The concrete type of the finitely generated modules ``R^r ⊕ R/(t_1) ⊕ ⋯ ⊕ R/(t_k)`` over a principal ideal domain ``R``. Such a finitely generated module is stored as its free rank ``r`` and its non-unit invariant factors ``t_1 \\mid t_2 \\mid ⋯ \\mid t_k`` in increasing divisibility order. The parameter `T` is the type of the invariant factors. Only `T = BigInt` is implemented for now, that is, ``R = ℤ``, under the alias [`FinitelyGeneratedAbelianGroup`](@ref); the other rings, such as ``k[t, t^{-1}]``, are not supported yet.

The accessors are `rank(H)`, which returns the free rank, and [`torsion`](@ref)`(H)`, which returns the invariant factors.
"""
struct FinitelyGeneratedModule{T}
    rank::Int             # the free rank
    torsion::Vector{T}    # the invariant factors t₁ | t₂ | ⋯ | tₖ (none is a unit)
    function FinitelyGeneratedModule{T}(rank::Integer, torsion::AbstractVector) where {T}
        rank >= 0 || throw(ArgumentError("FinitelyGeneratedModule: the rank is negative (rank = $rank)"))
        return new{T}(Int(rank), _invariant_factors(T, torsion))
    end
end

FinitelyGeneratedModule{T}(rank::Integer) where {T} = FinitelyGeneratedModule{T}(rank, T[])

"""
    FinitelyGeneratedAbelianGroup(rank::Integer, torsion::AbstractVector = BigInt[])

The concrete type of the finitely generated abelian groups. This is an alias of `FinitelyGeneratedModule{BigInt}` (see [`FinitelyGeneratedModule`](@ref)).

Over ``ℤ``, the constructor accepts any vector `torsion` of positive integers: the factors equal to ``1`` are removed, and the others are replaced by the invariant factors of the module that they define, so that ``ℤ/2ℤ ⊕ ℤ/3ℤ`` becomes ``ℤ/6ℤ``. An `ArgumentError` is thrown if `rank` is negative, or if a factor is not a positive integer.

The module is displayed with the torsion first, as in `(ℤ/3ℤ)² ⊕ ℤ/6ℤ ⊕ ℤ`, and the trivial group is displayed as `0`. The function `parse(FinitelyGeneratedAbelianGroup, s)` reads this form, and also accepts `ℤ/2` for `ℤ/2ℤ`, `Z` for `ℤ`, `^k` for an exponent and `+` for `⊕`.
"""
const FinitelyGeneratedAbelianGroup = FinitelyGeneratedModule{BigInt}

# Returns the invariant factors over ℤ of the diagonal matrix of the factors in torsion, without the factors equal to 1
# Computed by replacing (tᵢ, tⱼ) by their gcd and lcm for all i < j, in the lexicographic order of (i, j), which yields a chain of divisibility (Smith normal form of a diagonal matrix)
function _invariant_factors(::Type{BigInt}, torsion::AbstractVector)
    t = BigInt[]
    for x ∈ torsion
        x isa Integer || throw(ArgumentError("FinitelyGeneratedModule: the torsion factors over ℤ must be integers (got $x)"))
        x >= 1 || throw(ArgumentError("FinitelyGeneratedModule: the torsion factors must be positive (got $x)"))
        isone(x) || push!(t, BigInt(x))
    end
    k = length(t)
    for i ∈ 1:k, j ∈ (i + 1):k
        a, b = t[i], t[j]
        g = gcd(a, b)
        t[i] = g
        t[j] = div(a, g) * b
    end
    return filter!(!isone, t)
end

_invariant_factors(::Type{T}, torsion::AbstractVector) where {T} =
    throw(ArgumentError("FinitelyGeneratedModule: invariant factors of type $T are not supported yet (only BigInt, for ℤ)"))

AbstractAlgebra.rank(H::FinitelyGeneratedModule) = H.rank

"""
    torsion(H::FinitelyGeneratedModule)

Returns the non-unit invariant factors ``t_1 \\mid t_2 \\mid ⋯ \\mid t_k`` of the torsion submodule of `H` (all of them are at least ``2`` over ``ℤ``).
"""
torsion(H::FinitelyGeneratedModule) = H.torsion

Base.iszero(H::FinitelyGeneratedModule) = H.rank == 0 && isempty(H.torsion)
Base.:(==)(G::FinitelyGeneratedModule, H::FinitelyGeneratedModule) =
    G.rank == H.rank && G.torsion == H.torsion
Base.hash(H::FinitelyGeneratedModule, h::UInt) =
    hash(H.torsion, hash(H.rank, hash(:FinitelyGeneratedModule, h)))

const _SUPERSCRIPTS = ('⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹')

# Returns the integer n written with superscript digits
_superscript(n::Integer) = join(_SUPERSCRIPTS[d + 1] for d ∈ reverse(digits(n)))

# Writes the torsion first, with the repeated factors grouped as powers
function Base.show(io::IO, H::FinitelyGeneratedAbelianGroup)
    parts = String[]
    t = H.torsion
    i = 1
    while i <= length(t)
        j = i
        while j < length(t) && t[j + 1] == t[i]
            j += 1
        end
        e = j - i + 1
        push!(parts, e == 1 ? "ℤ/$(t[i])ℤ" : "(ℤ/$(t[i])ℤ)$(_superscript(e))")
        i = j + 1
    end
    H.rank > 0 && push!(parts, H.rank == 1 ? "ℤ" : "ℤ$(_superscript(H.rank))")
    print(io, isempty(parts) ? "0" : join(parts, " ⊕ "))
end

function Base.parse(::Type{FinitelyGeneratedAbelianGroup}, s::AbstractString)
    str = replace(strip(s), "ℤ" => "Z", " " => "", "⊕" => "+")
    # Replaces each run of superscript digits by ^ followed by the same digits
    buf = IOBuffer()
    in_exponent = false
    for c ∈ str
        k = findfirst(==(c), _SUPERSCRIPTS)
        if k === nothing
            in_exponent = false
            print(buf, c)
        else
            in_exponent || print(buf, '^')
            in_exponent = true
            print(buf, k - 1)
        end
    end
    str = String(take!(buf))
    rank = 0
    tors = BigInt[]
    for part ∈ split(str, '+')
        if (m = match(r"^Z(?:\^(\d+))?$", part)) !== nothing
            rank += m[1] === nothing ? 1 : parse(Int, m[1])
        elseif (m = match(r"^Z/(\d+)Z?$", part)) !== nothing
            push!(tors, parse(BigInt, m[1]))
        elseif (m = match(r"^\(Z/(\d+)Z?\)\^(\d+)$", part)) !== nothing
            append!(tors, fill(parse(BigInt, m[1]), parse(Int, m[2])))
        elseif part != "0"
            throw(ArgumentError("cannot read \"$part\" in \"$s\": expected ℤ, ℤᵏ, ℤ/nℤ, (ℤ/nℤ)ᵏ or 0"))
        end
    end
    return FinitelyGeneratedAbelianGroup(rank, tors)
end
