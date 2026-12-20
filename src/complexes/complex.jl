###################################
# Chain complexes of free modules #
###################################

"""
    AbstractChainComplex{R, D}

The abstract type of the chain complexes ``C_{lo} ← C_{lo+1} ← ⋯ ← C_{hi}`` of free modules over a ring described by an object of type `R` (a ring of AbstractAlgebra or a [`MonoidAlgebra`](@ref)), whose differentials ``d_n : C_{n+1} → C_n`` have the type `D` (`SparseMatrixCSC` over ``ℤ``, [`LabelledSparseMatrix`](@ref) over a monoid algebra).

The interface is made of the following methods:
- the required methods: `range(C)`, which returns the degrees `lo:hi`; `C[n]`, which returns the module ``C_n`` (a `BoundsError` is thrown outside the degrees); [`differential`](@ref)`(C, n)`, which returns the map ``d_n`` (the zero map outside `lo:(hi - 1)`); and `base_ring(C)`, which returns the ring;
- the methods derived from the required ones, for every subtype: `firstindex`, `lastindex`, [`extend_scalars`](@ref), [`is_square_zero`](@ref), [`homology`](@ref) and [`collapsible_pairs`](@ref).

The generic concrete subtype is [`ChainComplex`](@ref). The type [`LCMResolution`](@ref GarsideHomology.LCMResolution) of GarsideHomology is another concrete subtype, wrapping a `ChainComplex`.
"""
abstract type AbstractChainComplex{R <: _RingDescriptor, D} end

Base.firstindex(C::AbstractChainComplex) = first(range(C))
Base.lastindex(C::AbstractChainComplex) = last(range(C))

"""
    ChainComplex(modules::AbstractVector{<:AbstractModule}, maps::AbstractVector;
                 lo::Integer = 0, check::Bool = true)
    ChainComplex(maps::AbstractVector{<:SparseMatrixCSC{<:Integer}}; lo::Integer = 0)

The concrete type of the chain complexes ``C_{lo} ← C_{lo+1} ← ⋯ ← C_{hi}`` of free modules over a common ring, given by their modules and their maps. The first form returns the complex whose module ``C_n`` is `modules[n - lo + 1]` and whose map ``d_n : C_{n+1} → C_n`` is `maps[n - lo + 1]`. The maps are [`LabelledSparseMatrix`](@ref)es over a [`MonoidAlgebra`](@ref), or `SparseMatrixCSC`s over ``ℤ``. The second form takes integer matrices only, and builds the modules `BasedFreeModule(ZZ, r)` of the ranks `r` given by the sizes of the matrices.

Unless `check = false`, the constructor checks that there is one map fewer than modules, that the modules have a common ring, and that ``d_n`` has the size `(rank(C[n]), rank(C[n + 1]))` for every ``n``. An `ArgumentError` is thrown if one of these checks fails, or if there is no module (or no matrix for the second form). The constructor does not check that ``d_n ∘ d_{n+1} = 0`` holds (see [`is_square_zero`](@ref)).

The accessors are the following:
- `range(C)`: the degrees `lo:hi`;
- `C[n]`: the module ``C_n``;
- [`differential`](@ref)`(C, n)`: the map ``d_n``;
- `base_ring(C)`: the ring.
"""
struct ChainComplex{R <: _RingDescriptor, M <: AbstractModule, D} <: AbstractChainComplex{R, D}
    ring::R               # the common ring of the modules
    modules::Vector{M}    # modules[k]: module of degree lo + k - 1
    maps::Vector{D}       # maps[k]: map d_n for n = lo + k - 1
    lo::Int               # the lowest degree
    function ChainComplex{R, M, D}(ring, modules::Vector{M}, maps::Vector{D}, lo::Integer;
                                   check::Bool = true) where {R, M, D}
        C = new{R, M, D}(ring, modules, maps, Int(lo))
        check && _check_complex(C)
        return C
    end
end

function ChainComplex(modules::AbstractVector{M}, maps::AbstractVector{D};
                      lo::Integer = 0, check::Bool = true) where {M <: AbstractModule, D}
    isempty(modules) && throw(ArgumentError("ChainComplex: there is no module (a chain complex needs at least one module)"))
    ring = base_ring(first(modules))
    return ChainComplex{typeof(ring), M, D}(ring, collect(modules), collect(maps), lo; check)
end

function ChainComplex(maps::AbstractVector{<:SparseMatrixCSC{<:Integer}}; lo::Integer = 0)
    isempty(maps) &&
        throw(ArgumentError("ChainComplex: there is no matrix (give at least one matrix, or use ChainComplex(modules, maps))"))
    ranks = [size(first(maps), 1); [size(A, 2) for A ∈ maps]]
    modules = [BasedFreeModule(AbstractAlgebra.ZZ, r) for r ∈ ranks]
    return ChainComplex(modules, collect(maps); lo)
end

# Checks the numbers of modules and maps of C, the rings of its modules and the sizes of its maps, and returns C (throws an ArgumentError otherwise)
function _check_complex(C::ChainComplex)
    nm, nd = length(C.modules), length(C.maps)
    nm >= 1 || throw(ArgumentError("ChainComplex: there is no module (a chain complex needs at least one module)"))
    nd == nm - 1 || throw(ArgumentError("ChainComplex: $nm modules need $(nm - 1) maps (got $nd)"))
    for (k, M) ∈ enumerate(C.modules)
        base_ring(M) == C.ring ||
            throw(ArgumentError("ChainComplex: the module of degree $(C.lo + k - 1) is over another ring"))
    end
    for k ∈ 1:nd
        n = C.lo + k - 1
        expected = (rank(C.modules[k]), rank(C.modules[k + 1]))
        size(C.maps[k]) == expected ||
            throw(ArgumentError("ChainComplex: d_$n has a wrong size ($(size(C.maps[k], 1))×$(size(C.maps[k], 2)) instead of " *
                                "rank(C_$n) × rank(C_$(n + 1)) = $(expected[1])×$(expected[2]))"))
    end
    return C
end

Base.range(C::ChainComplex) = C.lo:(C.lo + length(C.modules) - 1)
AbstractAlgebra.base_ring(C::ChainComplex) = C.ring

function Base.getindex(C::ChainComplex, n::Integer)
    n ∈ range(C) || throw(BoundsError(C, n))
    return C.modules[n - C.lo + 1]
end

# Returns the rank of C_n, which is 0 outside the degrees of C
_rank(C::AbstractChainComplex, n::Integer) = n ∈ range(C) ? rank(C[n]) : 0

"""
    differential(C::AbstractChainComplex, n::Integer)

Returns the map ``d_n : C_{n+1} → C_n`` of `C`, indexed by its target (see [`AbstractChainComplex`](@ref)), of size `(rank(C[n]), rank(C[n + 1]))`. Outside the stored maps, that is, if `n` is not in `lo:(hi - 1)`, the map ``d_n`` is the zero map, of size `(0, rank(C[lo]))` for `n = lo - 1`, `(rank(C[hi]), 0)` for `n = hi`, and `(0, 0)` otherwise, as expected by the computation of the homology (see [`homology`](@ref)).
"""
function differential(C::ChainComplex{R, M, D}, n::Integer) where {R, M, D}
    k = n - C.lo + 1
    1 <= k <= length(C.maps) && return C.maps[k]
    return _zero_map(D, _rank(C, n), _rank(C, n + 1))
end

# Returns the zero map of size m × n, of the type of the maps of a complex
_zero_map(::Type{SparseMatrixCSC{Tv, Ti}}, m, n) where {Tv, Ti} = spzeros(Tv, Ti, m, n)
_zero_map(::Type{LabelledSparseMatrix{L, Tv}}, m, n) where {L, Tv} = LabelledSparseMatrix{L, Tv}(m, n)

"""
    extend_scalars(C::AbstractChainComplex)
    extend_scalars(C::AbstractChainComplex, χ)

Returns the extension of scalars of the complex `C` over a monoid algebra along the character `χ` of the monoid ``M`` (or of ``M × M^{\\mathrm{op}}`` for a complex of bimodules), which is the trivial character if omitted. For a complex of bimodules and the trivial character, this is the complex ``ℤ ⊗_{ℤM} C ⊗_{ℤM} ℤ``. The result is the [`ChainComplex`](@ref) over the ring of the coefficients of the monoid algebra, with the same bases as `C` (shared, not copied), and whose maps are the matrices `extend_scalars(d_n)` or `extend_scalars(d_n, χ)` (see the method for a [`LabelledSparseMatrix`](@ref), which describes the character `χ`).

For a resolution `P` of GarsideHomology, the same is done with modules of coefficients by `homology(P, X)`, `GarsideHomology.tensor_product` and `⊗`, which also accept a ring for its trivial module (as in `homology(P, ℤ)` and `ℤ ⊗ P ⊗ ℤ`).
"""
function extend_scalars(C::AbstractChainComplex{<:MonoidAlgebra, LabelledSparseMatrix{L, Tv}},
                        χ = nothing) where {L, Tv}
    base = base_ring(base_ring(C))
    degrees = range(C)
    modules = [BasedFreeModule(base, basis(C[n])) for n ∈ degrees]
    maps = SparseMatrixCSC{Tv, Int}[_extend_scalars(differential(C, n), χ) for n ∈ first(degrees):(last(degrees) - 1)]
    return ChainComplex(modules, maps; lo = first(degrees))
end

"""
    is_square_zero(C::AbstractChainComplex{R, D}) where {R, D <: SparseMatrixCSC{<:Integer}}

Tests whether ``d_n ∘ d_{n+1} = 0`` holds for every ``n``, for a complex `C` of integer matrices; the products are computed with checked arithmetic. Over a monoid algebra, the compositions need the products of the elements of the monoid: GarsideHomology has a method for the complexes of bimodules over a germ, such as the lcm resolutions; for the other complexes, an `ArgumentError` is thrown, and the scalars must be extended first (see [`extend_scalars`](@ref)).
"""
function is_square_zero(C::AbstractChainComplex{R, D}) where {R, D <: SparseMatrixCSC{<:Integer}}
    degrees = range(C)
    for n ∈ first(degrees):(last(degrees) - 2)
        _product_is_zero(differential(C, n), differential(C, n + 1)) || return false
    end
    return true
end

is_square_zero(::AbstractChainComplex{R, D}) where {R, D <: LabelledSparseMatrix} =
    throw(ArgumentError("is_square_zero: d² = 0 cannot be checked over a monoid algebra without the products of its monoid (extend the scalars first with extend_scalars, or use the certificates of the resolution)"))

# Tests whether A * B = 0 holds
# Computed one column of B at a time, with a dense accumulator and checked arithmetic
function _product_is_zero(A::SparseMatrixCSC{Ta}, B::SparseMatrixCSC{Tb}) where {Ta, Tb}
    T = promote_type(Ta, Tb)
    acc = zeros(T, size(A, 1))
    touched = Int[]
    Ar, Av, Br, Bv = rowvals(A), nonzeros(A), rowvals(B), nonzeros(B)
    for j ∈ 1:size(B, 2)
        for q ∈ nzrange(B, j)
            l, b = Br[q], T(Bv[q])
            for p ∈ nzrange(A, l)
                i = Ar[p]
                iszero(acc[i]) && push!(touched, i)
                acc[i] = _checked_add(acc[i], _checked_mul(T(Av[p]), b))
            end
        end
        for i ∈ touched
            iszero(acc[i]) || return false
        end
        empty!(touched)
    end
    return true
end

function Base.show(io::IO, C::ChainComplex)
    print(io, "ChainComplex over ", C.ring, " in degrees ", range(C), ", ranks ",
          join((rank(N) for N ∈ C.modules), ", "))
end
