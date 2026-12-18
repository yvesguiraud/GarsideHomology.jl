######################################
# Homology of chain complexes over ℤ #
######################################

# Functions to compute the homology of a chain complex over ℤ
# The homology is returned as a finitely generated graded module

"""
    FinitelyGeneratedGradedModule{T}(modules::AbstractVector; lo::Integer = 0)

The concrete type of the finitely generated graded modules ``M = ⊕_n M_n`` over a principal ideal domain, concentrated in the degrees `lo:(lo + length(modules) - 1)`, where ``M_n`` is the [`FinitelyGeneratedModule{T}`](@ref) `modules[n - lo + 1]`.

The accessors are the following:
- `M[n]`: the module of degree `n` (a `BoundsError` is thrown if `n` is outside the degrees);
- `range(M)`: the range of degrees.
"""
struct FinitelyGeneratedGradedModule{T}
    lo::Int                                         # the lowest degree
    modules::Vector{FinitelyGeneratedModule{T}}     # modules[k]: module of degree lo + k - 1
    function FinitelyGeneratedGradedModule{T}(modules::AbstractVector; lo::Integer = 0) where {T}
        return new{T}(Int(lo), Vector{FinitelyGeneratedModule{T}}(modules))
    end
end

"""
    FinitelyGeneratedGradedAbelianGroup(modules::AbstractVector; lo::Integer = 0)

The concrete type of the finitely generated graded abelian groups. It is an alias of `FinitelyGeneratedGradedModule{BigInt}` (see [`FinitelyGeneratedGradedModule`](@ref)).
"""
const FinitelyGeneratedGradedAbelianGroup = FinitelyGeneratedGradedModule{BigInt}

Base.range(M::FinitelyGeneratedGradedModule) = M.lo:(M.lo + length(M.modules) - 1)
Base.firstindex(M::FinitelyGeneratedGradedModule) = M.lo
Base.lastindex(M::FinitelyGeneratedGradedModule) = M.lo + length(M.modules) - 1

function Base.getindex(M::FinitelyGeneratedGradedModule, n::Integer)
    n ∈ range(M) || throw(BoundsError(M, n))
    return M.modules[n - M.lo + 1]
end

Base.:(==)(M::FinitelyGeneratedGradedModule, N::FinitelyGeneratedGradedModule) =
    M.lo == N.lo && M.modules == N.modules
Base.hash(M::FinitelyGeneratedGradedModule, h::UInt) =
    hash(M.modules, hash(M.lo, hash(:FinitelyGeneratedGradedModule, h)))

function Base.show(io::IO, M::FinitelyGeneratedGradedAbelianGroup)
    print(io, "FinitelyGeneratedGradedAbelianGroup in degrees ", range(M), ": ",
          join((string(H) for H ∈ M.modules), "; "))
end

function Base.show(io::IO, ::MIME"text/plain", M::FinitelyGeneratedGradedAbelianGroup)
    print(io, "FinitelyGeneratedGradedAbelianGroup in degrees ", range(M))
    for n ∈ range(M)
        print(io, "\n  ", n, ": ", M[n])
    end
end

# Summary of the elementary divisors of an integer matrix
struct _DivisorSummary
    rank::Int                  # the rank of the matrix
    ones::Int                  # the number of elementary divisors equal to 1
    torsion::Vector{BigInt}    # the other elementary divisors, in the order of divisibility
end

# Returns the summary of the elementary divisors of A
# The matrices without nonzero entry are handled here, and the others by the solver, which itself passes small or dense cores to Hecke
function _divisor_summary(A::SparseMatrixCSC{<:Integer}; kwargs...)
    (size(A, 1) == 0 || size(A, 2) == 0 || all(iszero, nonzeros(A))) &&
        return _DivisorSummary(0, 0, BigInt[])
    d = sparse_elementary_divisors(A; kwargs...)
    u = count(isone, d)
    return _DivisorSummary(length(d), u, d[(u + 1):end])
end

"""
    homology(C::AbstractChainComplex; kwargs...)
    homology(C::AbstractChainComplex, n::Integer; kwargs...)

Returns the homology of a complex `C` over ``ℤ``, which is a [`FinitelyGeneratedGradedAbelianGroup`](@ref) in the degrees of `C`, or the [`FinitelyGeneratedAbelianGroup`](@ref) ``H_n`` alone if `n` is given. A `BoundsError` is thrown if `n` is not a degree of `C`.

With ``d_n : C_{n+1} → C_n``, the free rank of ``H_n`` is ``\\mathrm{rank}(C_n) - \\mathrm{rank}(d_n) - \\mathrm{rank}(d_{n-1})``, and its torsion is given by the elementary divisors of ``d_n`` other than ``1``. These are computed by `SparseElementaryDivisors.sparse_elementary_divisors`, to which the keyword arguments are passed (`value_type`, `nworkers`, `core_format`, `verbose`, …). The function `homology(C)` computes each differential once.

A complex over a monoid algebra needs to be tensored with modules of coefficients first: for example, for a resolution `P` given by GarsideHomology, use `homology(P, X)` with a module of coefficients or a ring `X` (as in `homology(P, ℤ)`). Otherwise, an `ArgumentError` is thrown.
"""
function homology(C::AbstractChainComplex{R, D}; kwargs...) where
        {R <: AbstractAlgebra.Integers, D <: SparseMatrixCSC{<:Integer}}
    degrees = range(C)
    summaries = Dict(n => _divisor_summary(differential(C, n); kwargs...)
                     for n ∈ (first(degrees) - 1):last(degrees))
    groups = [FinitelyGeneratedAbelianGroup(rank(C[n]) - summaries[n].rank - summaries[n - 1].rank,
                                            summaries[n].torsion) for n ∈ degrees]
    return FinitelyGeneratedGradedAbelianGroup(groups; lo = first(degrees))
end

function homology(C::AbstractChainComplex{R, D}, n::Integer; kwargs...) where
        {R <: AbstractAlgebra.Integers, D <: SparseMatrixCSC{<:Integer}}
    n ∈ range(C) || throw(BoundsError(C, n))
    a = _divisor_summary(differential(C, n); kwargs...)
    b = _divisor_summary(differential(C, n - 1); kwargs...)
    return FinitelyGeneratedAbelianGroup(rank(C[n]) - a.rank - b.rank, a.torsion)
end

# Throws an ArgumentError for a complex over a monoid algebra without coefficients (the methods with coefficients are in src/modules/tensor.jl)
homology(::AbstractChainComplex{<:MonoidAlgebra}, args...; kwargs...) =
    throw(ArgumentError("homology: a complex over a monoid algebra needs coefficients (use homology(C, ℤ), homology(C, TrivialModule()), or the homology of ℤ ⊗ C ⊗ ℤ, that is, homology(extend_scalars(C)))"))
