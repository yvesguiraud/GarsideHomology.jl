#########################
# Rings of coefficients #
#########################

# The base rings are the rings of AbstractAlgebra (only AbstractAlgebra.ZZ for now)
# A monoid algebra is described by a value of type MonoidAlgebra, which keeps the monoid as an opaque object: this submodule never multiplies elements of the monoid itself, since the products needed by the elements of the modules go through the hook _label_product (elements.jl), whose default method only multiplies by the identity

"""
    AbstractMonoid

The abstract type of the objects that describe a monoid for a [`MonoidAlgebra`](@ref), such as the germs of GarsideHomology. Such an object fixes the indices of the elements of the monoid that serve as labels, the identity having the index `0`. The Complexes submodule requires no method of the monoid: by default, the elements of the monoid are displayed by their indices, and the only products that are computed are the products by the identity.
"""
abstract type AbstractMonoid end

"""
    MonoidAlgebra(base::AbstractAlgebra.Ring, monoid::AbstractMonoid, side::Symbol = :both)

The concrete type of the descriptors of monoid algebras. The descriptor `MonoidAlgebra(base, monoid, side)` describes a monoid algebra over the ring ``R`` given by `base`, for the monoid ``M`` described by `monoid` (see [`AbstractMonoid`](@ref)), as follows:
- if `side` is `:left` or `:right`, then it is the monoid algebra ``R[M]``, over which the modules are left modules or right modules, respectively;
- if `side` is `:both`, then it is the monoid algebra ``R[M × M^{\\mathrm{op}}]``, whose left modules are the bimodules over ``R[M]``.

An `ArgumentError` is thrown if `side` is not one of `:left`, `:right` or `:both`.

The elements of ``M`` are encoded by their indices, which are nonnegative integers fixed by `monoid`, the identity having the index `0`. For `side = :both`, an element ``(σ, τ)`` of ``M × M^{\\mathrm{op}}`` is encoded by the pair of the indices of ``σ`` and ``τ``. These codes are the labels of the [`LabelledSparseMatrix`](@ref)es over the monoid algebra (see [`label_type`](@ref)). The ring `base` is returned by `base_ring(A)`, for a descriptor `A`.
"""
struct MonoidAlgebra{R <: AbstractAlgebra.Ring, M <: AbstractMonoid}
    base::R
    monoid::M
    side::Symbol
    function MonoidAlgebra(base::R, monoid::M, side::Symbol = :both) where
                {R <: AbstractAlgebra.Ring, M <: AbstractMonoid}
        side ∈ (:left, :right, :both) ||
            throw(ArgumentError("MonoidAlgebra: side must be :left, :right or :both (side = :$side)"))
        return new{R, M}(base, monoid, side)
    end
end

# The descriptors of the rings over which this submodule builds modules and complexes
const _RingDescriptor = Union{AbstractAlgebra.Ring, MonoidAlgebra}

AbstractAlgebra.base_ring(A::MonoidAlgebra) = A.base

"""
    label_type(A::MonoidAlgebra) -> Type

Returns the type of the labels of the matrices over `A`, which is `Int32` for a one-sided monoid algebra, and `NTuple{2, Int32}` for a monoid algebra of bimodules.
"""
label_type(A::MonoidAlgebra) = A.side === :both ? NTuple{2, Int32} : Int32

"""
    identity_label(L::Type)

Returns the label of the identity of the monoid, for labels of type `L`, which is `zero(L)` for integer labels, and `(0, 0)` for pairs of integers.
"""
identity_label(::Type{L}) where {L <: Integer} = zero(L)
identity_label(::Type{NTuple{2, T}}) where {T <: Integer} = (zero(T), zero(T))

Base.:(==)(A::MonoidAlgebra, B::MonoidAlgebra) =
    A.side === B.side && A.base == B.base && (A.monoid === B.monoid || A.monoid == B.monoid)
Base.hash(A::MonoidAlgebra, h::UInt) = hash(A.side, hash(A.base, hash(:MonoidAlgebra, h)))

function Base.show(io::IO, A::MonoidAlgebra)
    kind = A.side === :both ? "bimodules" : "$(A.side) modules"
    print(io, "MonoidAlgebra over ", A.base, " (", kind, ", monoid of type ",
          nameof(typeof(A.monoid)), ")")
end
