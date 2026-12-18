####################################
# Free modules over a chosen basis #
####################################

"""
    AbstractModule{R}

The abstract type of the modules over a ring described by an object of type `R`, such as a ring of AbstractAlgebra or a [`MonoidAlgebra`](@ref). The interface is made of the functions `base_ring(M)`, which returns the ring, and `rank(M)`, which returns the number of elements of a basis of `M`.
"""
abstract type AbstractModule{R} end

"""
    BasedFreeModule(ring::Union{AbstractAlgebra.Ring, MonoidAlgebra}, basis::AbstractVector)
    BasedFreeModule(ring::Union{AbstractAlgebra.Ring, MonoidAlgebra}, n::Integer)

The concrete type of the free modules with a chosen basis. The first form returns the free module over `ring`, which is a ring of AbstractAlgebra or a [`MonoidAlgebra`](@ref), whose basis is made of the generators `[x]` for the elements `x` of the vector `basis`, indexed by `1:length(basis)`. The second form takes `Base.OneTo(n)` as basis; an `ArgumentError` is thrown if `n` is negative.

The vector `basis` is shared, never copied, between different complexes that use it.

The accessors are the following:
- `rank(M)`: the number of elements of the basis;
- [`basis`](@ref)`(M)`: the vector `basis`;
- `base_ring(M)`: the ring.
"""
struct BasedFreeModule{R <: _RingDescriptor, B <: AbstractVector} <: AbstractModule{R}
    ring::R
    basis::B
end

function BasedFreeModule(ring::_RingDescriptor, n::Integer)
    n >= 0 || throw(ArgumentError("BasedFreeModule: the rank is negative (n = $n)"))
    return BasedFreeModule(ring, Base.OneTo(Int(n)))
end

AbstractAlgebra.base_ring(M::BasedFreeModule) = M.ring
AbstractAlgebra.rank(M::BasedFreeModule) = length(M.basis)

"""
    basis(M::BasedFreeModule)

Returns the basis of `M`, that is, the vector of the descriptors of the elements of its basis. This is a method of the function `basis` of AbstractAlgebra. The name `basis` is public but not exported, because Chevie already exports `basis`: write `GarsideHomology.basis(M)`, or import the name with `using GarsideHomology: basis` if Chevie is not loaded. If Chevie is loaded, `basis(M)` works without qualification, since the extension adds methods to the function `basis` of Chevie.
"""
AbstractAlgebra.basis(M::BasedFreeModule) = M.basis

Base.:(==)(M::BasedFreeModule, N::BasedFreeModule) = M.ring == N.ring && M.basis == N.basis
Base.hash(M::BasedFreeModule, h::UInt) = hash(M.basis, hash(M.ring, hash(:BasedFreeModule, h)))

Base.show(io::IO, M::BasedFreeModule) =
    print(io, "BasedFreeModule of rank ", rank(M), " over ", M.ring)
