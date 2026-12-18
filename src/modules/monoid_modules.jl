###########################
# Modules of coefficients #
###########################

# Modules over the monoid algebra of a germ, free of finite rank over a ring, and given by the action of the atoms

"""
    AbstractMonoidModule{R}

The abstract type of the modules of coefficients. Such a module is a module over the monoid algebra ``R[M]`` of a monoid ``M``, free of finite rank over the ring ``R`` (a ring of AbstractAlgebra), and given by the action of the atoms. A module does not depend on the choice of a germ: the tensor products (see [`tensor_product`](@ref)) compute the action on the simples of the germ, hence of the monoid.

The interface is made of the functions `base_ring(M)`, which returns the ring ``R``, and `rank(M)`, which returns the rank of `M` over ``R``. A module of rank one is given by a character ``χ`` of the monoid, and serves on both sides, by ``s·m = m·s = χ(s)m``. Only two modules of rank one over ``ℤ`` are supported for now: [`TrivialModule`](@ref)`()` and [`SignModule`](@ref)`()`.
"""
abstract type AbstractMonoidModule{R <: AbstractAlgebra.Ring} end

"""
    TrivialModule(R::AbstractAlgebra.Ring = GarsideHomology.ZZ)

The concrete type of the trivial modules over rings. The trivial module `TrivialModule(R)` is the ring `R` on which every element of the monoid acts by ``1``. By default, `R` is the ring of integers of AbstractAlgebra (`GarsideHomology.ZZ`), which is the ring of the coefficients of the resolutions. The homology with coefficients in `TrivialModule()` is the homology of the monoid with trivial integer coefficients; if the monoid is a Garside monoid, this is also the homology of its enveloping group.
"""
struct TrivialModule{R} <: AbstractMonoidModule{R}
    ring::R
    TrivialModule(R::AbstractAlgebra.Ring) = new{typeof(R)}(R)
end

TrivialModule() = TrivialModule(AbstractAlgebra.ZZ)

"""
    SignModule(R::AbstractAlgebra.Ring = GarsideHomology.ZZ)

The concrete type of the sign modules. The sign module `SignModule(R)` is the ring `R` on which every atom acts by ``-1``, so that a simple ``s`` acts by ``(-1)^{ℓ(s)}``; it is well defined for every homogeneous germ. By default, `R` is the ring of integers of AbstractAlgebra (`GarsideHomology.ZZ`). For a braid group and the ring of integers, this is the module ``ℤ_ε`` in which the braid reflections act by ``-1`` [Gar24, table 4].
"""
struct SignModule{R} <: AbstractMonoidModule{R}
    ring::R
    SignModule(R::AbstractAlgebra.Ring) = new{typeof(R)}(R)
end

SignModule() = SignModule(AbstractAlgebra.ZZ)

"""
    ℤε

Defined as the constant `SignModule()`: the sign module over the integers, on which every atom acts by ``-1``. For a resolution `P`, `homology(P, ℤε)` is the homology with coefficients in ``ℤ_ε`` [Gar24, table 4], beside `homology(P, ℤ)` for the trivial coefficients, and `ℤ ⊗ P ⊗ ℤε` is the complex that computes it.

The name is typed `\\bbZ` then Tab, then `\\varepsilon` then Tab (ε, U+03B5). The other epsilon, typed `\\epsilon` (ϵ, U+03F5, another character), gives [`ℤϵ`](@ref), which is the same object.
"""
const ℤε = SignModule()

"""
    ℤϵ

An alias of the sign module [`ℤε`](@ref) over the integers, under the name typed with `\\epsilon` (ϵ, U+03F5) rather than `\\varepsilon` (ε, U+03B5). Provided to avoid possible errors due to a confusion between the two characters.
"""
const ℤϵ = ℤε

# The modules of rank one
const _RankOneModule = Union{TrivialModule, SignModule}

AbstractAlgebra.base_ring(M::_RankOneModule) = M.ring
AbstractAlgebra.rank(::_RankOneModule) = 1  # COV_EXCL_LINE (a constant, folded by the compiler)

Base.show(io::IO, M::TrivialModule) = print(io, "TrivialModule over ", M.ring)
Base.show(io::IO, M::SignModule) = print(io, "SignModule over ", M.ring)

# Returns the character of the module of rank one M, as a function of the index of a simple of the germ G, with integer values
_character(::TrivialModule, G::AbstractGerm) = s -> 1
_character(::SignModule, G::AbstractGerm) = s -> isodd(length(G, s)) ? -1 : 1
