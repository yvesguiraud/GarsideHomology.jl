"""
    GarsideHomology.Complexes

Chain complexes of free modules with a specified basis and their homology.

The possible rings of coefficients are those of [AbstractAlgebra](https://github.com/Nemocas/AbstractAlgebra.jl) (only `AbstractAlgebra.ZZ` for now) and the monoid algebras (see [`MonoidAlgebra`](@ref)). The differentials of a complex over a monoid algebra are [`LabelledSparseMatrix`](@ref)es, and those of a complex over ``ℤ`` are `SparseMatrixCSC`s.

The homology of a complex over ``ℤ``, computed by [SparseElementaryDivisors](https://github.com/yvesguiraud/SparseElementaryDivisors.jl), is a [`FinitelyGeneratedGradedAbelianGroup`](@ref), whose modules are [`FinitelyGeneratedAbelianGroup`](@ref)s.

This submodule has no dependencies on other parts of GarsideHomology, and it should evolve later into a separate package.
"""
module Complexes

using SparseArrays: SparseArrays, SparseMatrixCSC, spzeros, nnz, nzrange, rowvals, nonzeros

# The functions base_ring, rank, basis, nrows and ncols are those of AbstractAlgebra; methods are added for the types of the present submodule, so that these names do not clash with AbstractAlgebra, Nemo, Hecke or Oscar
import AbstractAlgebra
using AbstractAlgebra: base_ring, rank, basis, nrows, ncols

import SparseElementaryDivisors
using SparseElementaryDivisors: sparse_elementary_divisors

export BasedFreeModule, LabelledSparseMatrix, ChainComplex
export FinitelyGeneratedModule, FinitelyGeneratedAbelianGroup
export FinitelyGeneratedGradedModule, FinitelyGeneratedGradedAbelianGroup
export labels, differential, extend_scalars, torsion, is_square_zero
export homology, collapsible_pairs
export base_ring, nrows, ncols
export Notation, set_notation!, notation

# The names rank and basis are public but not exported, because Chevie exports a function rank (the rank of a partition, in Chevie.Symbols) and a function basis (in Chevie.Algebras); if Chevie is loaded, the package extension adds methods for the types of the present submodule to these functions, so that rank(M) and basis(M) work without qualification; otherwise, write `using GarsideHomology: rank, basis`
# The name MonoidAlgebra is public but not exported, because Oscar exports a type with that name
public rank, basis, MonoidAlgebra, AbstractMonoid, AbstractModule, AbstractChainComplex, label_type, identity_label, check_invariants

# Types of the graded basis of a complex C, of the elements of the modules, and of the differential of C
public GradedBasis, BasedFreeModuleElement, Differential

include("arithmetic.jl")
include("notation.jl")
include("rings.jl")
include("modules.jl")
include("labelled.jl")
include("complex.jl")
include("graded_basis.jl")
include("elements.jl")
include("display.jl")
include("fg_modules.jl")
include("homology.jl")
include("pairs.jl")

end # module Complexes
