"""
    GarsideHomology

Computation of small free resolutions and homology of Garside monoids.

GarsideHomology computes lcm resolutions of Garside monoids, a generalisation of the resolution of Dehornoy and Lafont, including the *reduced* lcm resolution, which contains fewer cells than the original construction. From such a resolution, GarsideHomology computes the homology of the monoid, which is that of its enveloping group, with coefficients in a module of rank one (for now, the trivial module `ℤ` and the sign module `ℤε`).

The complete computation goes through the following steps:
1. Construction of a germ, containing the simples of the monoid and their partial product ([`AbstractGerm`](@ref)). If Chevie is loaded, the functions [`germ`](@ref) and [`dual_germ`](@ref) respectively build the germ of a real braid monoids and of a real or complex braid monoid.
1. Selection of an ordering ([`LCMOrdering`](@ref)), fixing the generating cells of the resolution.
1. Construction of the lcm resolution by the function [`lcm_resolution`](@ref). The resolution is described as a chain complex of free bimodules, whose bases are made of generating cells ([`Cell`](@ref)). The function [`certify`](@ref) checks that the result is indeed a complex, together with other properties.
1. Computation of the homology by the function [`homology`](@ref), with coefficients taken in a module as in `homology(R, ℤ)` and `homology(R, ℤε)`.
"""
module GarsideHomology

# Free modules and chain complexes. Should evolve into a package of its own (must not depend on anything else in the package)
include("complexes/Complexes.jl")
using .Complexes
using .Complexes: rank, basis, MonoidAlgebra, AbstractMonoid, AbstractModule, AbstractChainComplex, GradedBasis,
                  BasedFreeModuleElement, Differential
using SparseArrays: nnz, nzrange, rowvals, nonzeros
import AbstractAlgebra
using AbstractAlgebra: ZZ

"""
    ℤ

The ring of integers of AbstractAlgebra, used for the coefficients of the resolutions; it is the same object as `GarsideHomology.ZZ`. The ring can be used to denote the trivial module, as in `homology(P, ℤ)` and `ℤ ⊗ P ⊗ ℤ`. The name is typed `\\bbZ` then Tab in the Julia REPL and in the editors that know Julia (VS Code, Jupyter, Pluto, the Julia modes of Emacs and Vim).

The name `ZZ` is public but not exported: Nemo, Hecke and Oscar export a `ZZ` of their own, which is another object. To write `ZZ`, import it with `using GarsideHomology: ZZ`, or write `GarsideHomology.ZZ` at each use.
"""
const ℤ = AbstractAlgebra.ZZ
import SHA
import CodecZlib
using CodecZlib: GzipCompressorStream

# Germs: numbering of the simples, their partial product, divisions, descents, and lcms
include("germs/bitsets.jl")
include("germs/interface.jl")
include("germs/table.jl")
include("germs/hurwitz.jl")
include("germs/coxeter.jl")
include("germs/elements.jl")
include("germs/verify.jl")
include("germs/isomorphism.jl")

# Orderings (the preorders on the lcms fixing the generating cells) and the tree of the generatingcells
include("cells/orderings.jl")
include("cells/tree.jl")
include("cells/cell.jl")
include("cells/chains.jl")
include("cells/projection.jl")

# The lcm resolution (a chain complex of free bimodules)
include("resolution.jl")

# Lines of the snapshots (format version 1)
include("snapshots.jl")

# Certificates of the resolutions: correctness, minimality, linearity
include("certificates.jl")

# Modules of coefficients and tensor products over the monoid algebra
include("modules/monoid_modules.jl")
include("modules/tensor.jl")

# Public interface of the complexes submodule
export BasedFreeModule, LabelledSparseMatrix, ChainComplex
export FinitelyGeneratedModule, FinitelyGeneratedAbelianGroup
export FinitelyGeneratedGradedModule, FinitelyGeneratedGradedAbelianGroup
export labels, differential, extend_scalars, torsion, is_square_zero
export homology, collapsible_pairs
export base_ring, nrows, ncols
export Notation, set_notation!, notation
public rank, basis, MonoidAlgebra, GradedBasis, BasedFreeModuleElement, Differential

# Public interface of germs
export natoms, nsimples, simples, opposite, germ, dual_germ
public AbstractGerm, StaticBitSet
public GermElement, elements
public product, ldiv, left_descents, lcm_atom, atoms, is_left_divisor, word, isless_lex, isless_deglex
public TableGerm, tabulate, hurwitz_orbit, CoxeterGerm, nnumbered, verify, count_multichains, GermFingerprint, fingerprint
public germ_isomorphism

# Public interface of orderings
export LCMOrdering, ComplementDeglex, TrivialPreorder, FunctionPreorder
public AbstractLCMPreorder, precedes, extends_divisibility

# Public interface of generating cells
export Cell, ncells, cell_weight, cell_degree, atom_sequence
public CellTree, cell_range, cell_letter, cell_atom
public cell_children, admissible_atoms, bar_form
public ChainTree, BimoduleTerm, LCMProjectionData, lcm_splitting, lcm_projection!, lcm_boundary

# Public interface of the lcm resolutions
export lcm_resolution, certify
public LCMResolution, CellBasis, cell_tree, write_snapshot
public ResolutionCertificate, is_correct, is_minimal, is_linear

# Public interface of coefficients
export TrivialModule, SignModule, ℤ, ℤε, ℤϵ
public AbstractMonoidModule, tensor_product, ⊗
public ZZ

# -------------------------------------------------------------------
# Precompilation of the first calls: tabulated germs with at most 64 atoms and with more (one or two words of 64 bits for the sets of atoms, the second case being that of the large groups, B*(E₈) and G₃₄ to G₃₇), and a lazy germ; their resolutions for the two orderings, their certificates and their homology with trivial and sign coefficients, so that the first computation of a session does not pay for compiling the whole pipeline. Run at precompilation by PrecompileTools.
using PrecompileTools: @setup_workload, @compile_workload

# COV_EXCL_START: run only while the package is precompiled, never in the tests; a failure
# makes the precompilation, hence every task of the CI, fail.

# The germ of the dual braid monoid of I₂(m), tabulated from its right covers: rows, the
# atoms r₀, …, r_{m-1} (the reflections, simples 2 to m + 1); columns, the simples 1, the
# reflections and the Coxeter element c (simple m + 2); 1 · rₖ = rₖ and rₖ · rₖ₊₁ = c.
function _dual_dihedral_germ(m::Integer)
    covers = zeros(Int, m, m + 2)
    for k in 0:(m - 1)
        covers[k + 1, 1] = k + 2
        covers[mod(k + 1, m) + 1, k + 2] = m + 2
    end
    return TableGerm(covers, 1)
end

function _precompile_workload()
    # B*(A₂) and B*(I₂(65)), tabulated (65 atoms take two words), and B⁺(A₃), lazy.
    germs = (_dual_dihedral_germ(3), _dual_dihedral_germ(65), CoxeterGerm([2 -1 0; -1 2 -1; 0 -1 2]))
    for G in germs, ordering in (LCMOrdering(), LCMOrdering(TrivialPreorder()))
        R = lcm_resolution(G, ordering)
        certify(R)
        homology(R, ℤ)
        homology(R, SignModule())
        ncells(R)
    end
    # The elements, their displays and their readings, on B*(A₂) and B*(I₂(65)).
    for G in germs[1:2]
        R = lcm_resolution(G)
        d = differential(R)
        x = basis(R[last(range(R))])[1]
        v = d(x)
        R(string(v)), R(string(x)), Cell(R, string(x)), G(string(G(1))), extend_scalars(R)(string(x))
        sprint(show, MIME"text/plain"(), R; context = :limit => true)
        sprint(show, MIME"text/plain"(), R)
        sprint(show, MIME"text/plain"(), basis(R); context = :limit => true)
        sprint(show, MIME"text/plain"(), v; context = :limit => true)
        sprint(show, MIME"text/plain"(), d)
    end
    return nothing
end

@setup_workload begin
    @compile_workload _precompile_workload()
end
# COV_EXCL_STOP

end # module GarsideHomology
