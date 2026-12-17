###################
# LCM resolutions #
###################

# The lcm resolution of a germ, as a chain complex of free bimodules

"""
    CellBasis{T <: CellTree} <: AbstractVector{Cell{T}}

The concrete type of the bases of the modules of lcm resolutions: the basis of the module of degree `n` is made of the generating cells of degree `n` of the tree `T`, as [`Cell`](@ref)s, in the order of the indices [`cell_range`](@ref)`(T, n)`. The generating cells are created when they are accessed.

A `CellBasis` is a vector that also contains the tree of the generating cells. Hence, from a complex whose bases are `CellBasis`es, such as an lcm resolution, one can recover this tree (see [`cell_tree`](@ref)), and thus obtain the generating cells (see [`Cell`](@ref)). A `CellBasis` is displayed as a vector of generating cells in bar form.
"""
struct CellBasis{T <: CellTree} <: AbstractVector{Cell{T}}
    tree::T
    degree::Int
end

Base.size(B::CellBasis) = (ncells(B.tree, B.degree),)
Base.IndexStyle(::Type{<:CellBasis}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(B::CellBasis, i::Int)
    @boundscheck checkbounds(B, i)
    return Cell(B.tree, Int32(first(cell_range(B.tree, B.degree)) + i - 1))
end

Base.showarg(io::IO, B::CellBasis, toplevel::Bool) = print(io, "CellBasis of degree ", B.degree)
Base.show(io::IO, B::CellBasis) = print(io, "CellBasis of degree ", B.degree, " with ", length(B), " cells")

# Two bases having the same tree and the same degree are equal, without comparing their elements
# Otherwise, two bases are equal only if both are empty
Base.:(==)(A::CellBasis, B::CellBasis) =
    A.tree === B.tree && A.degree == B.degree || isempty(A) && isempty(B)

# -------------------------------- #
# Hooks of the Complexes submodule #
# -------------------------------- #

# Methods of the hooks of the bases of the Complexes submodule, for the generating cells: a generator [x] is written with the bar form of x between brackets, and [] for the generating cell of degree 0

struct _CellGenerators{W <: _CellWriter}
    cells::W
    empty::String
end

Complexes._generator_writer(B::CellBasis, N::Notation) = _CellGenerators(_CellWriter(B.tree, N), N.empty_cell_in_module)

function Complexes._write_generator(io::IO, w::_CellGenerators, B::CellBasis, i::Integer)
    B.degree == 0 && return print(io, w.empty)
    print(io, "[")
    _write_cell(io, w.cells, B.tree, first(cell_range(B.tree, B.degree)) + i - 1)
    print(io, "]")
    return nothing
end

function Complexes._basis_index(B::CellBasis, x::Cell)
    x.tree === B.tree && cell_degree(x) == B.degree ||
        throw(ArgumentError("the generating cell $x is not in the basis (the generating cells of degree $(B.degree) of its tree)"))
    return Int(x.index) - first(cell_range(B.tree, B.degree)) + 1
end

# Returns the generating cell of T whose display with the settings N is `text`, and the generating cell of degree 0 if `text` is empty (for the generator [])
_written_cell(T::CellTree, N::Notation, text::AbstractString) =
    isempty(strip(text)) ? Cell(T, Int32(1)) : _read_cell(T, N, text)

Complexes._find_in_basis(B::CellBasis, N::Notation, text::AbstractString, ::AbstractString) =
    Complexes._basis_index(B, _written_cell(B.tree, N, text))

Complexes._basis_degree(B::CellBasis) = B.degree

# Returns the degree and the index in the basis of the generating cell displayed as `text`
function Complexes._find_generator(B::CellBasis, ::AbstractChainComplex, N::Notation, text::AbstractString)
    c = _written_cell(B.tree, N, text)
    n = cell_degree(c)
    return (n, Int(c.index) - first(cell_range(B.tree, n)) + 1)
end

Complexes._generator_degree(::CellBasis, x::Cell) = cell_degree(x)

# Methods of the hooks of the detailed displays (display.jl of the Complexes submodule): the title of the section of the generating cells, the omission of the boundaries of degree 1 (a[] - []a) with :limit, and the generating cells in bar form
Complexes._basis_title(::CellBasis) = "Cells"  # COV_EXCL_LINE (a constant, folded by the compiler)
Complexes._omits_first_boundaries(::CellBasis) = true  # COV_EXCL_LINE (a constant, folded by the compiler)
Complexes._write_plain_generator(io::IO, w::_CellGenerators, B::CellBasis, i::Integer) =
    _write_cell(io, w.cells, B.tree, first(cell_range(B.tree, B.degree)) + i - 1)

const _LCMMatrix = LabelledSparseMatrix{NTuple{2, Int32}, Int}

"""
    LCMResolution <: GarsideHomology.Complexes.AbstractChainComplex

The concrete type of the lcm resolutions of germs, as returned by [`lcm_resolution`](@ref). An `LCMResolution` is a chain complex of free bimodules over `MonoidAlgebra(ZZ, G, :both)`, where `G` is the germ, and it contains the tree of its generating cells (see [`cell_tree`](@ref)), hence the germ and the lcm ordering.

An `LCMResolution` implements the interface of `AbstractChainComplex` (`range`, `P[n]`, [`differential`](@ref), `base_ring`) through the `ChainComplex` that it contains, whose bases are [`CellBasis`](@ref)es. The function [`extend_scalars`](@ref) returns a `ChainComplex` over `ℤ` with the same bases. The functions that need more information than what a chain complex provides, such as the writing of snapshots (see [`write_snapshot`](@ref)), have specialised methods for the type `LCMResolution`.

If `P` is an `LCMResolution`, then the following functions are available:
- for generating cells: `basis(P[n])`, `basis(P)`, `Cell(P, "2|12")` and `Cell(P, G(2), G(1, 2))`;
- for elements of the modules (see [`BasedFreeModuleElement`](@ref)): `P(x)` for the generator `[x]` of a generating cell `x`, `P("2|12")` or `P(G(2), G(1, 2))`, and `P("2×1[2]1 - [1]")`;
- for the differential (see [`Differential`](@ref)): `d = differential(P)`, `d(x)` for a generating cell or an element `x`.

The detailed display of `P` shows the generating cells of each degree and their boundaries `d(x)`, possibly cut to fit the screen. The call `show(stdout, "text/plain", P)`, or the same call with a file instead of `stdout`, displays the whole resolution.
"""
struct LCMResolution{G <: AbstractGerm, O <: LCMOrdering, R <: MonoidAlgebra, M <: AbstractModule} <:
       AbstractChainComplex{R, _LCMMatrix}
    tree::CellTree{G, O}
    complex::ChainComplex{R, M, _LCMMatrix}
    function LCMResolution(tree::CellTree{G, O}, complex::ChainComplex{R, M, _LCMMatrix}) where {G, O, R, M}
        A = base_ring(complex)
        A.side === :both && A.monoid === tree.germ ||
            throw(ArgumentError("LCMResolution: the complex is not over the bimodules of the germ of the tree"))
        for n ∈ range(complex)
            b = basis(complex[n])
            b isa CellBasis && b.tree === tree && b.degree == n ||
                throw(ArgumentError("LCMResolution: the basis of degree $n is not the basis of the generating cells of degree $n of the tree"))
        end
        return new{G, O, R, M}(tree, complex)
    end
end

Base.range(R::LCMResolution) = range(R.complex)
ncells(R::LCMResolution) = ncells(R.tree)
ncells(R::LCMResolution, n::Integer) = ncells(R.tree, n)
Base.getindex(R::LCMResolution, n::Integer) = R.complex[n]
Complexes.differential(R::LCMResolution, n::Integer) = differential(R.complex, n)
AbstractAlgebra.base_ring(R::LCMResolution) = base_ring(R.complex)

function Base.show(io::IO, R::LCMResolution)
    T = R.tree
    terms = sum((nnz(differential(R, n)) for n ∈ first(range(R)):(last(range(R)) - 1)); init = 0)
    print(io, "LCMResolution: ", ncells(T), " cells, by degree ", _degree_counts(T), ", ", terms,
          " terms, germ ", nameof(typeof(T.germ)), " with ", natoms(T.germ), " atoms, ")
    show(io, T.ordering)
end

"""
    lcm_resolution(G::AbstractGerm, ordering::LCMOrdering = LCMOrdering())
    lcm_resolution(data::LCMProjectionData)

Returns the lcm resolution of the germ `G` for the lcm ordering `ordering`, as an [`LCMResolution`](@ref), which is a chain complex over `MonoidAlgebra(ZZ, G, :both)`. It is the free resolution of the monoid algebra ``ℤM`` by free ``ℤM``-bimodules obtained from the Garside complex by collapsing some of its chains (see [`LCMOrdering`](@ref), [`CellTree`](@ref) and [`LCMProjectionData`](@ref)).

The basis of the module `P[n]` of degree `n` is made of the generating cells of degree `n` (see [`CellBasis`](@ref)). The matrix `differential(P, n)` of the differential from degree `n + 1` to degree `n` is a [`LabelledSparseMatrix`](@ref) whose column `j` is the boundary of the `j`-th generating cell of degree `n + 1`: a term ``c·σ[y]τ`` is stored as the coefficient ``c``, with the label ``(σ, τ)``, in the row of ``y``.

The functions described in the [Homology of monoids](homology.md) page (e.g. `homology(P, ℤ)`) compute the homology of the monoid from the lcm resolution in different modules of coefficients. Since the monoid is a Garside monoid, this homology is also that of its enveloping group, with the same coefficients (this does not hold for a general monoid, see the page Mathematical background of the User guide).

The main uses are:
- `lcm_resolution(G)`, the reduced lcm resolution (see [`ComplementDeglex`](@ref));
- `lcm_resolution(G, LCMOrdering(TrivialPreorder(); root_order = atoms))`, the order resolution of Dehornoy and Lafont for the order of the atoms given by `atoms`;
- if Chevie is loaded, `lcm_resolution(M, ordering)` for a `BraidMonoid` or a `DualBraidMonoid` `M`, which returns the lcm resolution of its germ, that is, `lcm_resolution(germ(M), ordering)` (see [`germ`](@ref)).

The method with a germ discards the memo of the projection at the end of the computation. The method with projection data `data` (see [`LCMProjectionData`](@ref)) computes the boundaries from these data, keeping the memo.
"""
lcm_resolution(G::AbstractGerm, ordering::LCMOrdering = LCMOrdering()) =
    lcm_resolution(LCMProjectionData(CellTree(G, ordering)))

function lcm_resolution(P::LCMProjectionData)
    T = P.tree
    A = MonoidAlgebra(Complexes.AbstractAlgebra.ZZ, T.germ, :both)
    top = _top_degree(T)
    modules = [BasedFreeModule(A, CellBasis(T, n)) for n ∈ 0:top]
    maps = _LCMMatrix[_differential_matrix(P, n) for n ∈ 0:(top - 1)]
    return LCMResolution(T, ChainComplex(modules, maps; lo = 0))
end

# Returns the matrix of dₙ : Pₙ₊₁ -> Pₙ
# Computed column by column from the boundaries, whose normal form (sorted by generating cell, then by labels) gives the canonical storage of the sparse matrix
function _differential_matrix(P::LCMProjectionData, n::Integer)
    T = P.tree
    rows, columns = cell_range(T, n), cell_range(T, n + 1)
    first_row = first(rows)
    colptr = Vector{Int}(undef, length(columns) + 1)
    colptr[1] = 1
    rowval = Int32[]
    label = NTuple{2, Int32}[]
    nzval = Int[]
    buffer = BimoduleTerm[]
    for (j, x) ∈ enumerate(columns)
        _boundary!(buffer, P, x)
        for t ∈ buffer
            push!(rowval, Int32(t.cell - first_row + 1))
            push!(label, (t.left, t.right))
            push!(nzval, Int(t.coef))
        end
        colptr[j + 1] = length(rowval) + 1
    end
    return LabelledSparseMatrix(length(rows), length(columns), colptr, rowval, label, nzval)
end

"""
    cell_tree(P::LCMResolution) -> CellTree
    cell_tree(C::AbstractChainComplex) -> CellTree

Returns the tree of the generating cells of the lcm resolution `P`, or of the complex `C`, which must be an lcm resolution or a complex obtained from it by extension of scalars. The tree is obtained from the bases of its modules, and an `ArgumentError` is thrown if these bases are not made of generating cells.
"""
cell_tree(R::LCMResolution) = R.tree

"""
    (C::AbstractChainComplex)(x::Cell)

Returns the generator ``[x]`` corresponding to the generating cell `x` in the module of the degree of `x`, for a complex `C` whose bases are made of generating cells: `C(x)` is `C[n](x)` if `x` has degree `n`.
"""
function (C::AbstractChainComplex)(x::Cell)
    return C[cell_degree(x)](x)
end

"""
    (C::AbstractChainComplex)(letters::GermElement...)

Returns the generator ``[x]`` of the generating cell `x = x₁|⋯|xₙ` given by the list `letters = x₁, …, xₙ`, for a complex `C` whose bases are made of generating cells (e.g. an lcm resolution). An `ArgumentError` is thrown if `letters` are not those of a generating cell.

For example, if `P` is the reduced lcm resolution of ``B⁺(A₂)``, then `P(G(2), G(1, 2))` is the generator `[2|12]`, and `P()` is the generator `[]`.

The generating cell itself is given by [`Cell`](@ref)`(P, G(2), G(1, 2))`.
"""
(C::AbstractChainComplex)(letters::GermElement...) = C(Cell(C, letters...))

"""
    Cell(C::AbstractChainComplex, text::AbstractString)
    Cell(C::AbstractChainComplex, letters::GermElement...)

Returns the generating cell of the complex `C`, whose bases must be made of generating cells (e.g. an lcm resolution), given either by its bar form `text` (as displayed by the settings) or by its `letters`. An `ArgumentError` is thrown if `text` or `letters` do not give a generating cell of `C`.

For example, `Cell(P, "2|12")` and `Cell(P, G(2), G(1, 2))` both return the generating cell `2|12`, and `Cell(P, "e")` and `Cell(P)` both return the generating cell of degree 0.

Calling the complex instead returns the corresponding generator: `P("2|12")` and `P(G(2), G(1, 2))` both return the generator `[2|12]`.
"""
Cell(C::AbstractChainComplex, text::AbstractString) = _read_cell(cell_tree(C), notation(), text)

function Cell(C::AbstractChainComplex, letters::GermElement...)
    T = cell_tree(C)
    for s ∈ letters
        s.germ === T.germ || throw(ArgumentError("Cell: the letters must be elements of the germ of the resolution"))
    end
    return _cell_of_letters(T, (s.index for s ∈ letters), join(letters, '|'))
end

function cell_tree(C::AbstractChainComplex)
    b = basis(C[first(range(C))])
    b isa CellBasis || throw(ArgumentError("cell_tree: the complex is not an lcm resolution (its bases are not CellBasis)"))
    return b.tree
end
