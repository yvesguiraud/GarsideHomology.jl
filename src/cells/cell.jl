####################
# Generating cells #
####################

# The type Cell wraps the index of a generating cell in its tree. A cell is written in bar form x₁|⋯|xₙ, behaves as the sequence of its letters, and can be obtained from its letters or from its displayed form
# The tree itself works with the indices of the cells (of type Int32)

"""
    Cell

The concrete type of the generating cells of an lcm resolution. A `Cell` contains the tree of the generating cells (see [`CellTree`](@ref)) and the index of the generating cell in this tree.

A generating cell is written in bar form `x₁|⋯|xₙ`, where the letters `xᵢ` are simples, written as words in the atoms (see [`GermElement`](@ref)); the generating cell of degree 0 is written `e`. The display follows the settings of [`Notation`](@ref). For example, `2|12` is a generating cell of degree 2 of the reduced lcm resolution of ``B⁺(A₂)``.

The bases of the modules of an lcm resolution `P` (see [`basis`](@ref)`(P[n])`, which is a [`CellBasis`](@ref)) are made of generating cells. A generating cell can also be obtained:
- from its bar form, as in `Cell(P, "2|12")`;
- from its letters, as in `Cell(P, G(2), G(1, 2))`;
- for the generating cell of degree 0, as `Cell(P)`.

If `x` is a generating cell of degree `n`, then `P(x)` returns the corresponding generator ``[x]`` of the free module of degree `n`. This generator can also be obtained directly from the bar form or from the letters of `x`, as in `P("2|12")` and `P(G(2), G(1, 2))`.

A generating cell `c` behaves as the sequence of its letters:
- `c[i]` is the `i`-th letter of `c`, as a `GermElement`, and `c[end]` is its last letter;
- `length(c)` is the degree of `c`;
- `collect(c)` and the iteration over `c` give the letters of `c`, from the first one.

The functions [`cell_weight`](@ref)`(c)`, [`cell_degree`](@ref)`(c)` and [`atom_sequence`](@ref)`(c)` return the weight of `c` (the product of its letters), its degree, and the sequence of the atoms that created it (which is its name in the snapshots).

Two generating cells are equal if they are the same generating cell of the same tree (the same object, in the sense of `===`). The function `isless` compares two generating cells of the same tree in the order of the construction, and throws an `ArgumentError` for generating cells of different trees. A `Cell` is treated as a scalar by broadcasting.
"""
struct Cell{T <: CellTree}
    tree::T
    index::Int32
end

Base.length(c::Cell) = cell_degree(c.tree, c.index)
Base.firstindex(c::Cell) = 1  # COV_EXCL_LINE (a constant, folded by the compiler)
Base.lastindex(c::Cell) = length(c)
Base.eltype(::Type{<:Cell{<:CellTree{G}}}) where {G} = GermElement{G}

function Base.getindex(c::Cell, i::Integer)
    n = length(c)
    1 <= i <= n || throw(BoundsError(c, i))
    return GermElement(c.tree.germ, bar_form(c.tree, c.index)[i]; check = false)
end

function Base.iterate(c::Cell, state = (bar_form(c.tree, c.index), 1))
    letters, i = state
    i > length(letters) && return nothing
    return GermElement(c.tree.germ, letters[i]; check = false), (letters, i + 1)
end

Base.broadcastable(c::Cell) = Ref(c)

"""
    cell_weight(c::Cell) -> GermElement

Returns the weight of the generating cell `c`, that is, the product of its letters, as a [`GermElement`](@ref).
"""
cell_weight(c::Cell) = GermElement(c.tree.germ, cell_weight(c.tree, c.index); check = false)

"""
    cell_degree(c::Cell) -> Int

Returns the degree of the generating cell `c`, that is, the number of its letters.
"""
cell_degree(c::Cell) = cell_degree(c.tree, c.index)

"""
    atom_sequence(c::Cell) -> Vector{GermElement}

Returns the sequence of the atoms ``α_1, …, α_n`` that created the generating cell `c = x₁|⋯|xₙ` and its ancestors, as `GermElement`s: for every ``1 ≤ i ≤ n``, the atom ``α_i`` created ``x_1|⋯|x_i`` from ``x_1|⋯|x_{i-1}``, so that ``x_1⋯x_i = (x_1⋯x_{i-1}) ∨ α_i`` holds (see [`CellTree`](@ref)). This sequence is the name of `c` in the snapshots (for example, `7.3.12`).
"""
atom_sequence(c::Cell) = [GermElement(c.tree.germ, a; check = false) for a ∈ atom_sequence(c.tree, c.index)]

Base.:(==)(c::Cell, d::Cell) = c.tree === d.tree && c.index == d.index
Base.hash(c::Cell, h::UInt) = hash(c.index, hash(objectid(c.tree), hash(:Cell, h)))

function Base.isless(c::Cell, d::Cell)
    c.tree === d.tree || throw(ArgumentError("isless: the two cells belong to different trees"))
    return c.index < d.index
end

# ------- #
# Display #
# ------- #

# Data needed to display the generating cells of a tree, computed once for each display
struct _CellWriter{W <: _SimpleWriter}
    simple::W
    bar_separator::String
    empty_cell::String
end

_CellWriter(T::CellTree, N::Notation) = _CellWriter(_SimpleWriter(T.germ, N), N.bar_separator, N.empty_cell)

# Displays the generating cell of index x of T in bar form
function _write_cell(io::IO, w::_CellWriter, T::CellTree, x::Integer)
    cell_degree(T, x) == 0 && return print(io, w.empty_cell)
    for (i, s) ∈ enumerate(bar_form(T, x))
        i > 1 && print(io, w.bar_separator)
        _write_simple(io, w.simple, s)
    end
    return nothing
end

Base.show(io::IO, c::Cell) = _write_cell(io, _CellWriter(c.tree, notation(io)), c.tree, c.index)

# ------- #
# Reading #
# ------- #

# Returns the generating cell of T whose letters are the simples of `letters`, and throws an ArgumentError naming `context` if there is none
# Computed by induction on the degree, from the generating cell of degree 0: the children of a generating cell have distinct letters, since an atom is not kept if its right lcm with the weight is that of an elder sibling
function _cell_of_letters(T::CellTree, letters, context::AbstractString)
    x = 1
    for s ∈ letters
        found = 0
        for y ∈ cell_children(T, x)
            if T.letter[y] == s
                found = y
                break
            end
        end
        found == 0 && throw(ArgumentError("$context is not a generating cell of the resolution"))
        x = found
    end
    return Cell(T, Int32(x))
end

# Returns the generating cell of T whose written form with the settings N is `text`
function _read_cell(T::CellTree, N::Notation, text::AbstractString)
    t = strip(text)
    t == N.empty_cell && return Cell(T, Int32(1))
    parts = split(t, N.bar_separator)
    letters = Int32[_parse_simple(T.germ, N, p; context = text) for p ∈ parts]
    return _cell_of_letters(T, letters, "\"$text\"")
end
