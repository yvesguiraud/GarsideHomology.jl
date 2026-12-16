################################
# Tree of the generating cells #
################################

# The generating cells of the lcm resolution of a germ for an ordering, stored as a prefix tree of integers

"""
    CellTree(G::AbstractGerm, ordering::LCMOrdering = LCMOrdering())

The concrete type of the trees of generating cells of lcm resolutions. The constructor `CellTree(G, ordering)` returns the tree of the generating cells of the lcm resolution of the germ `G` for the ordering `ordering`: its nodes are the generating cells, and the parent of a generating cell ``τ_1|⋯|τ_n`` is ``τ_1|⋯|τ_{n-1}``.

The node of a generating cell ``τ_1|⋯|τ_n`` of degree ``n ≥ 1`` has the following data:
- its parent, the generating cell ``τ_1|⋯|τ_{n-1}``, whose weight is denoted by ``ω``;
- its letter, the last letter ``τ_n``;
- its atom, the atom ``α`` that created it from its parent, so that ``ωτ_n = ω ∨ α`` holds, that is, ``τ_n = ω \\backslash (ω ∨ α)``;
- its weight ``τ_1⋯τ_n``;
- its degree ``n``.

The node of index `1` is the generating cell of degree 0, whose weight is the identity, and whose parent, letter and atom are given the value `0`.

The tree is built degree by degree, following the construction described in [`LCMOrdering`](@ref). The list of admissible atoms of a node (see [`admissible_atoms`](@ref)) is not stored separately: it is read in the tree itself, as the order of the root for the generating cell of degree 0, and as the list of the atoms of the elder siblings otherwise.

The generating cells are indexed by `1:ncells(T)` in the order of the construction: by increasing degree, then by increasing index of the parent, then in the order in which they are kept by the construction. Hence, the children of a node have consecutive indices, and the generating cells of degree `n` have the indices [`cell_range`](@ref)`(T, n)`; this range fixes the order of the basis of the free module of degree `n`.

The following accessors take the index of a generating cell in the tree:
- [`ncells`](@ref), [`cell_weight`](@ref), [`cell_degree`](@ref) and [`atom_sequence`](@ref) are exported, since they also read a [`Cell`](@ref);
- [`cell_range`](@ref), [`cell_letter`](@ref), [`cell_atom`](@ref), [`cell_children`](@ref), [`admissible_atoms`](@ref) and [`bar_form`](@ref) are public but not exported.
"""
struct CellTree{G <: AbstractGerm, O <: LCMOrdering}
    # Data of the node x at the position x in the vectors; the node 1 is the generating cell of degree 0
    germ::G
    ordering::O
    root_order::Vector{Int32}    # the atoms in the order of the root (the admissible atoms of the node 1)
    parent::Vector{Int32}        # parent[x]: parent of the node x (0 for the node 1)
    atom::Vector{Int32}          # atom[x]: atom that created the node x (0 for the node 1)
    letter::Vector{Int32}        # letter[x]: last letter of the node x, a simple (0 for the node 1)
    weight::Vector{Int32}        # weight[x]: weight of the node x, a simple
    degree::Vector{UInt8}        # degree[x]: degree of the node x
    child_start::Vector{Int32}   # the children of the node x are child_start[x]:(child_start[x + 1] - 1)
    degree_start::Vector{Int32}  # the nodes of degree n are degree_start[n + 1]:(degree_start[n + 2] - 1)
end

# Candidate for a child of a node of weight ω: an admissible atom a, the right lcm ω ∨ a, and the right complement ω \ (ω ∨ a)
const _Candidate = NamedTuple{(:atom, :lcm, :complement), NTuple{3, Int32}}

# Returns the candidate c in the form of a result of lcm_atom, as expected by precedes
_lcm_pair(c::_Candidate) = (lcm = c.lcm, complement = c.complement)

function CellTree(G::AbstractGerm, ordering::LCMOrdering = LCMOrdering())
    root = _root_order(ordering, G)
    parent = Int32[0]
    atom = Int32[0]
    letter = Int32[0]
    weight = Int32[one(G)]
    degree = UInt8[0]
    child_start = Int32[]
    buffer = Vector{_Candidate}(undef, natoms(G))
    B = typeof(left_descents(G, one(G)))
    x = 1
    while x <= length(parent)
        length(parent) < typemax(Int32) || throw(ArgumentError("CellTree: more than $(typemax(Int32)) generating cells"))
        push!(child_start, Int32(length(parent) + 1))
        # The admissible atoms of x: the order of the root for the node 1, and the atoms of the elder siblings of x otherwise
        lo = x == 1 ? 1 : Int(child_start[parent[x]])
        list = x == 1 ? view(root, 1:length(root)) : view(atom, lo:(x - 1))
        _expand!(parent, atom, letter, weight, degree, buffer, G, ordering.preorder, B, x, list)
        x += 1
    end
    push!(child_start, Int32(length(parent) + 1))
    return CellTree(G, ordering, root, parent, atom, letter, weight, degree, child_start,
                    _degree_starts(degree))
end

# Appends the children of the node x to the vectors of the tree
# Separate function, so that the weight ω of x is an argument and not a variable of the loop of CellTree
function _expand!(parent, atom, letter, weight, degree, buffer, G, P, ::Type{B}, x::Int, list) where {B}
    ω = weight[x]
    # 1. Computation of the candidates from the admissible atoms, before anything is appended to the tree
    k = 0
    for j ∈ list
        r = lcm_atom(G, ω, j)
        iszero(r.complement) &&
            throw(ArgumentError("CellTree: the admissible atom $j of the generating cell $x left-divides its weight $ω"))
        k += 1
        buffer[k] = (atom = Int32(j), lcm = Int32(r.lcm), complement = Int32(r.complement))
    end
    # 2. Stable sort of the candidates by the preorder at ω, tied candidates keeping the inherited order
    _sort_candidates!(buffer, k, P, G, ω)
    # 3. Selection: the atom a of a candidate is kept if no atom of an earlier candidate in the sorted list left-divides ω ∨ a
    d = degree[x]
    d < typemax(UInt8) || throw(ArgumentError("CellTree: degree larger than $(typemax(UInt8))"))
    seen = B()
    for i ∈ 1:k
        c = buffer[i]
        if isdisjoint(left_descents(G, c.lcm), seen)
            push!(parent, Int32(x))
            push!(atom, c.atom)
            push!(letter, c.complement)
            push!(weight, c.lcm)
            push!(degree, d + 0x01)
        end
        seen = union(seen, B((c.atom,)))
    end
    return nothing
end

# Sorts the candidates buffer[1:k] by the preorder P at ω, by an insertion sort, which is stable: a candidate moves before another one only if it strictly precedes it
# An insertion sort is enough, since the lists have at most N elements
function _sort_candidates!(buffer, k, P::AbstractLCMPreorder, G, ω)
    for i ∈ 2:k
        c = buffer[i]
        x = _lcm_pair(c)
        j = i - 1
        while j >= 1 && precedes(P, G, ω, x, _lcm_pair(buffer[j]))
            buffer[j + 1] = buffer[j]
            j -= 1
        end
        buffer[j + 1] = c
    end
    return buffer
end

# For the trivial preorder, all the right lcms are tied, and the inherited order is kept
_sort_candidates!(buffer, k, ::TrivialPreorder, G, ω) = buffer

# Returns the vector of the first indices of the nodes of each degree, followed by ncells + 1
# Uses the fact that the degrees of the nodes are nondecreasing, since the nodes are indexed in a breadth-first order
function _degree_starts(degree::Vector{UInt8})
    top = Int(degree[end])
    starts = Vector{Int32}(undef, top + 2)
    starts[1] = 1
    n = 0
    for x ∈ eachindex(degree)
        Int(degree[x]) >= n || throw(ArgumentError("CellTree: the degrees are not in breadth-first order"))
        while Int(degree[x]) > n
            n += 1
            starts[n + 1] = x
        end
    end
    starts[top + 2] = length(degree) + 1
    return starts
end

# --------- #
# Accessors #
# --------- #

"""
    ncells(T::CellTree) -> Int
    ncells(T::CellTree, n::Integer) -> Int
    ncells(P::LCMResolution) -> Int
    ncells(P::LCMResolution, n::Integer) -> Int

Returns the number of generating cells of `T`, or the number of its generating cells of degree `n` (which is `0` if `T` has no generating cell of degree `n`). For an lcm resolution `P`, these are the numbers of generating cells of its tree (see [`cell_tree`](@ref)). The numbers of generating cells by degree are `[ncells(P, n) for n ∈ range(P)]`.
"""
ncells(T::CellTree) = length(T.parent)
ncells(T::CellTree, n::Integer) = length(cell_range(T, n))

# Returns the largest degree of a generating cell of T
_top_degree(T::CellTree) = length(T.degree_start) - 2

# Returns the numbers of generating cells of T by degree, from degree 0
_degree_counts(T::CellTree) = [ncells(T, n) for n ∈ 0:_top_degree(T)]

"""
    cell_range(T::CellTree, n::Integer) -> UnitRange{Int}

Returns the range of the indices of the generating cells of degree `n`, in the order of the basis of the free module of degree `n`. The range is empty if `T` has no generating cell of degree `n`.
"""
cell_range(T::CellTree, n::Integer) =
    0 <= n <= _top_degree(T) ? (Int(T.degree_start[n + 1]):Int(T.degree_start[n + 2] - 1)) : (1:0)

"""
    cell_weight(T::CellTree, x::Integer) -> Int32

Returns the weight of the generating cell of index `x`, that is, the product of its letters, as a simple of the germ.
"""
cell_weight(T::CellTree, x::Integer) = T.weight[x]

"""
    cell_letter(T::CellTree, x::Integer) -> Int32

Returns the last letter of the generating cell of index `x`, which is a simple, or `0` for the generating cell of degree 0.
"""
cell_letter(T::CellTree, x::Integer) = T.letter[x]

"""
    cell_atom(T::CellTree, x::Integer) -> Int32

Returns the atom that created the generating cell of index `x` from its parent (see [`CellTree`](@ref)), or `0` for the generating cell of degree 0.
"""
cell_atom(T::CellTree, x::Integer) = T.atom[x]

"""
    cell_degree(T::CellTree, x::Integer) -> Int

Returns the degree of the generating cell of index `x`.
"""
cell_degree(T::CellTree, x::Integer) = Int(T.degree[x])

"""
    cell_children(T::CellTree, x::Integer) -> UnitRange{Int}

Returns the range of the indices of the children of the generating cell of index `x`, in the order in which they are kept by the construction.
"""
cell_children(T::CellTree, x::Integer) = Int(T.child_start[x]):Int(T.child_start[x + 1] - 1)

"""
    admissible_atoms(T::CellTree, x::Integer)

Returns the list of the admissible atoms of the generating cell of index `x`, in the inherited order, as a view of the tree. The admissible atoms of a generating cell are the candidates for the atoms of its children (see [`LCMOrdering`](@ref)): they are the atoms in the order of the root for the generating cell of degree 0, and the atoms of the elder siblings of `x`, in the order of their indices, otherwise.
"""
admissible_atoms(T::CellTree, x::Integer) =
    x == 1 ? view(T.root_order, 1:length(T.root_order)) : view(T.atom, Int(T.child_start[T.parent[x]]):(Int(x) - 1))

"""
    bar_form(T::CellTree, x::Integer) -> Vector{Int32}

Returns the vector `[τ₁, …, τₙ]` of the letters of the generating cell ``τ_1|⋯|τ_n`` of index `x`.
"""
bar_form(T::CellTree, x::Integer) = _path(T.letter, T, x)

"""
    atom_sequence(T::CellTree, x::Integer) -> Vector{Int32}

Returns the sequence of the atoms ``α_1, …, α_n`` that created the generating cell ``τ_1|⋯|τ_n`` of index `x` and its ancestors: for every ``1 ≤ i ≤ n``, the atom ``α_i`` created ``τ_1|⋯|τ_i`` from ``τ_1|⋯|τ_{i-1}``, so that ``τ_1⋯τ_i = (τ_1⋯τ_{i-1}) ∨ α_i`` holds. This sequence is the name of the generating cell in the snapshots (for example, `7.3.12`).
"""
atom_sequence(T::CellTree, x::Integer) = _path(T.atom, T, x)

# Returns the vector [field[x₁], …, field[xₙ]], where x₁, …, xₙ = x are the ancestors of the node x of degrees 1 to n
function _path(field::Vector{Int32}, T::CellTree, x::Integer)
    n = cell_degree(T, x)
    w = Vector{Int32}(undef, n)
    y = Int(x)
    for i ∈ n:-1:1
        w[i] = field[y]
        y = Int(T.parent[y])
    end
    return w
end

# The first line is counted only by some compiled instances in the coverage of Julia
function Base.show(io::IO, T::CellTree)  # COV_EXCL_LINE
    print(io, "CellTree: ", ncells(T), " cells, by degree ", _degree_counts(T), ", ")
    show(io, T.ordering)
end
