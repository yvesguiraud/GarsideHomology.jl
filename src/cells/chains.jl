######################
# Tree of the chains #
######################

# The chains of the Garside complex visited by the projection, stored as a prefix tree whose first nodes are the generating cells

"""
    ChainTree(T::CellTree)

The concrete type of the prefix trees of chains of the Garside complex used by the projection of an lcm resolution (see [`LCMProjectionData`](@ref)). Here, a *chain* of degree ``n`` is a sequence ``x_1|⋯|x_n`` of nontrivial simples whose product ``x_1⋯x_n`` is a simple, that is, a generating cell of the Garside complex.

The node of a chain ``x_1|⋯|x_n`` of degree ``n ≥ 1`` has the following data:
- its parent, the node of the chain ``x_1|⋯|x_{n-1}``;
- its letter ``x_n``;
- its degree ``n``.

The constructor `ChainTree(T)` returns the tree whose nodes are the generating cells of `T`, with the same indices; the other chains are added to the tree when the projection needs them. Hence, a chain is a generating cell of `T` if, and only if, its index is at most `ncells(T)`.
"""
struct ChainTree
    # Data of the node x at the position x in the vectors; the node 1 is the chain of degree 0
    parent::Vector{Int32}       # parent[x]: parent of the node x (0 for the node 1)
    letter::Vector{Int32}       # letter[x]: last letter of the node x, a simple (0 for the node 1)
    degree::Vector{UInt8}       # degree[x]: degree of the node x
    index::Dict{UInt64, Int32}  # index[_chain_key(p, s)]: child of the node p by the letter s
    ncells::Int                 # number of generating cells, which are the nodes 1:ncells
end

# Returns the key of the child of the node p by the letter s, which packs p and s in a UInt64
_chain_key(p::Integer, s::Integer) = (UInt64(UInt32(p)) << 32) | UInt64(UInt32(s))

function ChainTree(T::CellTree)
    n = ncells(T)
    index = Dict{UInt64, Int32}()
    sizehint!(index, n)
    for x ∈ 2:n
        key = _chain_key(T.parent[x], T.letter[x])
        haskey(index, key) && throw(ArgumentError("ChainTree: two children of the cell $(T.parent[x]) with the letter $(T.letter[x])"))
        index[key] = Int32(x)
    end
    return ChainTree(copy(T.parent), copy(T.letter), copy(T.degree), index, n)
end

# Returns the number of chains in the tree
_nchains(C::ChainTree) = length(C.parent)

# Returns the child of the node p by the letter s, or 0 if it is not in the tree
_child(C::ChainTree, p::Integer, s::Integer) = get(C.index, _chain_key(p, s), Int32(0))

# Returns the child of the node p by the letter s, after adding it to the tree if needed
function _child!(C::ChainTree, p::Integer, s::Integer)
    iszero(s) && throw(ArgumentError("ChainTree: the identity is not a letter of a chain"))
    key = _chain_key(p, s)
    x = get(C.index, key, Int32(0))
    iszero(x) || return x
    d = C.degree[p]
    d < typemax(UInt8) || throw(ArgumentError("ChainTree: degree larger than $(typemax(UInt8))"))
    push!(C.parent, Int32(p))
    push!(C.letter, Int32(s))
    push!(C.degree, d + 0x01)
    x = Int32(length(C.parent))
    C.index[key] = x
    return x
end

# Returns the letters of the chain x, from the first one
function _letters(C::ChainTree, x::Integer)
    n = Int(C.degree[x])
    w = Vector{Int32}(undef, n)
    y = Int(x)
    for i ∈ n:-1:1
        w[i] = C.letter[y]
        y = Int(C.parent[y])
    end
    return w
end

# Returns the vector a of the prefixes of the chain x of degree n: a[k + 1] is the node of its prefix of degree k, for 0 ≤ k ≤ n − 1 (and a = [1] if n = 0)
function _prefixes(C::ChainTree, x::Integer)
    n = Int(C.degree[x])
    a = Vector{Int32}(undef, max(n, 1))
    y = Int32(x)
    for k ∈ n:-1:1
        y = C.parent[y]
        a[k] = y
    end
    n == 0 && (a[1] = Int32(1))
    return a
end

# Returns the node of the chain obtained from the chain x by appending the letters letters[k], for k ∈ r, after adding the new nodes to the tree if needed
function _extend!(C::ChainTree, x::Integer, letters, r)
    y = Int32(x)
    for k ∈ r
        y = _child!(C, y, letters[k])
    end
    return y
end

function Base.show(io::IO, C::ChainTree)
    print(io, "ChainTree: ", _nchains(C), " chains, of which ", C.ncells, " cells")
end
