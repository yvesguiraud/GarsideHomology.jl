#############################
# Bit sets of a fixed width #
#############################

# Used to encode sets of atoms of a germ, such as the set of left descents of a simple

# Marker type for the inner constructor, which builds a set directly from a tuple of K words (i.e. of values of type UInt64)
# The marker distinguishes this constructor from StaticBitSet{K}(itr): for instance, StaticBitSet{1}((0x05,)) is the set {5}, whereas the word 0x05 encodes the set {1, 3}
struct _Words end

"""
    StaticBitSet{K} <: AbstractSet{Int}

The concrete type of sets of integers in `1:(64*K)`, stored as `K` words of 64 bits. The integer `i` is stored as the bit of index `i - 1` (bits are indexed from `0`). The parameter `K` is part of the type: a germ with `N` atoms uses `K = cld(N, 64)`, i.e. the ceiling of `N` divided by 64.

A `StaticBitSet` is immutable, and its type is an isbits type, so that it is stored inline in arrays and returned without allocation.

The constructor `StaticBitSet{K}()` returns the empty set, and `StaticBitSet{K}(itr)` returns the set of the elements of `itr`, which must be integers in `1:(64*K)` (an `ArgumentError` is thrown otherwise).

The following methods are specialised, and work directly on the words of a `StaticBitSet`: `in`, iteration in increasing order, `length`, `isempty`, `first`, `issubset`, `union`, `intersect`, `setdiff`, `symdiff`, `isdisjoint` and `==`. Since `StaticBitSet{K}` is a subtype of `AbstractSet{Int}`, the generic methods for sets also apply, such as `collect`, `hash`, and the comparison and union with other kinds of sets.
"""
struct StaticBitSet{K} <: AbstractSet{Int}
    words::NTuple{K, UInt64}
    # The first line is counted only by some compiled instances in the coverage of Julia
    function StaticBitSet{K}(::_Words, words::NTuple{K, UInt64}) where {K}  # COV_EXCL_LINE
        K isa Int && K >= 1 || throw(ArgumentError("StaticBitSet{$K}: the parameter K must be an Int ≥ 1"))
        return new{K}(words)
    end
end

_bitset(words::NTuple{K, UInt64}) where {K} = StaticBitSet{K}(_Words(), words)

StaticBitSet{K}() where {K} = _bitset(ntuple(_ -> zero(UInt64), Val(K)))

function StaticBitSet{K}(itr) where {K}
    words = ntuple(_ -> zero(UInt64), Val(K))
    for i ∈ itr
        i isa Integer || throw(ArgumentError("StaticBitSet{$K}: the element $i is not an integer"))
        j = Int(i) - 1
        0 <= j < 64K || throw(ArgumentError("StaticBitSet{$K}: the element $i is not in 1:$(64K)"))
        k = (j >> 6) + 1
        words = Base.setindex(words, words[k] | (one(UInt64) << (j & 63)), k)
    end
    return _bitset(words)
end

@inline function Base.in(i::Integer, s::StaticBitSet{K}) where {K}
    j = Int(i) - 1
    0 <= j < 64K || return false
    @inbounds w = s.words[(j >> 6) + 1]
    return (w >> (j & 63)) & one(UInt64) != 0
end

@inline function Base.iterate(s::StaticBitSet{K}, state::Tuple{Int, UInt64} = (1, s.words[1])) where {K}
    k, w = state
    while w == 0
        k += 1
        k > K && return nothing
        @inbounds w = s.words[k]
    end
    return (64 * (k - 1) + trailing_zeros(w) + 1, (k, w & (w - one(UInt64))))
end

Base.length(s::StaticBitSet) = sum(count_ones, s.words)
Base.isempty(s::StaticBitSet) = all(iszero, s.words)

function Base.first(s::StaticBitSet)
    r = iterate(s)
    r === nothing && throw(ArgumentError("collection must be non-empty"))
    return r[1]
end

Base.:(==)(s::StaticBitSet{K}, t::StaticBitSet{K}) where {K} = s.words == t.words
Base.issubset(s::StaticBitSet{K}, t::StaticBitSet{K}) where {K} =
    all(iszero, map((a, b) -> a & ~b, s.words, t.words))
Base.isdisjoint(s::StaticBitSet{K}, t::StaticBitSet{K}) where {K} =
    all(iszero, map(&, s.words, t.words))

Base.union(s::StaticBitSet{K}, ts::StaticBitSet{K}...) where {K} =
    _bitset(foldl((a, t) -> map(|, a, t.words), ts; init = s.words))
Base.intersect(s::StaticBitSet{K}, ts::StaticBitSet{K}...) where {K} =
    _bitset(foldl((a, t) -> map(&, a, t.words), ts; init = s.words))
Base.setdiff(s::StaticBitSet{K}, t::StaticBitSet{K}) where {K} =
    _bitset(map((a, b) -> a & ~b, s.words, t.words))
Base.symdiff(s::StaticBitSet{K}, t::StaticBitSet{K}) where {K} =
    _bitset(map(xor, s.words, t.words))

Base.copy(s::StaticBitSet) = s

function Base.show(io::IO, s::StaticBitSet{K}) where {K}
    print(io, "StaticBitSet{", K, "}(")
    show(io, collect(s))
    print(io, ")")
end
