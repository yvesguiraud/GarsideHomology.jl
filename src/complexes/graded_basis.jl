#############################
# Graded bases of complexes #
#############################

"""
    GradedBasis{C <: AbstractChainComplex}

The concrete type of the graded bases of chain complexes, as returned by `basis(C)` for a chain complex `C`. If `X = basis(C)`, then `range(X)` is the range of the degrees of `C`, and, for `n` in `range(X)`, `X[n]` is the basis `basis(C[n])` of ``C_n``; a `BoundsError` is thrown outside these degrees.

The other operations are the following:
- `X[begin]` and `X[end]`: the bases of the lowest and of the highest degrees;
- `length(X)`: the number of degrees;
- `keys(X)` and `pairs(X)`: the degrees, and the pairs made of a degree and of its basis;
- the iteration: the bases, by increasing degree.

At the REPL, a graded basis is displayed with one line per degree, which is cut in the middle if it is too long; `show(io, X)` writes a summary line, with the degrees and the ranks.
"""
struct GradedBasis{C <: AbstractChainComplex}
    complex::C    # the complex C of basis(C)
end

"""
    basis(C::AbstractChainComplex) -> GradedBasis

Returns the graded basis of the complex `C`: a [`GradedBasis`](@ref) `X` such that `X[n] == basis(C[n])` holds for every degree `n` of `C`. This is a method of the function `basis` of AbstractAlgebra, as `basis(M)` for a module `M`.
"""
AbstractAlgebra.basis(C::AbstractChainComplex) = GradedBasis(C)

Base.range(X::GradedBasis) = range(X.complex)
Base.getindex(X::GradedBasis, n::Integer) = basis(X.complex[n])
Base.firstindex(X::GradedBasis) = first(range(X))
Base.lastindex(X::GradedBasis) = last(range(X))
Base.length(X::GradedBasis) = length(range(X))
Base.keys(X::GradedBasis) = range(X)

function Base.iterate(X::GradedBasis, n::Int = first(range(X)))
    n > last(range(X)) && return nothing
    return X[n], n + 1
end

Base.:(==)(X::GradedBasis, Y::GradedBasis) = range(X) == range(Y) && all(X[n] == Y[n] for n ∈ range(X))
Base.hash(X::GradedBasis, h::UInt) = hash(range(X), hash(:GradedBasis, h))

Base.show(io::IO, X::GradedBasis) =
    print(io, "GradedBasis in degrees ", range(X), ", ranks ", [length(X[n]) for n ∈ range(X)])

function Base.show(io::IO, ::MIME"text/plain", X::GradedBasis)
    print(io, "GradedBasis in degrees ", range(X))
    width = displaysize(io)[2]
    for n ∈ range(X)
        prefix = "  $n: "
        print(io, "\n", prefix)
        _print_limited(io, X[n], width - textwidth(prefix))
    end
end

# ---------------------------------- #
# Printing of long lists on one line #
# ---------------------------------- #

# Used by the displays of the graded bases (above) and of the complexes (display.jl)

# Prints the elements of v, separated by ", "
# If io has the property :limit, the line keeps within width characters: it contains as many elements as fit, taken alternately at the head and at the tail of v, with "…" between them, and the first element is always written
function _print_limited(io::IO, v::AbstractVector, width::Integer)
    n = length(v)
    text(k) = sprint(print, v[k]; context = io)
    if !(get(io, :limit, false)::Bool) || _fits(text, n, width)
        for k ∈ 1:n
            k > 1 && print(io, ", ")
            print(io, text(k))
        end
        return nothing
    end
    head, tail = String[], String[]
    used = 0                                 # width of the elements kept and of their separators
    i, j = 1, n
    from_head = true
    while i <= j
        s = text(from_head ? i : j)
        separator = isempty(head) && isempty(tail) ? 0 : 2
        reserve = j > i ? 5 : 0              # ", …, " if elements remain after this one
        isempty(head) || used + separator + textwidth(s) + reserve <= width || break
        used += separator + textwidth(s)
        if from_head
            push!(head, s)
            i += 1
        else
            pushfirst!(tail, s)
            j -= 1
        end
        from_head = !from_head
    end
    # Here some elements are left out, since they do not fit (all of them but the first one, if the first one alone is too wide)
    print(io, join(head, ", "))
    i <= j && print(io, isempty(tail) ? ", …" : ", …, ")
    print(io, join(tail, ", "))
    return nothing
end

# Tests whether the n elements whose texts are given by text, separated by ", ", fit in width characters
# Computed up to the first element that overflows, so that the texts of the following elements are not computed
function _fits(text, n::Integer, width::Integer)
    total = 0
    for k ∈ 1:n
        total += textwidth(text(k)) + (k > 1 ? 2 : 0)
        total > width && return false
    end
    return true
end
