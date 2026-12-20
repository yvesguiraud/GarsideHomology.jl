################################
# Elements of the free modules #
################################

# The elements of the free modules with a fixed basis are sparse vectors over the basis, with the labels of the monoid algebra; they are written as sums of terms c×σ[x]τ, and read from this form
# The differential of a complex, as an object, is applied to them

# -------------------- #
# Hooks of the monoids #
# -------------------- #

# Writing, reading and multiplication of the labels, and conversion between the labels and the elements of the monoid
# The default methods write a label as its index (the identity being written as in the current notation), and only multiply by the identity; the germs of GarsideHomology write the labels as words in the atoms, and multiply them in the germ (src/germs/elements.jl)

# Writer of the labels of a monoid by their indices, computed once for a given display
struct _IndexedLabels
    identity::String    # the identity, as written with the display settings
end

# Returns the writer of the labels of the monoid with the settings N
_label_writer(::AbstractMonoid, N::Notation) = _IndexedLabels(N.identity)

# Writes the label l
_write_label(io::IO, w::_IndexedLabels, l::Integer) = iszero(l) ? print(io, w.identity) : print(io, l)

# Tests whether the written labels can begin with a digit, in which case a marker separates a coefficient from a label written after it
_digit_labels(::_IndexedLabels) = true  # COV_EXCL_LINE (a constant, folded by the compiler)

# Returns the label written text, where context is the expression read, quoted in the messages
function _read_label(::AbstractMonoid, N::Notation, text::AbstractString, context::AbstractString)
    t = strip(text)
    t == N.identity && return Int32(0)
    l = tryparse(Int32, t)
    l !== nothing && l >= 0 && return l
    throw(ArgumentError("cannot read \"$context\": \"$t\" is not an element of the monoid"))
end

# Returns the label of the product of the elements of labels a and b, or nothing if this product has no label (e.g. for a germ, if ab is not a simple)
_label_product(::AbstractMonoid, a::Integer, b::Integer) =
    iszero(a) ? Int32(b) : iszero(b) ? Int32(a) : nothing

# Returns the label of an element of the monoid given by the user, and the element of a label
_label_code(::AbstractMonoid, s::Integer) = Int32(s)
_label_value(::AbstractMonoid, l::Int32) = l

# ------------------ #
# Hooks of the bases #
# ------------------ #

# Writing of a generator in brackets, search for a generator from its descriptor or from its written form, and degree of a generator
# The default methods use the printed forms of the descriptors of the basis; the bases of generating cells of GarsideHomology write and read the generating cells in bar form (src/resolution.jl)

# Returns the writer of the generators of the basis with the settings N
_generator_writer(::AbstractVector, N::Notation) = N

# Writes the generator of index i of the basis b, in brackets
_write_generator(io::IO, ::Notation, b::AbstractVector, i::Integer) = print(io, "[", b[i], "]")

# Returns the index of the element x in the basis b (throws an ArgumentError if x is not in b)
function _basis_index(b::AbstractVector, x)
    i = findfirst(isequal(x), b)
    i === nothing && throw(ArgumentError("$(repr(x)) is not an element of the basis"))
    return Int(i)
end

# Returns the index in the basis b of the element written text
function _find_in_basis(b::AbstractVector, ::Notation, text::AbstractString, context::AbstractString)
    t = strip(text)
    i = findfirst(x -> string(x) == t, b)
    i === nothing && throw(ArgumentError("cannot read \"$context\": \"$t\" is not an element of the basis"))
    return Int(i)
end

# Returns the degree of the elements of the basis b if b knows it, and nothing otherwise
_basis_degree(::AbstractVector) = nothing  # COV_EXCL_LINE (a constant, folded by the compiler)

# Returns the degree and the index of the generator of C written text, where b0 is the basis of the lowest degree, which selects the method by its type
# The default method looks for the element of the bases whose printed form is text, in all the degrees
function _find_generator(::AbstractVector, C::AbstractChainComplex, ::Notation, text::AbstractString)
    t = strip(text)
    found = [(n, i) for n ∈ range(C) for (i, x) ∈ enumerate(basis(C[n])) if string(x) == t]
    isempty(found) && throw(ArgumentError("\"$text\" is not a generator of the complex"))
    length(found) == 1 ||
        throw(ArgumentError("\"$text\" names generators in several places (degrees $(unique(first.(found))))"))
    return only(found)
end

# Returns the degree of the generator x of C
# By default, a descriptor does not know its degree, and an ArgumentError is thrown
_generator_degree(::AbstractVector, x) =
    throw(ArgumentError("$(repr(x)) does not know its degree: apply the differential to C[n](x)"))

# ----------------------- #
# Elements of the modules #
# ----------------------- #

"""
    BasedFreeModuleElement{M <: BasedFreeModule, L, Tv}

The concrete type of the elements of the free modules with a fixed basis (see [`BasedFreeModule`](@ref)). Such an element is a finite sum of terms ``c·σ[x]τ``, where ``[x]`` is the generator given by an element ``x`` of the basis, ``c`` is an integer and, over a monoid algebra, ``σ`` and ``τ`` are elements of the monoid on the sides of the module: on both sides for bimodules, on one side for left or right modules, and on no side over the base ring. An element is stored as sorted vectors of indices, labels and coefficients (of type `Int`, with checked arithmetic), without zero coefficients, so that two elements of a module are equal if, and only if, their vectors are equal. The terms are sorted by generator, in the order of the basis, then, for bimodules, by ``τ``, then by ``σ``, so that the terms of the shape ``σ[x]`` come before those of the shape ``[x]τ``.

The elements of a module `M` are built by the following calls:
- `M(x)`: the generator `[x]` given by an element `x` of the basis (a [`Cell`](@ref GarsideHomology.Cell) for a resolution);
- `M(text)`: the element written `text`, as in `M("2×12[1|21]3 - [2|12]")`, where a text without brackets denotes a generator, as in `M("2|12")`;
- `M(v)`, over a ring: the element whose coefficients on the basis are the entries of the integer vector `v`;
- `zero(M)`: the zero element.

An `ArgumentError` is thrown if `x` is not an element of the basis, if `text` cannot be read, or if `v` does not have the length `rank(M)`. For a complex `C`, the calls `C(text)` and, for a resolution, `C(x)` for a generating cell `x` find the module of the element themselves (see [`AbstractChainComplex`](@ref)).

The operations are the following:
- `v + w`, `v - w`, `-v`, `c * v` and `v * c`: the sum, the difference, the opposite, and the multiples by an integer `c`;
- `σ * v` and `v * τ`: the actions of elements of the monoid on the sides of the module, given as [`GermElement`](@ref GarsideHomology.GermElement)s (an `ArgumentError` is thrown if a product is not a simple);
- `v == w`, `hash(v)` and `iszero(v)`: the equality, the hash, and the test of zero;
- `parent(v)`: the module of `v`;
- `v[x]` over a ring, `v[σ, x]` for a left module, `v[x, τ]` for a right module, and `v[σ, x, τ]` for a bimodule: the coefficient of the corresponding term;
- the iteration: the terms, as tuples `(c, σ, x, τ)`, where `nothing` stands for an absent side;
- `length(v)`: the number of terms;
- `Vector(v)` and `SparseVector(v)`, over a ring: the vector of the coefficients on the basis, of length `rank(M)`.

An element is written as a sum of terms, as in `2×12[1|21]3 - [2|12]`, following the display settings (see [`Notation`](@ref)): the identity is omitted on both sides, and so are the coefficients ``±1``; the generator given by the generating cell of degree ``0`` is written `[]`; a marker `×` separates a coefficient from what follows it if the elements of the monoid are written with digits.
"""
struct BasedFreeModuleElement{M <: BasedFreeModule, L, Tv}
    parent::M                   # the module
    indices::Vector{Int32}      # indices[k]: index in the basis of the generator of the term k
    labels::Vector{L}           # labels[k]: label of the term k (nothing over a ring)
    coefficients::Vector{Tv}    # coefficients[k]: coefficient of the term k
end

# Returns the type of the labels of the elements of M, which is Nothing over a ring
_element_label_type(::BasedFreeModule{<:AbstractAlgebra.Ring}) = Nothing  # COV_EXCL_LINE (a constant, folded by the compiler)
_element_label_type(M::BasedFreeModule{<:MonoidAlgebra}) = label_type(M.ring)

# Returns the label of the identity for labels of type L (nothing over a ring)
_identity_label(::Type{Nothing}) = nothing  # COV_EXCL_LINE (a constant, folded by the compiler)
_identity_label(::Type{L}) where {L} = identity_label(L)  # COV_EXCL_LINE (a constant, folded by the compiler)

# Returns the key that sorts the terms by generator, then, for bimodules, by τ, then by σ, so that the terms σ[x] come before the terms [x]τ (as in d[a] = a[] - []a)
_order_key(i::Int32, ::Nothing) = (i, Int32(0), Int32(0))
_order_key(i::Int32, l::Int32) = (i, l, Int32(0))
_order_key(i::Int32, l::NTuple{2, Int32}) = (i, l[2], l[1])

# Returns the element of M that is the sum of the terms (I[k], L[k], V[k]), in normal form: the terms are sorted by generator and label (see _order_key), the terms with the same generator and label are summed (with a check of overflow), and the terms with a zero coefficient are removed
function _element(M::BasedFreeModule, I::Vector{Int32}, L::Vector, V::Vector{Int})
    p = sortperm([_order_key(I[k], L[k]) for k ∈ eachindex(I)])
    indices, labels, coefficients = Int32[], similar(L, 0), Int[]
    for k ∈ p
        if !isempty(indices) && indices[end] == I[k] && labels[end] == L[k]
            coefficients[end] = Base.checked_add(coefficients[end], V[k])
        else
            push!(indices, I[k])
            push!(labels, L[k])
            push!(coefficients, V[k])
        end
    end
    keep = findall(!iszero, coefficients)
    return BasedFreeModuleElement(M, indices[keep], labels[keep], coefficients[keep])
end

# Returns the generator of index i of M
_element_of_generator(M::BasedFreeModule, i::Integer) =
    BasedFreeModuleElement(M, Int32[i], [_identity_label(_element_label_type(M))], [1])

(M::BasedFreeModule)(x) = _element_of_generator(M, _basis_index(M.basis, x))
(M::BasedFreeModule)(text::AbstractString) = _read_element(M, text)

function (M::BasedFreeModule{<:AbstractAlgebra.Ring})(v::AbstractVector{<:Integer})
    length(v) == rank(M) ||
        throw(ArgumentError("BasedFreeModule: the vector of coefficients has a wrong length ($(length(v)) instead of the rank $(rank(M)))"))
    keep = findall(!iszero, v)
    return BasedFreeModuleElement(M, Int32.(keep), fill(nothing, length(keep)), Int[v[k] for k ∈ keep])
end

Base.zero(M::BasedFreeModule) = _element(M, Int32[], _element_label_type(M)[], Int[])
Base.zero(v::BasedFreeModuleElement) = zero(v.parent)
Base.iszero(v::BasedFreeModuleElement) = isempty(v.indices)
Base.parent(v::BasedFreeModuleElement) = v.parent
Base.length(v::BasedFreeModuleElement) = length(v.indices)

# Checks that v and w belong to the same module, for the operation op (throws an ArgumentError otherwise)
function _same_module(v::BasedFreeModuleElement, w::BasedFreeModuleElement, op::AbstractString)
    v.parent === w.parent || v.parent == w.parent ||
        throw(ArgumentError("$op: the two elements belong to different modules"))
    return nothing
end

function Base.:+(v::BasedFreeModuleElement, w::BasedFreeModuleElement)
    _same_module(v, w, "+")
    return _element(v.parent, vcat(v.indices, w.indices), vcat(v.labels, w.labels), vcat(v.coefficients, w.coefficients))
end

Base.:-(v::BasedFreeModuleElement) =
    BasedFreeModuleElement(v.parent, copy(v.indices), copy(v.labels), Base.checked_neg.(v.coefficients))
Base.:-(v::BasedFreeModuleElement, w::BasedFreeModuleElement) = (_same_module(v, w, "-"); v + (-w))

function Base.:*(c::Integer, v::BasedFreeModuleElement)
    iszero(c) && return zero(v)
    return BasedFreeModuleElement(v.parent, copy(v.indices), copy(v.labels), [Base.checked_mul(Int(c), a) for a ∈ v.coefficients])
end
Base.:*(v::BasedFreeModuleElement, c::Integer) = c * v

Base.:(==)(v::BasedFreeModuleElement, w::BasedFreeModuleElement) =
    (v.parent === w.parent || v.parent == w.parent) && v.indices == w.indices && v.labels == w.labels &&
    v.coefficients == w.coefficients
Base.hash(v::BasedFreeModuleElement, h::UInt) =
    hash(v.coefficients, hash(v.labels, hash(v.indices, hash(rank(v.parent), hash(:BasedFreeModuleElement, h)))))

# Returns σ·v (side = :left) or v·τ (side = :right), where s is the label of σ or τ
function _act(v::BasedFreeModuleElement, side::Symbol, monoid, s::Int32)
    A = v.parent.ring
    A isa MonoidAlgebra || throw(ArgumentError("an element of a module over a ring has no action of the monoid"))
    A.monoid === monoid || throw(ArgumentError("the element of the monoid is not one of the monoid of the module"))
    A.side === :both || A.side === side ||
        throw(ArgumentError("a module of $(A.side) modules has no action on the $side"))
    labels = similar(v.labels)
    for k ∈ eachindex(v.labels)
        labels[k] = _acted_label(A, side, v.labels[k], s)
    end
    return _element(v.parent, copy(v.indices), labels, copy(v.coefficients))
end

# Returns the label of the product of the elements of labels a and b, which must be a simple (throws an ArgumentError otherwise)
function _product_label(A::MonoidAlgebra, a::Integer, b::Integer)
    p = _label_product(A.monoid, a, b)
    p === nothing && throw(ArgumentError("MonoidAlgebra: a product of elements of the monoid is not a simple (products in normal form not supported yet)"))
    return Int32(p)
end

# Returns the label of σ·l (side = :left) or l·τ (side = :right), where s is the label of σ or τ
_acted_label(A::MonoidAlgebra, side::Symbol, l::Int32, s::Int32) =
    side === :left ? _product_label(A, s, l) : _product_label(A, l, s)
_acted_label(A::MonoidAlgebra, side::Symbol, l::NTuple{2, Int32}, s::Int32) =
    side === :left ? (_product_label(A, s, l[1]), l[2]) : (l[1], _product_label(A, l[2], s))

# Returns the coefficient in v of the term of label l whose generator has the index i
function _coefficient(v::BasedFreeModuleElement, i::Integer, l)
    for k ∈ eachindex(v.indices)
        v.indices[k] == i && v.labels[k] == l && return v.coefficients[k]
    end
    return zero(eltype(v.coefficients))
end

# Coefficients of the terms: v[x] over a ring, v[σ, x] or v[x, τ] for left or right modules, and v[σ, x, τ] for bimodules
Base.getindex(v::BasedFreeModuleElement{<:Any, Nothing}, x) = _coefficient(v, _basis_index(v.parent.basis, x), nothing)

function Base.getindex(v::BasedFreeModuleElement{<:Any, Int32}, a, b)
    A = v.parent.ring
    A.side === :left && return _coefficient(v, _basis_index(v.parent.basis, b), _label_code(A.monoid, a))
    return _coefficient(v, _basis_index(v.parent.basis, a), _label_code(A.monoid, b))
end

function Base.getindex(v::BasedFreeModuleElement{<:Any, NTuple{2, Int32}}, σ, x, τ)
    A = v.parent.ring
    return _coefficient(v, _basis_index(v.parent.basis, x), (_label_code(A.monoid, σ), _label_code(A.monoid, τ)))
end

# Returns the elements of the monoid on the two sides of the label l, as given to the user (nothing for an absent side)
_sides(::BasedFreeModule, ::Nothing) = (nothing, nothing)  # COV_EXCL_LINE (a constant, folded by the compiler)
function _sides(M::BasedFreeModule, l::Int32)
    s = _label_value(M.ring.monoid, l)
    return M.ring.side === :left ? (s, nothing) : (nothing, s)
end
_sides(M::BasedFreeModule, l::NTuple{2, Int32}) = (_label_value(M.ring.monoid, l[1]), _label_value(M.ring.monoid, l[2]))

function Base.iterate(v::BasedFreeModuleElement, k::Int = 1)
    k > length(v.indices) && return nothing
    σ, τ = _sides(v.parent, v.labels[k])
    return (v.coefficients[k], σ, v.parent.basis[v.indices[k]], τ), k + 1
end

function Base.Vector(v::BasedFreeModuleElement{<:Any, Nothing})
    out = zeros(eltype(v.coefficients), rank(v.parent))
    for k ∈ eachindex(v.indices)
        out[v.indices[k]] = v.coefficients[k]
    end
    return out
end

SparseArrays.SparseVector(v::BasedFreeModuleElement{<:Any, Nothing}) =
    SparseArrays.sparsevec(Int.(v.indices), copy(v.coefficients), rank(v.parent))

# ----------------------- #
# Display of the elements #
# ----------------------- #

# Data for displaying the elements of a module, computed once for a given display
struct _ElementWriter{W, G}
    labels::W                # writer of the labels (nothing over a ring)
    generators::G            # writer of the generators
    marker::String           # marker written after a coefficient other than ±1 ("" for none)
    parentheses::Bool        # whether the monomial is written in parentheses after such a coefficient
end

# Returns the data for the writing of the elements of M with the settings N
function _ElementWriter(M::BasedFreeModule, N::Notation)
    labels = M.ring isa MonoidAlgebra ? _label_writer(M.ring.monoid, N) : nothing
    left = M.ring isa MonoidAlgebra && M.ring.side !== :right
    style = N.coefficient_style
    marker = style === :times ? "×" : style === :star ? "*" :
             style === :auto && left && _digit_labels(labels) ? "×" : ""
    return _ElementWriter(labels, _generator_writer(M.basis, N), marker, style === :parentheses)
end

# Writes the term of coefficient c and label l whose generator has the index i, without the sign of c
function _write_term(io::IO, w::_ElementWriter, M::BasedFreeModule, c::Integer, i::Integer, l)
    a = abs(c)
    if a != 1
        print(io, a)
        print(io, w.parentheses ? "(" : w.marker)
    end
    σ, τ = _label_parts(l, M)
    σ === nothing || iszero(σ) || _write_label(io, w.labels, σ)
    _write_generator(io, w.generators, M.basis, i)
    τ === nothing || iszero(τ) || _write_label(io, w.labels, τ)
    a != 1 && w.parentheses && print(io, ")")
    return nothing
end

# Returns the labels on the two sides of the label l (nothing for an absent side)
_label_parts(::Nothing, ::BasedFreeModule) = (nothing, nothing)  # COV_EXCL_LINE (a constant, folded by the compiler)
_label_parts(l::Int32, M::BasedFreeModule) = M.ring.side === :left ? (l, nothing) : (nothing, l)
_label_parts(l::NTuple{2, Int32}, ::BasedFreeModule) = l

# Writes the element v as a sum of terms
function _write_element(io::IO, v::BasedFreeModuleElement, w::_ElementWriter)
    iszero(v) && return print(io, "0")
    for k ∈ eachindex(v.indices)
        c = v.coefficients[k]
        print(io, k == 1 ? (c < 0 ? "-" : "") : (c < 0 ? " - " : " + "))
        _write_term(io, w, v.parent, c, v.indices[k], v.labels[k])
    end
    return nothing
end

# The methods of show are in display.jl, with the detailed displays

# ----------------------- #
# Reading of the elements #
# ----------------------- #

# A term as displayed: its coefficient, and the texts of σ, of the generator and of τ
struct _TermText
    coefficient::Int     # the coefficient, without its sign (1 if omitted)
    left::String         # the text of σ ("" if omitted)
    generator::String    # the text of the generator, without brackets
    right::String        # the text of τ ("" if omitted)
end

# Returns the terms of the text t with their signs, cut at the signs + and - (or −) outside brackets and parentheses, where context is the expression read, quoted in the messages
function _split_terms(t::AbstractString, context::AbstractString)
    terms = Tuple{Int, String}[]
    parentheses, brackets = 0, 0
    sign = 1
    buffer = IOBuffer()
    for c ∈ t
        if parentheses == 0 && brackets == 0 && c ∈ ('+', '-', '−')
            if position(buffer) > 0
                push!(terms, (sign, String(take!(buffer))))
                sign = 1
            end
            c == '+' || (sign = -sign)
            continue
        end
        parentheses += c == '(' ? 1 : c == ')' ? -1 : 0
        brackets += c == '[' ? 1 : c == ']' ? -1 : 0
        min(parentheses, brackets) < 0 &&
            throw(ArgumentError("cannot read \"$context\": a bracket or a parenthesis is not opened"))
        (isspace(c) && position(buffer) == 0) || print(buffer, c)
    end
    parentheses == 0 && brackets == 0 ||
        throw(ArgumentError("cannot read \"$context\": a bracket or a parenthesis is not closed"))
    position(buffer) > 0 || throw(ArgumentError("cannot read \"$context\": a term is missing"))
    push!(terms, (sign, String(take!(buffer))))
    return terms
end

# Returns the index of the parenthesis that closes the parenthesis at the start of s
function _closing_parenthesis(s::AbstractString)
    depth = 0
    for k ∈ eachindex(s)
        depth += s[k] == '(' ? 1 : s[k] == ')' ? -1 : 0
        depth == 0 && return k
    end
    return nothing    # COV_EXCL_LINE (the terms have balanced parentheses, checked by _split_terms)
end

# Returns the parts of the term written body
# Leading digits are a coefficient if a marker (×, *, ⋅) or a parenthesis follows them, or if the elements of the monoid on the left cannot begin with a digit (digits = false); otherwise, they are the beginning of σ, as in the writing
function _term_text(body::AbstractString, digits::Bool, context::AbstractString)
    fail(msg) = throw(ArgumentError("cannot read \"$context\": $msg"))
    s = strip(body)
    coefficient = 1
    m = match(r"^[0-9]+", s)
    if m !== nothing
        rest = lstrip(s[(ncodeunits(m.match) + 1):end])
        if !isempty(rest) && first(rest) ∈ ('×', '*', '⋅')
            coefficient = parse(Int, m.match)
            s = lstrip(rest[nextind(rest, firstindex(rest)):end])
        elseif startswith(rest, '(') || !digits
            coefficient = parse(Int, m.match)
            s = rest
        end
    end
    left = ""
    if startswith(s, '(')
        k = _closing_parenthesis(s)
        inner = strip(s[nextind(s, firstindex(s)):prevind(s, k)])
        after = strip(s[nextind(s, k):end])
        if occursin('[', inner)
            isempty(after) || fail("\"$after\" after a monomial in parentheses")
            s = inner
        else
            left = String(inner)
            startswith(after, '[') || fail("a generator in brackets must follow ($inner)")
            s = after
        end
    end
    k = findfirst('[', s)
    k === nothing && fail("\"$s\" has no generator in brackets")
    isempty(left) && (left = String(strip(s[firstindex(s):prevind(s, k)])))
    close = findnext(']', s, k)
    close === nothing && fail("a bracket is not closed")     # COV_EXCL_LINE (checked by _split_terms)
    generator = String(strip(s[nextind(s, k):prevind(s, close)]))
    right = String(strip(s[nextind(s, close):end]))
    return _TermText(coefficient, left, generator, right)
end

# Tests whether the leading digits of a term over the ring R may be the beginning of σ rather than a coefficient
_digits_begin_labels(::AbstractAlgebra.Ring, ::Notation) = false  # COV_EXCL_LINE (a constant, folded by the compiler)
_digits_begin_labels(A::MonoidAlgebra, N::Notation) = A.side !== :right && _digit_labels(_label_writer(A.monoid, N))

# Returns the label of the term t over the ring R (nothing over a ring of AbstractAlgebra)
function _term_label(::AbstractAlgebra.Ring, ::Notation, t::_TermText, context::AbstractString)
    isempty(t.left) && isempty(t.right) ||
        throw(ArgumentError("cannot read \"$context\": a module over a ring has no element of a monoid on its sides"))
    return nothing
end

function _term_label(A::MonoidAlgebra, N::Notation, t::_TermText, context::AbstractString)
    σ = isempty(t.left) ? Int32(0) : _read_label(A.monoid, N, t.left, context)
    τ = isempty(t.right) ? Int32(0) : _read_label(A.monoid, N, t.right, context)
    A.side === :both && return (σ, τ)
    absent = A.side === :left ? t.right : t.left
    isempty(absent) ||
        throw(ArgumentError("cannot read \"$context\": a module of $(A.side) modules has no element of the monoid on the other side"))
    return A.side === :left ? σ : τ
end

# Returns the terms of the expression text with brackets, read with the settings N for the ring R
function _read_terms(R, N::Notation, text::AbstractString)
    digits = _digits_begin_labels(R, N)
    return [(sign, _term_text(body, digits, text)) for (sign, body) ∈ _split_terms(strip(text), text)]
end

# Returns the element of M written text
function _read_element(M::BasedFreeModule, text::AbstractString)
    N = notation()
    t = strip(text)
    isempty(t) && throw(ArgumentError("cannot read an empty text"))
    occursin('[', t) || return t == "0" ? zero(M) : _element_of_generator(M, _find_in_basis(M.basis, N, t, text))
    L = _element_label_type(M)
    I, labels, V = Int32[], L[], Int[]
    for (sign, term) ∈ _read_terms(M.ring, N, text)
        push!(I, _find_in_basis(M.basis, N, term.generator, text))
        push!(labels, _term_label(M.ring, N, term, text))
        push!(V, sign * term.coefficient)
    end
    return _element(M, I, labels, V)
end

"""
    (C::AbstractChainComplex)(text::AbstractString)

Returns the element written `text` of some module of the complex `C`. The module is determined by the generators that the text names, as follows:
- if `text` contains brackets, it is a sum of terms, such as `P("2×12[1|21]3 - [2|12]")` for a resolution `P`, whose generators must all have the same degree;
- if `text` contains no brackets, it names a single generator, in any degree, and the result is this generator. For an lcm resolution `P`, `P("2|12")` is the generator ``[2|12]`` given by the generating cell of bar form `2|12`. For other bases, `text` is the printed form of an element of a basis.

An `ArgumentError` is thrown if `text` cannot be read, if its generators have several degrees, or if no element of the bases, or elements of several degrees, have the printed form `text`.
"""
function (C::AbstractChainComplex)(text::AbstractString)
    N = notation()
    b0 = basis(C[first(range(C))])
    isempty(strip(text)) && throw(ArgumentError("cannot read an empty text"))
    if !occursin('[', text)
        n, i = _find_generator(b0, C, N, text)
        return _element_of_generator(C[n], i)
    end
    R = base_ring(C)
    terms = _read_terms(R, N, text)
    found = [_find_generator(b0, C, N, term.generator) for (_, term) ∈ terms]
    degrees = unique(first.(found))
    length(degrees) == 1 ||
        throw(ArgumentError("cannot read \"$text\": its generators have the degrees $degrees"))
    M = C[only(degrees)]
    labels = [_term_label(R, N, term, text) for (_, term) ∈ terms]
    return _element(M, Int32[i for (_, i) ∈ found], labels, Int[sign * term.coefficient for (sign, term) ∈ terms])
end

# Throws an ArgumentError for an integer, which does not name a generator: for Julia, C(2|12) is C(14), since 2|12 is a bitwise or
function (C::AbstractChainComplex)(n::Integer)
    throw(ArgumentError("C($n): an integer does not name a generator (if you wrote C(x|y), Julia computed the bitwise or x|y = $n before the call: write the bar form between quotes, as in C(\"x|y\"))"))
end

# -------------------------------------- #
# Differential of a complex as an object #
# -------------------------------------- #

"""
    Differential{C <: AbstractChainComplex}

The concrete type of the differentials of chain complexes as a whole, as returned by [`differential`](@ref)`(C)` for a chain complex `C`. The differential `d` of `C` applies as follows:
- `d(x)`, or `d[x]`, for an element `x` of the basis of ``C_{n+1}`` that knows its degree, such as a [`Cell`](@ref GarsideHomology.Cell) of a resolution: the boundary of the generator ``[x]``, an element of ``C_n``;
- `d(v)`, for an element `v` of a module of `C`: the boundary of `v`. For the terms ``c·σ[x]τ`` of an element of a module over a monoid algebra, `d(v)` is the sum of the elements ``c·σ·d(x)·τ``, and an `ArgumentError` is thrown if a product of elements of the monoid is not a simple.

The boundary of an element of the lowest degree is ``0``, in a module of rank ``0`` below it, whose elements have the boundary ``0`` too, so that `d(d(x))` checks that ``d^2 = 0`` holds on `x`, for every generator `x`.

At the REPL, `d` is displayed by giving the boundaries of the generators, cut to fit the screen; `d.(basis(C[n]))` gives the boundaries of the generators of degree `n`.
"""
struct Differential{C <: AbstractChainComplex}
    complex::C    # the complex
end

"""
    differential(C::AbstractChainComplex) -> Differential

Returns the differential of the complex `C` as a whole, of type [`Differential`](@ref). The result can be applied to the elements of the bases and of the modules of `C`, as in `d = differential(P); d(P("2|12"))`.
"""
differential(C::AbstractChainComplex) = Differential(C)

Base.show(io::IO, D::Differential) = (print(io, "Differential of "); show(io, D.complex))

# Applies the differential to an element of a module of C, or to an element of a basis of C that knows its degree
(D::Differential)(v::BasedFreeModuleElement) = _apply(D.complex, _degree_in(D.complex, v.parent), v)

function (D::Differential)(x)
    C = D.complex
    n = _generator_degree(basis(C[first(range(C))]), x)
    return D(C[n](x))
end

Base.getindex(D::Differential, x) = D(x)

# Returns the degree of the module M in C, found by identity first, then by equality (throws an ArgumentError if M is not a module of C, or is the module of several degrees)
function _degree_in(C::AbstractChainComplex, M::BasedFreeModule)
    d = _basis_degree(M.basis)
    candidates = d === nothing ? range(C) : (d ∈ range(C) ? (d:d) : (1:0))
    found = [n for n ∈ candidates if C[n] === M]
    isempty(found) && (found = [n for n ∈ candidates if C[n] == M])
    # A module of rank 0 over the ring of C that is not in C is the module of the boundaries of the lowest degree, below it, so that d(d(x)) is defined for every generator x
    isempty(found) && rank(M) == 0 && M.ring == base_ring(C) && return first(range(C)) - 1
    isempty(found) && throw(ArgumentError("the element does not belong to a module of the complex"))
    length(found) == 1 || throw(ArgumentError("the module of the element is that of several degrees $found of the complex"))
    return only(found)
end

# Returns the boundary of the element v of C_n, an element of C_{n-1} (of a module of rank 0 if n is the lowest degree)
function _apply(C::AbstractChainComplex, n::Integer, v::BasedFreeModuleElement)
    target = (n - 1) ∈ range(C) ? C[n - 1] : BasedFreeModule(base_ring(C), 0)
    I, L, V = Int32[], similar(v.labels, 0), Int[]
    _apply_terms!(I, L, V, differential(C, n - 1), v, base_ring(C))
    return _element(target, I, L, V)
end

# Appends to I, L and V the terms of the image of v by the map d, over a ring of AbstractAlgebra or over a monoid algebra
function _apply_terms!(I, L, V, d::SparseMatrixCSC, v::BasedFreeModuleElement, ::AbstractAlgebra.Ring)
    rows, values = rowvals(d), nonzeros(d)
    for k ∈ eachindex(v.indices)
        for p ∈ nzrange(d, v.indices[k])
            push!(I, Int32(rows[p]))
            push!(L, nothing)
            push!(V, Base.checked_mul(v.coefficients[k], Int(values[p])))
        end
    end
    return nothing
end

function _apply_terms!(I, L, V, d::LabelledSparseMatrix, v::BasedFreeModuleElement, A::MonoidAlgebra)
    rows, labs, values = rowvals(d), labels(d), nonzeros(d)
    for k ∈ eachindex(v.indices)
        l = v.labels[k]
        for p ∈ nzrange(d, v.indices[k])
            push!(I, Int32(rows[p]))
            push!(L, _boundary_label(A, l, labs[p]))
            push!(V, Base.checked_mul(v.coefficients[k], Int(values[p])))
        end
    end
    return nothing
end

# Returns the label of the term σ·(σ′[y]τ′)·τ, which is (σσ′, τ′τ) for bimodules, σσ′ for left modules and τ′τ for right modules
_boundary_label(A::MonoidAlgebra, l::NTuple{2, Int32}, m::NTuple{2, Int32}) =
    (_product_label(A, l[1], m[1]), _product_label(A, m[2], l[2]))
_boundary_label(A::MonoidAlgebra, l::Int32, m::Int32) =
    A.side === :left ? _product_label(A, l, m) : _product_label(A, m, l)
