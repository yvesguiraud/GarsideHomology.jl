#####################
# Elements of germs #
#####################

"""
    GermElement{G <: AbstractGerm}

The concrete type of elements of a germ `G`, that is, of the simples of the monoid described by `G`. A `GermElement` contains the germ and the index of the corresponding simple in the germ.

The operations on an `s::GermElement{G}` are:
- [`word`](@ref)`(s)`: the smallest word representing `s`;
- `length(s)`: the length of `word(s)`;
- [`one`](@ref)`(s)`: the identity of `G`;
- [`isone`](@ref)`(s)`: whether `s` is the identity of `G`;
- `s * t`: the product if it is a simple, throwing an `ArgumentError` otherwise;
- `s \\ t`: the right complement of `s` in `t` if `s ≼ t`, throwing an `ArgumentError` otherwise;
- equality, hashing, and the degree-lexicographic order (`isless`).

An `s::GermElement{G}` is displayed as a word in the atoms, following the settings of the display (see [`Notation`](@ref)); for instance: `121` in ``B⁺(A₂)``, `e` for the identity, and `1·12·3` in a germ with at least 10 atoms.

The usual way to build an `s::GermElement{G}` is to call the germ itself:
- `G()` is the identity;
- `G(a)` is the atom `a`;
- `G(i₁, …, iₚ)` is the product `i₁…iₚ` of the corresponding atoms (an `ArgumentError` is thrown if this product is not a simple);
- `G("x")` is the element whose display is `x` in the current setting; spaces, tabs, `·`, `⋅`, `•` and `.` are accepted between the atoms, and parentheses around the word.

The constructor `GermElement(G, i)` returns the element of index `i` in the germ `G`, after checking that `i` is the index of a simple of `G` (for a lazy germ, of a simple indexed so far); the check can be skipped by setting the keyword argument `check = false`. This way of constructing germ elements is meant for developers only.

If `G` is a germ whose simples are all indexed, its elements can be accessed by [`simples`](@ref)`(G)`; also available as [`elements`](@ref)`(G)` using the Chevie terminology.

A `GermElement` behaves as a scalar in broadcasting: for instance, `s .* [t, u]` is `[s * t, s * u]`.
"""
struct GermElement{G <: AbstractGerm}
    germ::G
    index::Int32
    function GermElement(G::AbstractGerm, s::Integer; check::Bool = true)
        check && _check_simple(G, s)
        return new{typeof(G)}(G, Int32(s))
    end
end

# Returns the number of simples indexed by G: all of them for a tabulated germ, those met so far for a lazy germ with a defined `nindexed` function, nothing if the function is not defined
_indexed_count(G::AbstractGerm) =
    applicable(_simple_indices, G) ? length(_simple_indices(G)) :
    applicable(nindexed, G) ? Int(nindexed(G)) : nothing

function _check_simple(G::AbstractGerm, s::Integer)
    n = _indexed_count(G)
    0 <= s && (n === nothing || s < n) ||
        throw(ArgumentError("GermElement: $s is not the index of a simple of the germ" *
                            (n === nothing ? "" : " (0:$(n - 1))")))
    return nothing
end

# -------------------------------- #
# Construction by calling the germ #
# -------------------------------- #

(G::AbstractGerm)() = GermElement(G, 0; check = false)

function (G::AbstractGerm)(a::Integer)
    N = natoms(G)
    1 <= a <= N && return GermElement(G, a; check = false)
    throw(ArgumentError(_atom_message(N, a)))
end

function (G::AbstractGerm)(a::Integer, b::Integer, rest::Integer...)
    w = (a, b, rest...)
    return GermElement(G, _word_product(G, w, "G(" * join(w, ", ") * ")"); check = false)
end

(G::AbstractGerm)(text::AbstractString) = GermElement(G, _parse_simple(G, notation(), text); check = false)

# Error message for G(a) when a is not an atom: G(121) is the atom 121, not the word 1·2·1
function _atom_message(N::Int, a::Integer)
    d = a > 0 ? reverse(digits(a)) : Int[]
    msg = "G($a): no atom $a, the atoms of the germ are 1:$N"
    if length(d) >= 2 && all(x -> 1 <= x <= N, d)
        written = N <= 9 ? join(d) : join(d, "·")
        msg *= "; for the word $(join(d, '·')), write G($(join(d, ", "))) or G(\"$written\")"
    end
    return msg
end

# Returns the product of the atoms of the word w, if it is a simple
# The argument `context` is used in error messages
function _word_product(G::AbstractGerm, w, context::AbstractString)
    N = natoms(G)
    s = Int32(0)
    for a ∈ w
        1 <= a <= N || throw(ArgumentError("$context: no atom $a, the atoms of the germ are 1:$N"))
        p = iszero(s) ? Int32(a) : product(G, s, a)
        p === nothing && throw(ArgumentError("$context: the word $(join(w, '·')) is not a simple of the germ"))
        s = Int32(p)
    end
    return s
end

# ---------- #
# Operations #
# ---------- #

function _same_germ(s::GermElement, t::GermElement, op::AbstractString)
    s.germ === t.germ || throw(ArgumentError("$op: the two elements belong to different germs"))
    return nothing
end

"""
    word(s::GermElement) -> Vector{Int32}

Returns the smallest reduced word representing `s` for the lexicographic order, as a word in the atoms of the germ of `s`, that is, `word(s.germ, s.index)`; the word of the identity is empty.
"""
word(s::GermElement) = word(s.germ, s.index)

Base.length(s::GermElement) = length(s.germ, s.index)
Base.isone(s::GermElement) = iszero(s.index)
Base.one(s::GermElement) = GermElement(s.germ, 0; check = false)
Base.broadcastable(s::GermElement) = Ref(s)

function Base.:*(s::GermElement, t::GermElement)
    _same_germ(s, t, "*")
    G = s.germ
    p = iszero(s.index) ? t.index : iszero(t.index) ? s.index : product(G, s.index, t.index)
    p === nothing && throw(ArgumentError("$s * $t is not a simple of the germ"))
    return GermElement(G, p; check = false)
end

function Base.:\(s::GermElement, t::GermElement)
    _same_germ(s, t, "\\")
    q = ldiv(s.germ, s.index, t.index)
    q === nothing && throw(ArgumentError("$s \\ $t: $s is not a left divisor of $t"))
    return GermElement(s.germ, q; check = false)
end

Base.:(==)(s::GermElement, t::GermElement) = s.germ === t.germ && s.index == t.index
Base.hash(s::GermElement, h::UInt) = hash(s.index, hash(objectid(s.germ), hash(:GermElement, h)))

function Base.isless(s::GermElement, t::GermElement)
    _same_germ(s, t, "isless")
    return isless_deglex(s.germ, s.index, t.index)
end

# ------------------------------------------------------- #
# The simples and the elements of a germ, as GermElements #
# ------------------------------------------------------- #

# Returns the simples of a germ whose simples are all indexed
struct _GermElements{G <: AbstractGerm} <: AbstractVector{GermElement{G}}
    germ::G
    n::Int
end

Base.size(v::_GermElements) = (v.n,)
Base.IndexStyle(::Type{<:_GermElements}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(v::_GermElements, i::Int)
    @boundscheck checkbounds(v, i)
    return GermElement(v.germ, i - 1; check = false)
end
Base.showarg(io::IO, v::_GermElements, toplevel::Bool) = print(io, "simples of ", v.germ)

"""
    simples(G::AbstractGerm)

Returns the simples of the germ `G`, as a vector of [`GermElement`](@ref)s, in the order of their indices in `G`. For a tabulated germ, this is the deglex order on the smallest words representing simples, so that the last simple is Δ. The function is defined for a germ whose simples are all indexed, such as a tabulated germ; for a lazy germ, it throws an `ArgumentError`.

The function [`elements`](@ref)`(G)` is an alias.
"""
function simples(G::AbstractGerm)
    applicable(_simple_indices, G) ||
        throw(ArgumentError("simples: a $(nameof(typeof(G))) does not list its simples (lazy germ)"))
    return _GermElements(G, length(_simple_indices(G)))
end

"""
    elements(G::AbstractGerm)

An alias for [`simples`](@ref)`(G)`.

The name is public but not exported, since PermGroups (hence Chevie), FiniteFields, Hecke and Oscar export an `elements` of their own. With Chevie loaded, the function `elements` of Chevie has a method for germs (defined in the package extension), so that `elements(G)` works without qualification.
"""
elements(G::AbstractGerm) = simples(G)

# ------------------- #
# The Garside element #
# ------------------- #

# Returns the Garside element Δ of G (the maximal simple): if `G` is a tabulated germ, it is the last simple indexed; otherwise, Δ is reached from the identity by successive right multiplications by atoms (each simple σ other than Δ admits an atom a such that σa is simple, since σ \ Δ has a left descent).
function _garside_element(G::AbstractGerm)
    N = natoms(G)
    s = Int32(0)
    while true
        a = 1
        while a <= N
            p = iszero(s) ? Int32(a) : product(G, s, a)
            if p !== nothing
                s = Int32(p)
                break
            end
            a += 1
        end
        a > N && return s
    end
end

_garside_element(G::TableGerm) = Int32(nsimples(G) - 1)

# ------- #
# Display #
# ------- #

# The type containing the information needed to display germ elements: the names of the atoms, their separator, the identity, and the Garside element with its symbol (-1 when it is written as a word)
struct _SimpleWriter{G <: AbstractGerm}
    germ::G
    names::Vector{String}
    separator::String
    identity::String
    garside::Int32
    garside_symbol::String
end

function _SimpleWriter(G::AbstractGerm, N::Notation)
    names = Complexes._atom_names(N, natoms(G))
    Δ = N.garside_symbol === nothing ? Int32(-1) : _garside_element(G)
    return _SimpleWriter(G, names, Complexes._atom_separator(N, names), N.identity, Δ,
                         something(N.garside_symbol, ""))
end

function _write_simple(io::IO, w::_SimpleWriter, s::Integer)
    iszero(s) && return print(io, w.identity)
    s == w.garside && return print(io, w.garside_symbol)
    for (i, a) ∈ enumerate(word(w.germ, s))
        i > 1 && print(io, w.separator)
        print(io, w.names[a])
    end
    return nothing
end

Base.show(io::IO, s::GermElement) = _write_simple(io, _SimpleWriter(s.germ, notation(io)), s.index)

# ------- #
# Reading #
# ------- #

# Separators accepted between the atoms of a word
const _ATOM_SEPARATORS = ('·', '⋅', '.', '•', ' ', '\t')

# Returns the text without the parentheses that enclose all of it
function _strip_parentheses(text::AbstractString)
    t = strip(text)
    while startswith(t, '(') && endswith(t, ')') && _closes_at_end(t)
        t = strip(t[nextind(t, firstindex(t)):prevind(t, lastindex(t))])
    end
    return t
end

# Tests whether the parenthesis that opens t closes at its end, as in (12) and not in (1)(2)
function _closes_at_end(t::AbstractString)
    depth = 0
    for k ∈ eachindex(t)
        c = t[k]
        depth += c == '(' ? 1 : c == ')' ? -1 : 0
        depth == 0 && return k == lastindex(t)
    end
    return false
end

# Splits the text before each character that is not a subscript digit or a prime
function _split_names(t::AbstractString)
    tokens = String[]
    buffer = IOBuffer()
    for c ∈ t
        if !Complexes._is_modifier(c) && position(buffer) > 0
            push!(tokens, String(take!(buffer)))
        end
        print(buffer, c)
    end
    position(buffer) > 0 && push!(tokens, String(take!(buffer)))
    return tokens
end

# Returns the index of the simple written `text` in the germ `G` with the settings `N`
# The keyword argument `context` is the expression read, used for the messages
function _parse_simple(G::AbstractGerm, N::Notation, text::AbstractString; context::AbstractString = text)
    t = _strip_parentheses(text)
    isempty(t) && throw(ArgumentError("cannot read \"$context\" (empty simple)"))
    t == N.identity && return Int32(0)
    N.garside_symbol !== nothing && t == N.garside_symbol && return _garside_element(G)
    names = Complexes._atom_names(N, natoms(G))
    if N.atom_separator isa String && !isempty(N.atom_separator)
        t = replace(t, N.atom_separator => " ")
    end
    tokens = any(in(_ATOM_SEPARATORS), t) ? split(t, collect(_ATOM_SEPARATORS); keepempty = false) :
             all(Complexes._is_self_delimiting, names) ? _split_names(t) : [t]
    index = Dict{String, Int}(names[a] => a for a ∈ eachindex(names))
    w = Int[_atom_of(index, names, tok, context) for tok ∈ tokens]
    return _word_product(G, w, "cannot read \"$context\"")
end

# Returns the atom named `tok`, or of index `tok`
function _atom_of(index::Dict{String, Int}, names::Vector{String}, tok::AbstractString, context::AbstractString)
    a = get(index, tok, 0)
    a > 0 && return a
    n = tryparse(Int, tok)
    n !== nothing && 1 <= n <= length(names) && return n
    throw(ArgumentError("cannot read \"$context\": no atom named \"$tok\" (the germ has $(length(names)) atoms)"))
end

# -------------------------------------------------------------------------------- #
# Monoids induced by germs, for use in the free modules of the Complexes submodule #
# -------------------------------------------------------------------------------- #

# In the Complexes submodule, the elements of a monoid M, appearing as σ and τ in the terms c·σ[x]τ of the free module ℤM[X] on some basis X, are encoded by integers; in the case of a germ, this integer is the index of a simple.
# The Complexes submodule handles these integers through the following functions, with specific method defined for germs:
# - _label_writer, _write_label and _digit_labels write a label as a word in the atoms, following the fixed notation;
# - _read_label reads a label from its displayed form;
# - _label_product multiplies two labels in the germ (nothing if the product is not a simple);
# - _label_value and _label_code convert a label into a GermElement, and back;
# - left and right actions of a GermElement on the elements of the modules.

Complexes._label_writer(G::AbstractGerm, N::Notation) = _SimpleWriter(G, N)
Complexes._write_label(io::IO, w::_SimpleWriter, l::Integer) = _write_simple(io, w, l)
Complexes._digit_labels(w::_SimpleWriter) = any(name -> isdigit(first(name)), w.names)
Complexes._read_label(G::AbstractGerm, N::Notation, text::AbstractString, context::AbstractString) =
    _parse_simple(G, N, text; context = context)
Complexes._label_product(G::AbstractGerm, a::Integer, b::Integer) =
    iszero(a) ? Int32(b) : iszero(b) ? Int32(a) : product(G, a, b)
Complexes._label_value(G::AbstractGerm, l::Int32) = GermElement(G, l; check = false)

# The first line is counted only by some compiled instances in the coverage of Julia
function Complexes._label_code(G::AbstractGerm, s::GermElement)  # COV_EXCL_LINE
    s.germ === G || throw(ArgumentError("$s is not an element of the germ of the module"))
    return s.index
end

Base.:*(s::GermElement, v::Complexes.BasedFreeModuleElement) = Complexes._act(v, :left, s.germ, s.index)
Base.:*(v::Complexes.BasedFreeModuleElement, s::GermElement) = Complexes._act(v, :right, s.germ, s.index)
