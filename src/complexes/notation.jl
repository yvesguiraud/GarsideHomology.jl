###########################
# Settings of the display #
###########################

# Types and functions to set how the elements of the monoids, the generating cells and the elements of the free modules are displayed
# The settings can be changed for the whole session, or just for an individual display

"""
    Notation(; atom_names = nothing, atom_separator = :auto, identity = "e",
             garside_symbol = nothing, bar_separator = "|", empty_cell = "e",
             empty_cell_in_module = "[]", coefficient_style = :auto,
             differential_symbol = "d")
    Notation(N::Notation; settings...)

The concrete type of the settings of the display of the elements of a monoid (a simple is written as a word in the atoms), of the generating cells (in bar form `x₁|⋯|xₙ`) and of the elements of the free modules (as sums of terms `c×σ[x]τ`). The same settings are used to read these elements from their displayed forms.

The first constructor of `Notation` returns the settings given to the function as keywords, the other settings taking their default values. The second constructor of `Notation` returns a copy of `N` in which the settings given as keywords are changed. An `ArgumentError` is thrown if a setting is unknown or has an invalid value.

The settings of the session are changed by [`set_notation!`](@ref) and returned by [`notation`](@ref)`()`. For a specific display, a `Notation` given with the key `:notation` of an `IOContext` takes precedence over the settings of the session, as in `show(IOContext(stdout, :notation => Notation(atom_separator = ".")), x)`.

The adjustable settings are the following:
- `atom_names`: `nothing` for the indices, `:subscripts` for `a₁, a₂, …`, a specified vector of strings (if shorter than the number of atoms, the remaining atoms are displayed as their indices), or a function of the index of an atom;
- `atom_separator` (in a word): a string or `:auto`; with `:auto`, the separator is empty if the name of every atom of the germ is a single character, possibly followed by subscript digits or primes (such as `1` to `9`, `a`, `s₁₂`, `b′`), and it is `·` otherwise;
- `identity`: the string used to display the identity;
- `garside_symbol`: `nothing` to write the Garside element as a word, or a string (such as `"Δ"` or `"δ"`);
- `bar_separator`, `empty_cell` and `empty_cell_in_module`: the separator of the letters in the bar form of a generating cell, the bar form of the generating cell of degree ``0``, and the generator of a free module corresponding to the generating cell of degree ``0`` (the default is `[]`, standing for `[e]`);
- `coefficient_style`: fixes the separator between an integer coefficient other than ``±1`` and the monomial that follows it; the possible values are: `:times` (`×`), `:star` (`*`), `:parentheses` (puts the monomial in parentheses (e.g. `2(12[1|21]3)`)), `:auto` (writes `×` in left modules or bimodules, if the names of the atoms can begin with a digit, and nothing otherwise (e.g. `2×12[1|21]3` vs `2ab[x]c`));
- `differential_symbol`: the string used to display the differential.
"""
struct Notation
    atom_names::Union{Nothing, Symbol, Vector{String}, Function}
    atom_separator::Union{Symbol, String}
    identity::String
    garside_symbol::Union{Nothing, String}
    bar_separator::String
    empty_cell::String
    empty_cell_in_module::String
    coefficient_style::Symbol
    differential_symbol::String
    function Notation(atom_names, atom_separator, identity, garside_symbol, bar_separator,
                      empty_cell, empty_cell_in_module, coefficient_style, differential_symbol)
        return new(_check_atom_names(atom_names), _check_atom_separator(atom_separator),
                   _check_symbol(:identity, identity), _check_garside_symbol(garside_symbol),
                   _check_symbol(:bar_separator, bar_separator), _check_symbol(:empty_cell, empty_cell),
                   _check_symbol(:empty_cell_in_module, empty_cell_in_module),
                   _check_coefficient_style(coefficient_style),
                   _check_symbol(:differential_symbol, differential_symbol))
    end
end

# Throws an ArgumentError whose message begins with "Notation: "
_notation_error(msg) = throw(ArgumentError("Notation: " * msg))

# Each setting is checked by one method with branches rather than by one method per type, because a method of one line that returns a constant is folded by the compiler, and never counted in the coverage
function _check_atom_names(x)
    x === nothing && return nothing
    x isa Function && return x
    x === :subscripts && return x
    x isa AbstractVector ||
        _notation_error("atom_names = $(repr(x)), expected nothing, :subscripts, a vector of strings or a function")
    names = String[string(y) for y ∈ x]
    for (a, name) ∈ enumerate(names)
        isempty(name) && _notation_error("atom_names: the name of the atom $a is empty")
    end
    allunique(names) || _notation_error("atom_names: two atoms have the same name")
    return names
end

function _check_atom_separator(x)
    x === :auto && return x
    x isa AbstractString || _notation_error("atom_separator = $(repr(x)), expected :auto or a string")
    return String(x)
end

function _check_symbol(key::Symbol, x)
    x isa AbstractString || _notation_error("$key = $(repr(x)), expected a string")
    isempty(x) && _notation_error("$key is empty")
    return String(x)
end

_check_garside_symbol(x) = x === nothing ? nothing : _check_symbol(:garside_symbol, x)

const _COEFFICIENT_STYLES = (:auto, :times, :star, :parentheses)

function _check_coefficient_style(x)
    x isa Symbol && x ∈ _COEFFICIENT_STYLES && return x
    _notation_error("coefficient_style = $(repr(x)), expected one of " * join((":$t" for t ∈ _COEFFICIENT_STYLES), ", "))
end

# The default settings
const _DEFAULT_NOTATION = Notation(nothing, :auto, "e", nothing, "|", "e", "[]", :auto, "d")

function Notation(N::Notation; settings...)
    for k ∈ keys(settings)
        k ∈ fieldnames(Notation) ||
            _notation_error("unknown setting $k; the settings are " * join(fieldnames(Notation), ", "))
    end
    return Notation((haskey(settings, k) ? settings[k] : getfield(N, k) for k ∈ fieldnames(Notation))...)
end

Notation(; settings...) = Notation(_DEFAULT_NOTATION; settings...)

Base.:(==)(M::Notation, N::Notation) = all(isequal(getfield(M, k), getfield(N, k)) for k ∈ fieldnames(Notation))
Base.hash(N::Notation, h::UInt) = foldr((k, a) -> hash(getfield(N, k), a), fieldnames(Notation); init = hash(:Notation, h))

# Writes only the settings that differ from the default ones
function Base.show(io::IO, N::Notation)
    parts = String[]
    for k ∈ fieldnames(Notation)
        v = getfield(N, k)
        isequal(v, getfield(_DEFAULT_NOTATION, k)) || push!(parts, "$k = $(repr(v))")
    end
    print(io, "Notation(", join(parts, ", "), ")")
end

# The settings of the session, changed by set_notation!
const _SESSION_NOTATION = Ref(_DEFAULT_NOTATION)

"""
    notation() -> Notation

Returns the display settings of the session (see [`Notation`](@ref)).

    notation(io::IO) -> Notation

Returns the display settings on `io`: the local settings if a key `:notation` is present in `io` (with a value of type `Notation`), and the global settings otherwise. An `ArgumentError` is thrown if the key `:notation` is present but its associated value is not of type `Notation`.
"""
notation() = _SESSION_NOTATION[]

function notation(io::IO)
    N = get(io, :notation, _SESSION_NOTATION[])
    N isa Notation || throw(ArgumentError("notation: the key :notation of the IOContext holds a $(typeof(N)), not a Notation"))
    return N
end

"""
    set_notation!(; settings...) -> Notation

Changes the display settings of the session that are given as keywords (see [`Notation`](@ref)), keeping the others unchanged, and returns the new settings. With no argument, restores the default settings. For instance, after `set_notation!(atom_names = ["a", "b"])`, the atoms of a germ with two atoms are written as letters, and after `set_notation!()`, they are written by their indices again.
"""
function set_notation!(; settings...)
    _SESSION_NOTATION[] = isempty(settings) ? _DEFAULT_NOTATION : Notation(_SESSION_NOTATION[]; settings...)
    return _SESSION_NOTATION[]
end

# --------------------------------- #
# Names of the atoms and separators #
# --------------------------------- #

# Used to display and read the elements of the monoids

const _SUBSCRIPT_DIGITS = ('₀', '₁', '₂', '₃', '₄', '₅', '₆', '₇', '₈', '₉')

# Returns the integer n written with subscript digits
_subscript_string(n::Integer) = join(_SUBSCRIPT_DIGITS[d + 1] for d ∈ reverse(digits(n)))

# Returns the name of the atom a for the setting atom_names
_atom_name(::Nothing, a::Int) = string(a)
_atom_name(::Symbol, a::Int) = "a" * _subscript_string(a)
_atom_name(names::Vector{String}, a::Int) = a <= length(names) ? names[a] : string(a)
function _atom_name(f::Function, a::Int)
    name = string(f(a))
    isempty(name) && _notation_error("atom_names: the function gives an empty name to the atom $a")
    return name
end

# Returns the names of the atoms 1:n, which must be distinct (throws an ArgumentError otherwise)
function _atom_names(N::Notation, n::Integer)
    names = String[_atom_name(N.atom_names, a) for a ∈ 1:Int(n)]
    allunique(names) || _notation_error("atom_names: two atoms have the same name")
    return names
end

# Tests whether the character c may follow the first character of a name of an atom written without separator (subscript digit or prime)
_is_modifier(c::Char) = c ∈ _SUBSCRIPT_DIGITS || c ∈ ('′', '″', '‴', '\'')

# Tests whether the name is one character, possibly followed by subscript digits or primes
# Names of this kind can be written with no separator
function _is_self_delimiting(name::AbstractString)
    isempty(name) && return false
    _is_modifier(first(name)) && return false
    return all(_is_modifier, Iterators.drop(name, 1))
end

# Returns the separator of the atoms in a word, for a germ whose atoms have the given names
_atom_separator(N::Notation, names::Vector{String}) =
    N.atom_separator isa String ? N.atom_separator : (all(_is_self_delimiting, names) ? "" : "·")
