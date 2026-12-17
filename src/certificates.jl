#######################################
# Certificates of the lcm resolutions #
#######################################

# Correctness: homogeneity of the terms, d² = 0, and Euler characteristic by weight
# Properties: no term 1[y]1, generating cells of each weight in a single degree, and lengths of the labels

"""
    ResolutionCertificate

The concrete type of the reports returned by [`certify`](@ref) for an lcm resolution. Each check returns a number of failures (`0` if the check passes), or `nothing` if the check was not done.

The following checks must pass for every resolution:
- `homogeneity`: the number of terms ``σ[y]τ`` of the boundaries ``dx`` such that ``σπ(y)τ ≠ π(x)``, where ``π(x)`` denotes the weight of a generating cell ``x``;
- `square_zero`: the number of nonzero columns of the matrices of ``d_n ∘ d_{n+1}`` (`nothing` if `square_zero = false`);
- `euler`: the number of simples ``ω`` such that the Euler characteristic ``\\sum_n (-1)^n c_n(ω)`` of the generating cells of weight ``ω`` differs from ``μ(1, ω)``, where ``c_n(ω)`` is the number of generating cells of degree ``n`` and weight ``ω``, and ``μ`` is the Möbius function of the lattice of simples (`nothing` if ``μ`` is not computed).

The following checks give information on the properties of a resolution:
- `identity_terms[n + 1]`: the number of terms ``1[y]1`` of ``d_n`` (a minimal resolution has none);
- `split_weights`: the number of weights whose generating cells have several degrees (`nothing` if ``μ`` is not computed); if there is no such weight and the Euler characteristic is correct, then, for every simple ``ω``, the generating cells of weight ``ω`` all have the same degree ``n``, and ``c_n(ω) = |μ(1, ω)|`` holds;
- `mobius_sum`: the sum ``\\sum_ω |μ(1, ω)|``, which is the number of generating cells of such a resolution;
- `max_label_length[n + 1]`: the largest value of ``ℓ(σ) + ℓ(τ)`` over the terms ``σ[y]τ`` of ``d_n`` (`0` if ``d_n`` has no term).

The other fields are:
- `cells[n + 1]` and `terms[n + 1]`: the number of generating cells of degree `n` and the number of terms of ``d_n``;
- `mobius_method`: the method used to compute ``μ`` (`:crosscut`, `:layers` or `:none`, see [`certify`](@ref));
- `failures`: a description of the first failure of each failed check, giving the degree, the generating cell (named by its atom sequence, as in the snapshots), and the term or the weight;
- `times`: the time taken by each step, in seconds.

The functions [`is_correct`](@ref), [`is_minimal`](@ref) and [`is_linear`](@ref) summarise the report.
"""
struct ResolutionCertificate
    cells::Vector{Int}
    terms::Vector{Int}
    homogeneity::Int
    square_zero::Union{Int, Nothing}
    mobius_method::Symbol
    euler::Union{Int, Nothing}
    mobius_sum::Union{Int, Nothing}
    split_weights::Union{Int, Nothing}
    identity_terms::Vector{Int}
    max_label_length::Vector{Int}
    failures::Vector{Pair{Symbol, String}}
    times::Vector{Pair{Symbol, Float64}}
end

"""
    is_correct(c::ResolutionCertificate) -> Bool

Tests whether the three checks of correctness of the report `c` were done and passed: homogeneity, ``d² = 0``, and the Euler characteristic by weight (see [`ResolutionCertificate`](@ref)). If one of these checks was not done, the result is `false`: the resolution is then not certified.
"""
is_correct(c::ResolutionCertificate) = c.homogeneity == 0 && c.square_zero === 0 && c.euler === 0

"""
    is_minimal(c::ResolutionCertificate) -> Bool

Tests, from the report `c`, whether the differential has no term ``1[y]1``: this is a criterion of minimality of a resolution graded by the weight.
"""
is_minimal(c::ResolutionCertificate) = all(iszero, c.identity_terms)

"""
    is_linear(c::ResolutionCertificate) -> Bool

Tests, from the report `c`, whether every term ``σ[y]τ`` of the differential satisfies ``ℓ(σ) + ℓ(τ) = 1``, that is, whether the differential has no term ``1[y]1`` and the largest value of ``ℓ(σ) + ℓ(τ)`` is at most ``1`` in each degree.
"""
is_linear(c::ResolutionCertificate) = is_minimal(c) && all(<=(1), c.max_label_length)

# The crosscut theorem computes the Möbius function by enumerating the 2^N sets of atoms, so that it is limited to germs with few atoms
const _CROSSCUT_AUTO = 16  # largest number of atoms for which mobius = :auto uses the crosscut theorem (2^16 = 65 536 sets of atoms)
const _CROSSCUT_MAX = 24   # largest number of atoms accepted with mobius = :crosscut (2^24, about 1.7×10⁷ sets of atoms)

"""
    certify(P::LCMResolution; square_zero::Bool = true, mobius::Symbol = :auto,
            nworkers::Integer = Threads.nthreads()) -> ResolutionCertificate

Checks the lcm resolution `P` (see [`lcm_resolution`](@ref)), and returns the report, as a [`ResolutionCertificate`](@ref). A failed check is recorded in the report, and never throws an exception.

The checks are done as follows:
- the homogeneity, the terms ``1[y]1`` and the lengths of the labels are computed in one pass over the terms of the differential;
- ``d² = 0`` is checked: each column of ``d_{n+1}`` is composed with the columns of ``d_n``, with the products of simples given by the germ, and the result is put in normal form. If `nworkers > 1` and the germ is safe for concurrent reads (e.g. a `TableGerm`), the columns are split between `nworkers` tasks; for a lazy germ (e.g. a `CoxeterGerm`), the computation is done in a single task. With `square_zero = false`, this check, which is the costliest, is skipped;
- the values ``μ(1, ω)`` of the Möbius function, used for the Euler characteristic and for the degrees by weight, are computed according to the keyword argument `mobius`:
   - `:crosscut` uses the crosscut theorem of Rota, with ``2^N`` right lcms for ``N`` atoms; it applies to any germ with at most 24 atoms;
   - `:layers` makes one pass over the intervals of the lattice of simples, for a germ whose simples are all indexed;
   - `:none` skips this check;
   - `:auto` uses `:crosscut` up to 16 atoms (for example, for the classical braid monoids of Coxeter groups, even with a lazy germ), `:layers` above 16 atoms for a germ whose simples are all indexed (for example, for the dual braid monoids), and `:none` otherwise.

The arithmetic of the coefficients is checked: an overflow throws an `OverflowError`, instead of giving a wrong report. An `ArgumentError` is thrown if the complex is not an lcm resolution, if `mobius` is not one of the values above or cannot be used for the germ, or if `nworkers < 1`.
"""
function certify(R::LCMResolution; square_zero::Bool = true, mobius::Symbol = :auto,
                 nworkers::Integer = Threads.nthreads())
    nworkers >= 1 || throw(ArgumentError("certify: nworkers must be at least 1 (nworkers = $nworkers)"))
    T = cell_tree(R)
    G = T.germ
    method = _mobius_method(G, mobius)
    top = last(range(R))
    failures = Pair{Symbol, String}[]
    times = Pair{Symbol, Float64}[]
    cells = [ncells(T, n) for n ∈ 0:top]
    terms = [nnz(differential(R, n)) for n ∈ 0:(top - 1)]

    t = time_ns()
    homogeneity, identity_terms, max_length, h_failure = _homogeneity(R, T)
    h_failure === nothing || push!(failures, :homogeneity => h_failure)
    push!(times, :homogeneity => _seconds(t))

    square = nothing
    if square_zero
        t = time_ns()
        square, s_failure = _square_zero(R, G; nworkers)
        s_failure === nothing || push!(failures, :square_zero => _square_zero_message(T, s_failure))
        push!(times, :square_zero => _seconds(t))
    end

    euler = mobius_sum = split_weights = nothing
    if method !== :none
        t = time_ns()
        μ = method === :crosscut ? _mobius_crosscut(G) : _mobius_values(G)
        push!(times, :mobius => _seconds(t))
        t = time_ns()
        euler, mobius_sum, split_weights, e_failure = _euler(T, μ)
        e_failure === nothing || push!(failures, :euler => e_failure)
        push!(times, :euler => _seconds(t))
    end
    return ResolutionCertificate(cells, terms, homogeneity, square, method, euler, mobius_sum, split_weights,
                                 identity_terms, max_length, failures, times)
end

certify(::AbstractChainComplex; kwargs...) =
    throw(ArgumentError("certify: the complex is not an lcm resolution (see lcm_resolution)"))

# Returns the method used to compute the Möbius function, after checking that it can be used for G
function _mobius_method(G::AbstractGerm, mobius::Symbol)
    N = natoms(G)
    if mobius === :auto
        return N <= _CROSSCUT_AUTO ? :crosscut : applicable(_simple_indices, G) ? :layers : :none
    elseif mobius === :crosscut
        N <= _CROSSCUT_MAX ||
            throw(ArgumentError("certify: mobius = :crosscut is limited to $_CROSSCUT_MAX atoms (the germ has $N atoms)"))
    elseif mobius === :layers
        applicable(_simple_indices, G) ||
            throw(ArgumentError("certify: mobius = :layers needs a germ whose simples are all indexed (a tabulated germ)"))
    elseif mobius !== :none
        throw(ArgumentError("certify: mobius must be :auto, :crosscut, :layers or :none (mobius = :$mobius)"))
    end
    return mobius
end

# Returns the time elapsed since t, in seconds
_seconds(t::UInt64) = (time_ns() - t) / 1e9

# Returns the product of the simples s and t (0 for the identity), or nothing if it is not a simple
@inline function _mul_or_nothing(G::AbstractGerm, s::Integer, t::Integer)
    iszero(s) && return Int32(t)
    iszero(t) && return Int32(s)
    return product(G, s, t)
end

# Display of a generating cell in messages (as in the snapshots): as an atom sequence ("-" for the generating cell of degree 0)
_cell_string(T::CellTree, x::Integer) = cell_degree(T, x) == 0 ? "-" : join(atom_sequence(T, x), '.')

# Display of a term in messages (as in the lines "D" of the snapshots)
_term_string(G::AbstractGerm, T::CellTree, c::Integer, σ::Integer, y::Integer, τ::Integer) =
    string(c > 0 ? "+$c" : "$c", " ", _simple_string(G, σ), " [", _cell_string(T, y), "] ", _simple_string(G, τ))

# ----------------------------------------------- #
# Homogeneity, terms 1[y]1, lengths of the labels #
# ----------------------------------------------- #

# Returns, in one pass over the terms of the differential: the number of terms σ[y]τ of the boundaries dx such that σπ(y)τ ≠ π(x); the numbers of terms 1[y]1 and the largest values of ℓ(σ) + ℓ(τ) in each d_n; and the description of the first inhomogeneous term (or nothing)
function _homogeneity(R::LCMResolution, T::CellTree)
    G = T.germ
    top = last(range(R))
    bad = 0
    first_bad = nothing
    identity = zeros(Int, top)
    max_length = zeros(Int, top)
    for n ∈ 0:(top - 1)
        d = differential(R, n)
        rows, labs, vals = rowvals(d), labels(d), nonzeros(d)
        row0 = first(cell_range(T, n)) - 1
        col0 = first(cell_range(T, n + 1)) - 1
        for j ∈ 1:size(d, 2)
            x = col0 + j
            πx = cell_weight(T, x)
            for k ∈ nzrange(d, j)
                y = row0 + Int(rows[k])
                σ, τ = labs[k]
                max_length[n + 1] = max(max_length[n + 1], length(G, σ) + length(G, τ))
                iszero(σ) && iszero(τ) && (identity[n + 1] += 1)
                p = _mul_or_nothing(G, σ, cell_weight(T, y))
                p === nothing || (p = _mul_or_nothing(G, p, τ))
                if p != πx
                    bad += 1
                    first_bad === nothing && (first_bad = string("d_$n, cell ", _cell_string(T, x), ": term ",
                                                                 _term_string(G, T, vals[k], σ, y, τ),
                                                                 " of another weight"))
                end
            end
        end
    end
    return bad, identity, max_length, first_bad
end

# ------ #
# d² = 0 #
# ------ #

# Returns the number of nonzero columns of the matrices of d_n ∘ d_{n+1}, over all n, for a complex of bimodules over the germ G, and the first of these columns in the order (n, column), or nothing if there is none
# The first column is given as (n, column, info), where info is its first remaining term (a BimoduleTerm whose cell is a row of d_n), or the pair of simples whose product is not a simple
# The columns are composed independently, and split between nworkers tasks if the germ is safe for concurrent reads; the result does not depend on the split
function _square_zero(C::AbstractChainComplex, G::AbstractGerm; nworkers::Integer = 1)
    nw = _thread_safe(G) ? Int(nworkers) : 1
    degrees = range(C)
    total = 0
    first_failure = nothing
    for n ∈ first(degrees):(last(degrees) - 2)
        count, j, info = _square_zero_pair(differential(C, n), differential(C, n + 1), G, nw)
        total += count
        first_failure === nothing && j > 0 && (first_failure = (n = n, column = j, info = info))
    end
    return total, first_failure
end

# Returns the number of nonzero columns of A ∘ B, the index of the first one (0 if there is none) and its information (see _compose_column!), using nw tasks
function _square_zero_pair(A::LabelledSparseMatrix, B::LabelledSparseMatrix, G::AbstractGerm, nw::Int)
    ncol = size(B, 2)
    (nw == 1 || ncol <= 1) && return _square_zero_columns(A, B, G, 1:ncol, BimoduleTerm[])
    chunks = collect(Iterators.partition(1:ncol, cld(ncol, 8 * nw)))
    next = Threads.Atomic{Int}(1)
    tasks = [Threads.@spawn(_square_zero_worker(A, B, G, chunks, next)) for _ ∈ 1:min(nw, length(chunks))]
    count, first_j, first_info = 0, 0, nothing
    for task ∈ tasks
        c, j, info = fetch(task)
        count += c
        if j > 0 && (first_j == 0 || j < first_j)
            first_j, first_info = j, info
        end
    end
    return count, first_j, first_info
end

# Task of _square_zero_pair: composes the chunks of columns, taken in turn from the shared counter next
function _square_zero_worker(A, B, G, chunks, next)
    buffer = BimoduleTerm[]
    count, first_j, first_info = 0, 0, nothing
    while true
        i = Threads.atomic_add!(next, 1)
        i > length(chunks) && break
        c, j, info = _square_zero_columns(A, B, G, chunks[i], buffer)
        count += c
        if j > 0 && (first_j == 0 || j < first_j)
            first_j, first_info = j, info
        end
    end
    return count, first_j, first_info
end

# Returns the number of nonzero columns of A ∘ B among the columns cols, taken in increasing order, the index of the first one (0 if there is none) and its information
function _square_zero_columns(A, B, G, cols, buffer)
    count, first_j, first_info = 0, 0, nothing
    for j ∈ cols
        info = _compose_column!(buffer, A, B, j, G)
        info === nothing && continue
        count += 1
        if first_j == 0
            first_j, first_info = j, info
        end
    end
    return count, first_j, first_info
end

# Computes in buffer the column j of A ∘ B, in normal form: the sum of the terms c·c′·(σσ′)[z](τ′τ), for each term c·σ[y]τ of the column j of B and each term c′·σ′[z]τ′ of the column y of A
# Returns nothing if this column is zero, and its first term otherwise, or the pair of simples whose product is not a simple
function _compose_column!(buffer::Vector{BimoduleTerm}, A::LabelledSparseMatrix,
                          B::LabelledSparseMatrix, j::Integer, G::AbstractGerm)
    empty!(buffer)
    Ar, Al, Av = rowvals(A), labels(A), nonzeros(A)
    Br, Bl, Bv = rowvals(B), labels(B), nonzeros(B)
    for q ∈ nzrange(B, j)
        y = Br[q]
        σ, τ = Bl[q]
        c = Int64(Bv[q])
        for p ∈ nzrange(A, y)
            σ′, τ′ = Al[p]
            s = _mul_or_nothing(G, σ, σ′)
            s === nothing && return (Int32(σ), Int32(σ′))
            t = _mul_or_nothing(G, τ′, τ)
            t === nothing && return (Int32(τ′), Int32(τ))
            push!(buffer, BimoduleTerm(Ar[p], s, t, Base.checked_mul(c, Int64(Av[p]))))
        end
    end
    _normalise!(buffer)
    return isempty(buffer) ? nothing : buffer[1]
end

# Returns the description of the first nonzero column f of d_n ∘ d_{n+1}
function _square_zero_message(T::CellTree, f)
    G = T.germ
    x = first(cell_range(T, f.n + 2)) + f.column - 1
    head = string("d_", f.n, " ∘ d_", f.n + 1, ", cell ", _cell_string(T, x), ": ")
    info = f.info
    info isa BimoduleTerm || return string(head, "the product of ", _simple_string(G, info[1]), " and ",
                                           _simple_string(G, info[2]), " is not a simple")
    z = first(cell_range(T, f.n)) + Int(info.cell) - 1
    return string(head, "remaining term ", _term_string(G, T, info.coef, info.left, z, info.right))
end

"""
    is_square_zero(C::AbstractChainComplex; nworkers::Integer = Threads.nthreads())

Tests whether ``d_n ∘ d_{n+1} = 0`` holds for every `n`, for a complex `C` of bimodules over a germ, such as an lcm resolution. The compositions are computed in the bimodules with the products of the germ, as in [`certify`](@ref), with `nworkers` tasks if the germ is safe for concurrent reads.
"""
function Complexes.is_square_zero(C::AbstractChainComplex{A, _LCMMatrix};
                                  nworkers::Integer = Threads.nthreads()) where {A <: MonoidAlgebra{<:Any, <:AbstractGerm}}
    algebra = base_ring(C)
    algebra.side === :both || throw(ArgumentError("is_square_zero: labels in pairs, but the algebra is one-sided"))
    nworkers >= 1 || throw(ArgumentError("is_square_zero: nworkers must be at least 1 (nworkers = $nworkers)"))
    return first(_square_zero(C, algebra.monoid; nworkers)) == 0
end

# ------------------------------------------ #
# Euler characteristic and degrees by weight #
# ------------------------------------------ #

# Access to the values μ(1, ω) of the Möbius function, given as the vector of all the values or as the dictionary of the nonzero ones
_mu(μ::Vector{Int}, ω::Integer) = μ[Int(ω) + 1]
_mu(μ::Dict{Int32, Int}, ω::Integer) = get(μ, Int32(ω), 0)
_mu_support(μ::Vector{Int}) = (Int32(i - 1) for i ∈ eachindex(μ) if !iszero(μ[i]))
_mu_support(μ::Dict{Int32, Int}) = keys(μ)
_mu_abs_sum(μ::Vector{Int}) = sum(abs, μ)
_mu_abs_sum(μ::Dict{Int32, Int}) = sum(abs, values(μ); init = 0)

# Returns the number of weights ω such that Σₙ (−1)ⁿ cₙ(ω) ≠ μ(1, ω), among the weights of the generating cells and the simples ω such that μ(1, ω) ≠ 0; the sum Σ |μ(1, ω)|; the number of weights whose generating cells have several degrees; and the description of the first failure (or nothing)
# The values of μ are given as the vector of all the values or as the dictionary of the nonzero ones
function _euler(T::CellTree, μ)
    G = T.germ
    stats = Dict{Int32, NTuple{3, Int}}()    # weight => (Σ (−1)ⁿ cₙ, lowest degree, highest degree)
    for x ∈ 1:ncells(T)
        ω = cell_weight(T, x)
        d = cell_degree(T, x)
        e, lo, hi = get(stats, ω, (0, typemax(Int), -1))
        stats[ω] = (iseven(d) ? e + 1 : e - 1, min(lo, d), max(hi, d))
    end
    split_weights = count(s -> s[2] != s[3], values(stats))
    weights = Set{Int32}(keys(stats))
    union!(weights, _mu_support(μ))
    bad = sort!([ω for ω ∈ weights if first(get(stats, ω, (0, 0, 0))) != _mu(μ, ω)])
    message = nothing
    if !isempty(bad)
        ω = first(bad)
        message = string("weight ", _simple_string(G, ω), ": Σₙ (−1)ⁿ cₙ = ", first(get(stats, ω, (0, 0, 0))),
                         ", μ(1, ω) = ", _mu(μ, ω))
    end
    return length(bad), _mu_abs_sum(μ), split_weights, message
end

# ------- #
# Display #
# ------- #

# Returns "1 word" or "k words"
_plural(k::Integer, word::AbstractString) = k == 1 ? "1 $word" : "$k $(word)s"

# Summaries of the checks of correctness, of minimality and of linearity, for the short display
function _correctness_summary(c::ResolutionCertificate)
    is_correct(c) && return "correct"
    parts = String[]
    c.homogeneity > 0 && push!(parts, _plural(c.homogeneity, "inhomogeneous term"))
    if c.square_zero === nothing
        push!(parts, "d² not checked")
    elseif c.square_zero > 0
        push!(parts, "d² ≠ 0 on " * _plural(c.square_zero, "column"))
    end
    if c.euler === nothing
        push!(parts, "Euler not checked")
    elseif c.euler > 0
        push!(parts, "Euler fails on " * _plural(c.euler, "weight"))
    end
    all(endswith(" not checked"), parts) && return "not certified (" * join(parts, ", ") * ")"
    return "not correct (" * join(parts, ", ") * ")"
end

_minimality_summary(c::ResolutionCertificate) =
    is_minimal(c) ? "minimal" : "not minimal (" * _plural(sum(c.identity_terms), "term") * " 1[y]1)"

function _linearity_summary(c::ResolutionCertificate)
    is_linear(c) && return "linear"
    m = maximum(c.max_label_length; init = 0)
    return m <= 1 ? "not linear (terms 1[y]1)" : "not linear (max ℓ(σ) + ℓ(τ) = $m)"
end

Base.show(io::IO, c::ResolutionCertificate) =
    print(io, "ResolutionCertificate: ", _correctness_summary(c), ", ", _minimality_summary(c), ", ",
          _linearity_summary(c))

# Returns the total time of the steps, or nothing if none of them was done
_time(c::ResolutionCertificate, steps...) =
    any(k -> any(p -> p.first === k, c.times), steps) ?
        sum((p.second for p ∈ c.times if p.first ∈ steps); init = 0.0) : nothing

# Returns the description of the first failure of the check key, or nothing
_failure(c::ResolutionCertificate, key::Symbol) =
    (i = findfirst(p -> p.first === key, c.failures); i === nothing ? nothing : c.failures[i].second)

# Writes the line of the check key in the detailed display
function _check_line(io::IO, c::ResolutionCertificate, key::Symbol, label::String, status::String, steps...)
    t = _time(c, key, steps...)
    print(io, "\n    ", rpad(label, 24), rpad(status, 24), t === nothing ? "" : string(round(t; digits = 2), " s"))
    message = _failure(c, key)
    message === nothing || print(io, "\n      first: ", message)
end

function Base.show(io::IO, ::MIME"text/plain", c::ResolutionCertificate)
    print(io, "ResolutionCertificate: ", sum(c.cells), " cells, ", sum(c.terms; init = 0), " terms")
    print(io, "\n  correct: ", is_correct(c) ? "yes" : "no: " * _correctness_summary(c))
    _check_line(io, c, :homogeneity, "homogeneity",
                c.homogeneity == 0 ? "ok" : _plural(c.homogeneity, "term"))
    _check_line(io, c, :square_zero, "d² = 0 (bimodules)",
                c.square_zero === nothing ? "not checked" : c.square_zero == 0 ? "ok" : _plural(c.square_zero, "column"))
    _check_line(io, c, :euler, "Euler by weight",
                c.euler === nothing ? "not checked" :
                    (c.euler == 0 ? "ok" : _plural(c.euler, "weight")) * " (μ by $(c.mobius_method))", :mobius)
    print(io, "\n  minimal: ", is_minimal(c) ? "yes (no term 1[y]1)" :
              "no (" * _plural(sum(c.identity_terms), "term") * " 1[y]1, by degree " * join(c.identity_terms, ", ") * ")")
    print(io, "\n    ", rpad("one degree per weight", 24))
    if c.split_weights === nothing
        print(io, "not checked")
    else
        print(io, c.split_weights == 0 ? "yes" : "no, " * _plural(c.split_weights, "weight") * " in several degrees",
              " (Σ|μ| = ", c.mobius_sum, ", ", sum(c.cells), " cells)")
        is_minimal(c) && c.split_weights > 0 && c.euler == 0 &&
            print(io, "\n    note: minimal, but some intervals have homology in several degrees")
    end
    print(io, "\n  linear: ", is_linear(c) ? "yes" : "no", " (max ℓ(σ) + ℓ(τ) by degree: ",
          isempty(c.max_label_length) ? "none" : join(c.max_label_length, ", "), ")")
end
