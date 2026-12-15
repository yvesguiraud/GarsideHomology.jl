###################
# Tabulated germs #
###################

"""
    TableGerm{K} <: AbstractGerm

The concrete type of tabulated germs. Those germs compute all simples and some operations on them at construction, and store them in tables. This type of germs is used for germs with a small number of simples. The parameter `K` is the number of 64-bit words used to store the left descents of a simple (in a [`StaticBitSet{K}`](@ref)).

The simples are indexed in the deglex order on the smallest reduced words that represent them: the identity has index `0`, the atoms have the indices `1:N`, and the other simples follow by increasing length.

With `N` atoms and `n` simples, the germ stores the following operations in dense tables of size `N × n`, for every simple `σ` and every atom `α`:
- the right cover `σα`;
- the right complement `α \\ σ`;
- the right lcm `σ ∨ α` and the right complement `σ \\ (σ ∨ α)`.

It also stores, for each simple `σ`, its left descents (the atoms that left-divide `σ`), its length, and the lexicographic rank of its smallest representative word.

For simples `σ` and `τ`, the product `στ` (resp. right complement `σ \\ τ`) is computed by iteration on the smallest word representing `τ` (resp. `σ`), in `ℓ(τ)` (resp. `ℓ(σ)`) steps; the result is read directly in the corresponding table if `τ` (resp. `σ`) is an atom. The memory footprint is linear in `n·N`, taking about 16 bytes per simple and atom (for example, 46 MiB for ``B^*(E₈)``).

A `TableGerm` is built by the function [`tabulate`](@ref), or by the constructor `TableGerm(R, identity)` where `R` is a matrix containing the right covers. It can also be built by the constructor `TableGerm(G)` for any germ `G` whose simples are all indexed. The tables are written only by the constructor, so that a `TableGerm` can be read by several threads at once.
"""
struct TableGerm{K} <: AbstractGerm
    # The data corresponding to the simple s is at the position s + 1 (see _ix) in the vectors and in the columns of the matrices. An undefined value is marked as -1.
    natoms::Int                          # the number N of atoms
    lengths::Vector{UInt8}               # lengths[s + 1] = ℓ(s)
    descents::Vector{StaticBitSet{K}}    # descents[s + 1]: the left descents of s (the atoms a ≼ s)
    right_covers::Matrix{Int32}          # right_covers[a, s + 1] = sa if simple, or -1 otherwise
    atom_complements::Matrix{Int32}      # atom_complements[a, s + 1] = a \ s if a ≼ s, or -1 otherwise
    atom_lcms::Matrix{NTuple{2, Int32}}  # atom_lcms[a, ω + 1] = (ω ∨ a, ω \ (ω ∨ a)), and (ω, 0) if a ≼ ω
    lex_ranks::Vector{Int32}             # lex_ranks[s + 1]: rank of the smallest word of s in the lexicographic order
end

@inline _ix(s::Integer) = Int(s) + 1

# --------- #
# Interface #
# --------- #

natoms(G::TableGerm) = G.natoms
nsimples(G::TableGerm) = length(G.lengths)
_simple_indices(G::TableGerm) = Int32(0):Int32(length(G.lengths) - 1)
Base.length(G::TableGerm, σ::Integer) = Int(G.lengths[_ix(σ)])
left_descents(G::TableGerm, σ::Integer) = G.descents[_ix(σ)]

isless_lex(G::TableGerm, σ::Integer, τ::Integer) = G.lex_ranks[_ix(σ)] < G.lex_ranks[_ix(τ)]

isless_deglex(G::TableGerm, σ::Integer, τ::Integer) =
    (checkbounds(G.lengths, _ix(σ)); checkbounds(G.lengths, _ix(τ)); Int32(σ) < Int32(τ))

function lcm_atom(G::TableGerm, ω::Integer, α::Integer)
    μ, τ = G.atom_lcms[α, _ix(ω)]
    return (lcm = μ, complement = τ)
end

function product(G::TableGerm, σ::Integer, τ::Integer)
    checkbounds(G.lengths, _ix(σ))
    checkbounds(G.lengths, _ix(τ))
    x, y = Int32(σ), Int32(τ)
    iszero(y) && return x
    iszero(x) && return y
    R = G.right_covers
    if y <= G.natoms    # τ is an atom
        v = R[y, _ix(x)]
        return v < 0 ? nothing : v
    end
    Q = G.atom_complements
    while !iszero(y)
        a = first(G.descents[_ix(y)])
        x = R[a, _ix(x)]
        x < 0 && return nothing
        y = Q[a, _ix(y)]
    end
    return x
end

function ldiv(G::TableGerm, σ::Integer, τ::Integer)
    checkbounds(G.lengths, _ix(σ))
    checkbounds(G.lengths, _ix(τ))
    x, y = Int32(σ), Int32(τ)
    iszero(x) && return y
    x == y && return Int32(0)
    Q = G.atom_complements
    if x <= G.natoms    # σ is an atom
        v = Q[x, _ix(y)]
        return v < 0 ? nothing : v
    end
    G.lengths[_ix(x)] < G.lengths[_ix(y)] || return nothing
    while !iszero(x)
        a = first(G.descents[_ix(x)])
        y = Q[a, _ix(y)]
        y < 0 && return nothing
        x = Q[a, _ix(x)]
    end
    return y
end

# ----------------- #
# Equality and hash #
# ----------------- #

Base.:(==)(G::TableGerm, H::TableGerm) =
    G.natoms == H.natoms &&
    G.lengths == H.lengths &&
    G.descents == H.descents &&
    G.right_covers == H.right_covers &&
    G.atom_complements == H.atom_complements &&
    G.atom_lcms == H.atom_lcms &&
    G.lex_ranks == H.lex_ranks

Base.hash(G::TableGerm, h::UInt) =
    hash(G.right_covers, hash(G.lengths, hash(G.natoms, hash(:TableGerm, h))))

# ------- #
# Display #
# ------- #

Base.show(io::IO, G::TableGerm) =
    print(io, "TableGerm with ", G.natoms, " atoms and ", length(G.lengths), " simples")

function Base.show(io::IO, ::MIME"text/plain", G::TableGerm{K}) where {K}
    println(io, "TableGerm{", K, "} with ", G.natoms, " atoms and ", length(G.lengths), " simples")
    print(io, "  maximal length ", Int(maximum(G.lengths)), ", ",
          round(Base.summarysize(G) / 2^20; digits = 1), " MiB")
end

# ---------------------------------- #
# Construction from the right covers #
# ---------------------------------- #

_tab_error(msg) = throw(ArgumentError("tabulate: " * msg))

"""
    tabulate(R::AbstractMatrix{<:Integer}, identity::Integer) -> (G, renumber)

Returns the [`TableGerm`](@ref) `G` built from a matrix `R` of right covers, together with the new indices of its simples.

The simples are indexed by `1:n` in any order (provisional indices), and `identity` is the index of the identity. The matrix `R` is of size `N × n`, where `N` is the number of atoms and `n` is that of simples, and the entry `R[α, σ]` contains the product `σα` if it is a simple, and `0` otherwise; the atoms are thus in the entries `R[α, identity]`, in the order of the rows. In the result, `renumber[i]` is the index in `G` of the simple of index `i` in `R`, and the inverse correspondence is `sortperm(renumber)`.

The construction checks the following properties, and throws an `ArgumentError` naming the provisional simples if one of the tests fails:
- the entries of `R` and the atoms are valid;
- every simple is reached from the identity;
- homogeneity: each cover adds 1 to the length, and the lengths are at most 255;
- right and left cancellation;
- associativity;
- the germ is bounded: there is a single simple without right cover;
- each simple has a common multiple with each atom, the smallest of which is unique among the common multiples of its length.

The full lattice property and the numbers of simples and of intervals are checked separately (see [`verify`](@ref) and [`fingerprint`](@ref)).
"""
tabulate(R0::AbstractMatrix{<:Integer}, identity::Integer) = _tabulate(R0, identity, nothing)

# Durations of the steps of the construction, kept for measurements. If a vector `timings` is given, each step pushes `name => seconds`. If the argument is `nothing`, then nothing is done.
@inline _mark!(::Nothing, ::Symbol, t::UInt64) = t
function _mark!(timings::Vector{Pair{Symbol, Float64}}, name::Symbol, t::UInt64)
    now = time_ns()
    push!(timings, name => (now - t) / 1e9)
    return now
end

function _tabulate(R0::AbstractMatrix{<:Integer}, identity::Integer, timings)
    t = time_ns()
    N, n = size(R0)
    n >= 1 || _tab_error("no simple")
    n <= typemax(Int32) || _tab_error("$n simples, at most typemax(Int32) allowed")
    1 <= identity <= n || _tab_error("identity $identity out of 1:$n")
    e = Int32(identity)
    R = Matrix{Int32}(undef, N, n)
    for p ∈ 1:n, a ∈ 1:N
        v = R0[a, p]
        0 <= v <= n || _tab_error("entry R[$a, $p] = $v out of 0:$n")
        R[a, p] = v
    end
    atom = Vector{Int32}(undef, N)
    seen = falses(n)
    for a ∈ 1:N
        x = R[a, e]
        x != 0 || _tab_error("atom $a missing: R[$a, identity] = 0")
        x != e || _tab_error("atom $a is the identity")
        seen[x] && _tab_error("atom $a repeated: simple $x")
        seen[x] = true
        atom[a] = x
    end
    t = _mark!(timings, :input, t)

    # 1. Computation of lengths; homogeneity check
    len = fill(Int32(-1), n)
    len[e] = 0
    bylen = Vector{Int32}(undef, n)
    bylen[1] = e
    head, tail = 1, 1
    while head <= tail
        x = bylen[head]
        head += 1
        for a ∈ 1:N
            y = R[a, x]
            y == 0 && continue
            if len[y] < 0
                len[y] = len[x] + 1
                tail += 1
                bylen[tail] = y
            elseif len[y] != len[x] + 1
                _tab_error("not homogeneous: the cover $x → $y by atom $a goes from length " *
                           "$(len[x]) to length $(len[y])")
            end
        end
    end
    tail == n || _tab_error("simple $(findfirst(<(0), len)) not reached from the identity")
    maxlen = len[bylen[n]]
    maxlen <= 255 || _tab_error("length $maxlen of simple $(bylen[n]) larger than 255")
    t = _mark!(timings, :lengths, t)

    # Right cancellation: ua = va implies u = v, so the rows of R are injective
    mark = zeros(Int32, n)
    for a ∈ 1:N, x ∈ 1:n
        y = R[a, x]
        y == 0 && continue
        mark[y] == a && _tab_error("right cancellation fails: two simples times atom $a give $y")
        mark[y] = a
    end
    t = _mark!(timings, :right_cancellation, t)

    # 2. Left covers (L[a, u] = au), propagated along the right covers: a(ub) = (au)b; the values reached by different paths must agree (associativity check)
    L = zeros(Int32, N, n)
    done = falses(n)
    for a ∈ 1:N
        L[a, e] = atom[a]
    end
    done[e] = true
    for u ∈ bylen, b ∈ 1:N
        v = R[b, u]
        v == 0 && continue
        first_path = !done[v]
        for a ∈ 1:N
            au = L[a, u]
            w = au == 0 ? Int32(0) : R[b, au]
            if first_path
                L[a, v] = w
            elseif L[a, v] != w
                _tab_error("not associative: atom $a times simple $v (= $u · atom $b) " *
                           "gives $(L[a, v]) and $w along two paths")
            end
        end
        done[v] = true
    end
    t = _mark!(timings, :left_covers, t)

    # 3. Right complements of the atoms (left cancellation check), descents, boundedness check
    Q = zeros(Int32, N, n)
    for u ∈ 1:n, a ∈ 1:N
        ν = L[a, u]
        ν == 0 && continue
        Q[a, ν] == 0 || _tab_error("left cancellation fails: atom $a times $(Q[a, ν]) and " *
                                   "times $u give $ν")
        Q[a, ν] = u
    end
    t = _mark!(timings, :atom_complements, t)
    maximal = [x for x ∈ 1:n if all(iszero, view(R, :, x))]
    length(maximal) == 1 ||
        _tab_error("not bounded: $(length(maximal)) simples without right cover ($(first(maximal, 5)))")
    firstdesc = zeros(Int32, n)
    for ν ∈ 1:n
        a = findfirst(!iszero, view(Q, :, ν))
        firstdesc[ν] = a === nothing ? 0 : a
    end
    t = _mark!(timings, :bounded, t)

    # 4. Canonical indices, stratum by stratum: key (first letter, rank of the rest)
    canon = Vector{Int32}(undef, n)
    srank = zeros(Int32, n)
    canon[e] = 0
    srank[e] = 1
    lo = 2
    while lo <= n
        k = len[bylen[lo]]
        hi = lo
        while hi < n && len[bylen[hi + 1]] == k
            hi += 1
        end
        layer = view(bylen, lo:hi)
        layer_keys = [(firstdesc[ν], srank[Q[firstdesc[ν], ν]]) for ν ∈ layer]
        for (r, i) ∈ enumerate(sortperm(layer_keys))
            ν = layer[i]
            srank[ν] = r
            canon[ν] = lo - 2 + r
        end
        lo = hi + 1
    end
    t = _mark!(timings, :canonical, t)

    # 5. Lexicographic ranks: the smallest words are closed under prefixes, so they form a tree, whose preorder is the lexicographic order
    parent = zeros(Int32, n)
    lastletter = zeros(Int32, n)
    for ν ∈ view(bylen, 2:n)
        a = firstdesc[ν]
        rest = Q[a, ν]
        if rest == e
            parent[ν], lastletter[ν] = e, a
        else
            parent[ν] = L[a, parent[rest]]
            lastletter[ν] = lastletter[rest]
            parent[ν] != 0 || _tab_error("internal error: prefix of $ν not simple")
        end
    end
    children = sort!([(parent[ν], lastletter[ν], ν) for ν ∈ 1:n if ν != e])
    start = zeros(Int, n + 1)   # children of x: start[x]:start[x + 1] - 1
    for (p, _, _) ∈ children
        start[p + 1] += 1
    end
    start[1] = 1
    for x ∈ 1:n
        start[x + 1] += start[x]
    end
    lexrank = Vector{Int32}(undef, n)
    stack = Int32[e]
    r = Int32(0)
    while !isempty(stack)
        x = pop!(stack)
        lexrank[x] = r
        r += Int32(1)
        for k ∈ (start[x + 1] - 1):-1:start[x]
            push!(stack, children[k][3])
        end
    end
    t = _mark!(timings, :lex_ranks, t)

    K = max(1, cld(N, 64))
    G = _tabulate_canonical(Val(K), N, n, R, Q, len, canon, lexrank, timings, t)
    return G, canon
end

# Computes tables in the deglex order and lcms with atoms
function _tabulate_canonical(::Val{K}, N, n, R, Q, len, canon, lexrank, timings, t) where {K}
    lengths = Vector{UInt8}(undef, n)
    ranks = Vector{Int32}(undef, n)
    Rc = Matrix{Int32}(undef, N, n)
    Qc = Matrix{Int32}(undef, N, n)
    for x ∈ 1:n
        c = canon[x] + 1
        lengths[c] = len[x]
        ranks[c] = lexrank[x]
        for a ∈ 1:N
            Rc[a, c] = R[a, x] == 0 ? Int32(-1) : canon[R[a, x]]
            Qc[a, c] = Q[a, x] == 0 ? Int32(-1) : canon[Q[a, x]]
        end
    end
    descents = Vector{StaticBitSet{K}}(undef, n)
    for c ∈ 1:n
        descents[c] = StaticBitSet{K}(a for a ∈ 1:N if Qc[a, c] >= 0)
    end
    t = _mark!(timings, :tables, t)

    lcms = Matrix{NTuple{2, Int32}}(undef, N, n)
    visited = zeros(Int32, n)
    served = zeros(Int, N)
    layer = NTuple{2, Int32}[]
    next = NTuple{2, Int32}[]

    # The following loop computes right lcms ω ∨ a, for each simple ω, by a search of the right multiples m = ωt of ω, by increasing length of t: each pair (t, m) for a given length induces the pairs (tb, mb) for the next length, for the atoms b such that mb is simple.
    # For an atom a with a ≼ ω, we have ω ∨ a = ω.
    # Otherwise, ω ∨ a is the first multiple m met such that a ≼ m, and the complement is the corresponding t.
    # The search for a given ω stops when every lcm ω ∨ a is found.
    # The array `visited` marks the multiples already met for ω, and `served[a]` is the length where the atom a got its lcm (-1 if a ≼ ω, and 0 if not yet found).

    for ω ∈ Int32(0):Int32(n - 1)
        fill!(served, 0)
        nserved = 0
        for a ∈ descents[ω + 1]
            lcms[a, ω + 1] = (ω, Int32(0))
            served[a] = -1
            nserved += 1
        end
        empty!(layer)
        push!(layer, (Int32(0), ω))
        visited[ω + 1] = ω + 1
        depth = 0
        while nserved < N
            depth += 1
            empty!(next)
            for (t, m) ∈ layer, b ∈ 1:N
                m2 = Rc[b, m + 1]
                (m2 < 0 || visited[m2 + 1] == ω + 1) && continue
                visited[m2 + 1] = ω + 1
                t2 = Rc[b, t + 1]
                t2 >= 0 || _tab_error("not a Garside germ: a right divisor of $(m2) is not simple")
                push!(next, (t2, m2))
            end
            isempty(next) && _tab_error("no common multiple of simple $ω and an atom")
            for (t2, m2) ∈ next, a ∈ descents[m2 + 1]
                if served[a] == 0
                    lcms[a, ω + 1] = (m2, t2)
                    served[a] = depth
                    nserved += 1
                elseif served[a] == depth
                    _tab_error("no lcm: simple $ω and atom $a have two minimal common " *
                               "multiples of length $(lengths[m2 + 1]), $(lcms[a, ω + 1][1]) and $m2")
                end
            end
            layer, next = next, layer
        end
    end
    _mark!(timings, :lcms, t)
    return TableGerm{K}(N, lengths, descents, Rc, Qc, lcms, ranks)
end

"""
    TableGerm(R::AbstractMatrix{<:Integer}, identity::Integer)
    TableGerm(G::AbstractGerm)
    TableGerm(M::Union{BraidMonoid, DualBraidMonoid})

Methods to compute a tabulated germ from different types of inputs.

- `TableGerm(R, identity)` returns the tabulated germ given by its matrix `R` of right covers.

- `TableGerm(G)` returns the tabulated germ of a germ `G` whose simples are all indexed.

- `TableGerm(M)`, added by the extension for Chevie, returns the germ of a classical or dual braid monoid built by Chevie, as a tabulated germ (whatever the number of its simples, whereas [`germ`](@ref)`(M)` chooses tabulated germs only if `M` has a small number of simples).
"""
TableGerm(R::AbstractMatrix{<:Integer}, identity::Integer) = first(tabulate(R, identity))
TableGerm(G::AbstractGerm) = first(tabulate(G))

# Right covers of a germ whose simples are all indexed; `left = true` gives the left covers a·s, which are the right covers of Mᵒᵖ.
function _covers(G::AbstractGerm; left::Bool = false)
    S = _simple_indices(G)
    N = natoms(G)
    R = zeros(Int32, N, length(S))
    for s ∈ S, a ∈ 1:N
        v = left ? product(G, a, s) : product(G, s, a)
        R[a, s + 1] = v === nothing ? Int32(0) : v + Int32(1)
    end
    return R
end

"""
    tabulate(G::AbstractGerm) -> (T, renumber)

Returns the [`TableGerm`](@ref) `T` of a germ `G` whose simples are all indexed (that is, for which `simples(G)` is defined). The germ `T` is built from the right covers, together with the new indices: `renumber[σ + 1]` is the index in `T` of the simple `σ` of `G`. If the simples of `G` are already in the deglex order, then `renumber` is the identity.
"""
tabulate(G::AbstractGerm) = tabulate(_covers(G), 1)

"""
    opposite(G::AbstractGerm)

Returns the [`TableGerm`](@ref) of the opposite monoid of the monoid `M` presented by `G`. The opposite germ is built from the left covers `ασ` of `G`, which are the right covers of `Mᵒᵖ`. The result is recomputed at each call.
"""
opposite(G::AbstractGerm) = TableGerm(_covers(G; left = true), 1)

# TableGerms are safe for multithreaded reads, since their tables are never modified after construction
_thread_safe(::TableGerm) = true  # COV_EXCL_LINE (see the default method)

# The threshold on the number of simples, above which `germ` computes a lazy germ instead of a tabulated one
const _TABULATION_THRESHOLD = 5 * 10^5
