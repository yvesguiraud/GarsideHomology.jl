#############
# Snapshots #
#############

# Lines of the snapshots, format version 1 (test/data/reference/FORMAT.md): the lines of the generating cells (C) and of the differential (D), the header, and the writing of the files
# The keys and some values of the header, and the columns of the files of fingerprints, are in French: they belong to the format version 1, shared with the reference snapshots of Gauss.jl (test/data/reference/FORMAT.md), and are kept as is

# Returns the name of the simple s: its smallest representative word, with the atoms separated by dots, or "e" for the identity
_simple_string(G::AbstractGerm, s::Integer) = iszero(s) ? "e" : join(word(G, s), '.')

"""
    _cell_lines(T::CellTree, n; bar = false) -> Vector{String}

Returns the lines `C <degree> <atom sequence> <bar form> <weight>` of the generating cells of degree `n` of `T`, in the order of the generating cells (they must be sorted by bytes for the fingerprints). With `bar = true`, returns the lines `C <degree> <bar form> <weight>`, used for the fingerprints in bar form.
"""
function _cell_lines(T::CellTree, n::Integer; bar::Bool = false)
    G = T.germ
    words = Dict{Int32, String}()
    simple(s) = get!(() -> _simple_string(G, s), words, Int32(s))
    lines = String[]
    for x ∈ cell_range(T, n)
        b = n == 0 ? "[]" : "[" * join((simple(s) for s ∈ bar_form(T, x)), '|') * "]"
        w = simple(cell_weight(T, x))
        if bar
            push!(lines, "C $n $b $w")
        else
            a = n == 0 ? "-" : join(atom_sequence(T, x), '.')
            push!(lines, "C $n $a $b $w")
        end
    end
    return lines
end

"""
    _differential_lines(data::LCMProjectionData, n; bar = false) -> Vector{String}

Returns the lines `D <n> <source> <coef> <σ> <target> <τ>` of the differential `dₙ`, from the generating cells of degree `n + 1` to those of degree `n`: there is one line for each term `coef·σ[target]τ` of the boundary of each source. The generating cells are named by their atom sequences (`-` for the generating cell of degree 0), or by their bar forms if `bar = true`; the coefficients are written with their signs (`+1`, `-2`), and the simples by their smallest representative words. The lines are in the order of the generating cells (they must be sorted by bytes for the fingerprints).
"""
function _differential_lines(P::LCMProjectionData, n::Integer; bar::Bool = false)
    T = P.tree
    G = T.germ
    words = Dict{Int32, String}()
    simple(s) = get!(() -> _simple_string(G, s), words, Int32(s))
    name(x) = bar ? "[" * join((simple(s) for s ∈ bar_form(T, x)), '|') * "]" :
              (cell_degree(T, x) == 0 ? "-" : join(atom_sequence(T, x), '.'))
    lines = String[]
    for x ∈ cell_range(T, n + 1)
        sx = name(x)
        for t ∈ lcm_boundary(P, x)
            c = t.coef > 0 ? "+$(t.coef)" : "-$(-t.coef)"
            push!(lines, "D $n $sx $c $(simple(t.left)) $(name(t.cell)) $(simple(t.right))")
        end
    end
    return lines
end

# ------- #
# Writing #
# ------- #

# Returns the coefficient c with its sign (+1, -2)
_coefficient_string(c::Integer) = c > 0 ? "+$c" : "-$(-c)"

# Returns the groups of lines of the snapshot of the lcm resolution C, in the order of the file, as (section, n, lines with atom sequences, lines with bar forms), each sorted by bytes
function _snapshot_groups(C::LCMResolution, T::CellTree)
    G = T.germ
    words = Dict{Int32, String}()
    simple(s) = get!(() -> _simple_string(G, s), words, Int32(s))
    atom_name(x) = cell_degree(T, x) == 0 ? "-" : join(atom_sequence(T, x), '.')
    bar_name(x) = "[" * join((simple(s) for s ∈ bar_form(T, x)), '|') * "]"
    groups = NamedTuple{(:section, :n, :atoms, :bar), Tuple{String, Int, Vector{String}, Vector{String}}}[]
    for n ∈ range(C)
        push!(groups, (section = "C", n = n, atoms = sort!(_cell_lines(T, n)),
                       bar = sort!(_cell_lines(T, n; bar = true))))
    end
    for n ∈ first(range(C)):(last(range(C)) - 1)
        d = differential(C, n)
        source, target = cell_range(T, n + 1), cell_range(T, n)
        rows, labs, vals = Complexes.SparseArrays.rowvals(d), labels(d), Complexes.SparseArrays.nonzeros(d)
        a = String[]
        b = String[]
        for j ∈ 1:ncols(d)
            x = source[j]
            sa, sb = atom_name(x), bar_name(x)
            for k ∈ Complexes.SparseArrays.nzrange(d, j)
                y = target[rows[k]]
                σ, τ = simple(labs[k][1]), simple(labs[k][2])
                c = _coefficient_string(vals[k])
                push!(a, "D $n $sa $c $σ $(atom_name(y)) $τ")
                push!(b, "D $n $sb $c $σ $(bar_name(y)) $τ")
            end
        end
        push!(groups, (section = "D", n = n, atoms = sort!(a), bar = sort!(b)))
    end
    return groups
end

# Returns the value of the key empreinte_germe of the header: computed from the germ (:compute), given (a GermFingerprint or a string), or omitted (nothing)
_fingerprint_string(G::AbstractGerm, f::Symbol) =
    f === :compute ? (applicable(_simple_indices, G) ? sprint(show, fingerprint(G)) : "non calculée (germe paresseux)") :
    throw(ArgumentError("write_snapshot: germ_fingerprint = :$f, expected :compute, nothing, a GermFingerprint or a string"))
_fingerprint_string(G::AbstractGerm, ::Nothing) = "non calculée"  # COV_EXCL_LINE (constant, folded into its caller)
_fingerprint_string(G::AbstractGerm, f::GermFingerprint) = sprint(show, f)
_fingerprint_string(G::AbstractGerm, f::AbstractString) = String(f)

# Returns the lines of the header, as pairs key => value
function _snapshot_header(T::CellTree, case::AbstractString, extra, groups, germ_fingerprint)
    G = T.germ
    header = Pair{String, String}["format" => "cliche-gauss 1"]
    isempty(case) || push!(header, "cas" => String(case))
    push!(header, "ordre" => sprint(show, T.ordering))
    push!(header, "cote" => "ppcm à droite ; terme coef·σ·y·τ, σ à gauche, τ à droite ; d_n : C_{n+1} -> C_n")
    push!(header, "n_atomes" => string(natoms(G)))
    push!(header, "empreinte_germe" => _fingerprint_string(G, germ_fingerprint))
    for (k, v) ∈ extra
        key, value = String(k), String(v)
        (any(c -> c == '\n' || c == '\r', key * value) || occursin(':', key)) &&
            throw(ArgumentError("write_snapshot: invalid header line $key: $value"))
        push!(header, key => value)
    end
    push!(header, "garside_homology" => string(pkgversion(@__MODULE__)))
    push!(header, "julia" => string(VERSION))
    push!(header, "date" => Libc.strftime("%Y-%m-%dT%H:%M:%S", time()))
    push!(header, "cellules" => string(sum(length(g.atoms) for g ∈ groups if g.section == "C")))
    push!(header, "termes" => string(sum((length(g.atoms) for g ∈ groups if g.section == "D"); init = 0)))
    return header
end

# Returns the SHA-256 hash of the lines, each followed by a newline
function _sha_lines(lines::Vector{String})
    ctx = SHA.SHA256_CTX()
    for l ∈ lines
        SHA.update!(ctx, codeunits(l))
        SHA.update!(ctx, UInt8[0x0a])
    end
    return bytes2hex(SHA.digest!(ctx))
end

"""
    write_snapshot(path::AbstractString, P::LCMResolution; case::AbstractString = "",
                   extra = Pair{String, String}[], fingerprints::Bool = true,
                   germ_fingerprint = :compute)

Writes the lcm resolution `P` (see [`lcm_resolution`](@ref)) as a snapshot of format version 1, compressed by gzip, in the file `path`, which must end with `.txt.gz`, and returns `path`. The snapshot contains the header, then the lines of the generating cells by increasing degree, and those of the differential by increasing `n`, sorted by bytes within each group (see the file `test/data/reference/FORMAT.md` of the repository). If `fingerprints = true`, the fingerprints are also written in a file with the same name and the extension `.sha.csv` (FORMAT.md, section 5).

The header gives, in this order (FORMAT.md, section 7):
- the format, `case` (if not empty), the lcm ordering, the convention of sides, the number of atoms and the fingerprint of the germ (see [`fingerprint`](@ref));
- the pairs `key => value` of `extra`, for the information that only the caller knows, such as a label, the construction, the machine or the commits;
- the versions of GarsideHomology and Julia, the date, and the numbers of generating cells and of terms.

The header is not taken into account in the fingerprints.

The computation of the fingerprint of the germ can take most of the time of the writing for a large tabulated germ, such as the germ of ``B⁺(A₈)``, whose 362 880 simples are tabulated. The keyword argument `germ_fingerprint` can give this fingerprint already computed (a `GermFingerprint` or a string), for example once for the snapshots of several lcm orderings of the same germ, or `nothing` to omit it. By default (`:compute`), the fingerprint is computed if the simples of the germ are all indexed, and omitted for a lazy germ.

An `ArgumentError` is thrown if the complex is not an lcm resolution, if `path` does not end with `.txt.gz`, if a key or a value of `extra` contains a newline or a key contains `:`, or if `germ_fingerprint` is an invalid symbol.
"""
function write_snapshot(path::AbstractString, R::LCMResolution; case::AbstractString = "",
                        extra = Pair{String, String}[], fingerprints::Bool = true,
                        germ_fingerprint = :compute)
    endswith(path, ".txt.gz") || throw(ArgumentError("write_snapshot: the path $path does not end with .txt.gz"))
    T = cell_tree(R)
    groups = _snapshot_groups(R, T)
    header = _snapshot_header(T, case, extra, groups, germ_fingerprint)
    stream = GzipCompressorStream(open(path, "w"))
    try
        for (k, v) ∈ header
            write(stream, "# ", k, ": ", v, "\n")
        end
        for g ∈ groups, l ∈ g.atoms
            write(stream, l, "\n")
        end
    finally
        close(stream)
    end
    fingerprints && _write_fingerprints(string(chop(path; tail = length(".txt.gz")), ".sha.csv"), path, groups)
    return path
end

write_snapshot(path::AbstractString, C::AbstractChainComplex; kwargs...) =
    throw(ArgumentError("write_snapshot: the complex is not an lcm resolution (see lcm_resolution)"))

# Writes the fingerprints of the groups of lines in the file csv, with the hash of the compressed file gz, and returns csv
function _write_fingerprints(csv::AbstractString, gz::AbstractString, groups)
    rows = [(g.section, string(g.n), length(g.atoms), _sha_lines(g.atoms), _sha_lines(g.bar)) for g ∈ groups]
    total_atoms = bytes2hex(SHA.sha256(join((r[4] for r ∈ rows), "\n")))
    total_bar = bytes2hex(SHA.sha256(join((r[5] for r ∈ rows), "\n")))
    file_sha = open(io -> bytes2hex(SHA.sha256(io)), gz)
    open(csv, "w") do io
        println(io, "section,n,lignes,sha256_atomes,sha256_barre")
        for r ∈ rows
            println(io, join(r, ','))
        end
        println(io, "total,,", sum(r[3] for r ∈ rows), ',', total_atoms, ',', total_bar)
        println(io, "fichier,,", filesize(gz), ',', file_sha, ',')
    end
    return csv
end
