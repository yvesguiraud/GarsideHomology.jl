# The tables of the pages Examples (docs/src/examples/), generated from the expected values
# of the tests, test/data/expected/*.toml, so that the pages and the tests share one source:
# a value added to these files appears on the pages at the next build. Included by
# docs/make.jl; the @eval blocks of the pages call these functions, which return Markdown.
# A copy in Python served to check the transformation of the data before delivery.
module ExamplesTables

import Markdown
import TOML

const DATA = joinpath(@__DIR__, "..", "test", "data", "expected")

# Subscript digits, for the names of the groups (G₃₄, A₁₂, I₂(5)) and the degrees (H₇).
subscript(s::AbstractString) = map(c -> isdigit(c) ? Char(0x2080 + (c - '0')) : c, s)

# The tables of a file, in the order of the file, which TOML.parsefile does not keep: the
# headers [G4], ["I2(5)"] and ["G(3,3,3)"], without [source] and the arrays [[provenance]].
function ordered_tables(name)
    path = joinpath(DATA, name * ".toml")
    data = TOML.parsefile(path)
    entries = Pair{String, Dict{String, Any}}[]
    for line in eachline(path)
        m = match(r"^\[\s*\"?([^\"\[\]]+)\"?\s*\]\s*$", line)
        m === nothing && continue
        key = String(m.captures[1])
        key != "source" && get(data, key, nothing) isa AbstractDict && push!(entries, key => data[key])
    end
    return entries
end

# "G4" → "G₄", "I2(5)" → "I₂(5)", "G(3,3,3)" → "G(3, 3, 3)".
function display_name(key)
    m = match(r"^G\((\d+),(\d+),(\d+)\)$", key)
    m === nothing || return "G(" * join(m.captures, ", ") * ")"
    m = match(r"^([A-Z])(\d+)\((\d+)\)$", key)
    m === nothing || return m[1] * subscript(m[2]) * "(" * m[3] * ")"
    m = match(r"^([A-Z])(\d+)$", key)
    m === nothing || return m[1] * subscript(m[2])
    return key
end

homology_label(n) = "H" * subscript(string(n))

# A Markdown table, the rows completed by empty cells.
function table(header, rows)
    w = length(header)
    lines = ["| " * join(header, " | ") * " |", "|" * repeat("---|", w)]
    for r in rows
        push!(lines, "| " * join(vcat(r, fill("", w - length(r))), " | ") * " |")
    end
    return join(lines, "\n")
end

maxlength(entries, key) = maximum(length(e[key]) for (_, e) in entries)

# A group as stored in the files, in the form displayed by FinitelyGeneratedAbelianGroup,
# torsion first ("ℤ/2ℤ ⊕ ℤ²"), written with its free part first ("ℤ² ⊕ ℤ/2ℤ").
const FREE_SUMMAND = r"^ℤ[⁰¹²³⁴⁵⁶⁷⁸⁹]*$"

function free_first(s::AbstractString)
    summands = split(s, " ⊕ ")
    free = filter(t -> occursin(FREE_SUMMAND, t), summands)
    torsion = filter(t -> !occursin(FREE_SUMMAND, t), summands)
    return join(vcat(free, torsion), " ⊕ ")
end

# The rows `more`, already written, are added at the end of the table.
function homology_table(entries, key; columns = ["W"], extra = (k, e) -> String[], mark = (k, e) -> "",
                        more = Vector{String}[])
    d = maxlength(entries, key)
    header = vcat(columns, [homology_label(n) for n in 0:(d - 1)])
    rows = [vcat([display_name(k) * mark(k, e)], extra(k, e), free_first.(e[key])) for (k, e) in entries]
    return table(header, vcat(rows, more))
end

# The numbers of cells by degree of the reduced lcm resolution of the dual braid monoid; the
# rows `more`, already written, are added at the end of the table.
function cells_table(entries; more = Vector{String}[])
    d = maxlength(entries, "cells_minimal")
    header = vcat(["W"], string.(0:(d - 1)), ["total"])
    rows = [vcat([display_name(k)], string.(e["cells_minimal"]), fill("", d - length(e["cells_minimal"])),
                 [string(sum(e["cells_minimal"]))]) for (k, e) in entries]
    return table(header, vcat(rows, more))
end

# A collapsed block of Documenter, around a Markdown text.
details(title, body) =
    "!!! details \"" * title * "\"\n" * join([isempty(l) ? "" : "    " * l for l in split(body, '\n')], "\n")

# "A, B and C".
function enumeration(names)
    length(names) <= 1 && return join(names)
    return join(names[1:(end - 1)], ", ") * " and " * names[end]
end

# A set of integers as a condition on the variable `v`, three consecutive integers or more
# forming an interval: [3, 4, …, 28, 30] → "3 ≤ m ≤ 28 and m = 30", [29] → "m = 29".
function condition(v, values)
    s = sort(collect(values))
    parts = String[]
    singles = Int[]
    function push_singles!()
        isempty(singles) || push!(parts, "$v = " * join(singles, ", "))
        empty!(singles)
    end
    i = 1
    while i <= length(s)
        j = i
        while j < length(s) && s[j + 1] == s[j] + 1
            j += 1
        end
        if j >= i + 2
            push_singles!()
            push!(parts, "$(s[i]) ≤ $v ≤ $(s[j])")
        else
            append!(singles, s[i:j])
        end
        i = j + 1
    end
    push_singles!()
    return enumeration(parts)
end

# ------------------------------------------------------------------------------------
# Exceptional groups: the 26 well-generated ones, by increasing index (G₄ to G₃₇).

exceptional_index(k) = parse(Int, match(r"^G(\d+)$", k)[1])

exceptional() = sort!([k => e for (k, e) in ordered_tables("exceptional_braid_groups") if get(e, "well_generated", false)];
                      by = p -> exceptional_index(first(p)))

# The real type of W, or the representative of its isodiscriminantality class.
function exceptional_class(k, e)
    c = get(e, "real", get(e, "isodiscriminantal", ""))
    return [!isempty(c) && c != k ? display_name(c) : ""]
end

# The values with ℤε that the package does not compute for now (marked †).
const SIGN_NOT_COMPUTED = ("G37",)

exceptional_homology(key) =
    Markdown.parse(homology_table(exceptional(), key; columns = ["W", "Class"], extra = exceptional_class,
                                  mark = (k, e) -> key == "sign" && k in SIGN_NOT_COMPUTED ? " †" : ""))

exceptional_cells() = Markdown.parse(cells_table(exceptional()))

# Garnier, table 1: the Dehornoy–Lafont complexes of five groups, then the reduced resolution;
# the name of the group on the first of its three rows only.
function exceptional_dehornoy_lafont()
    entries = [k => e for (k, e) in exceptional() if haskey(e, "cells_mar17")]
    d = maxlength(entries, "cells_minimal")
    labels = ("cells_mar17" => "Dehornoy–Lafont, order of Marin",
              "cells_optimised" => "Dehornoy–Lafont, order of Garnier",
              "cells_minimal" => "Reduced lcm")
    rows = [vcat([i == 1 ? display_name(k) : "", label], string.(e[key]), fill("", d - length(e[key])),
                 [string(sum(e[key]))])
            for (k, e) in entries for (i, (key, label)) in enumerate(labels)]
    return Markdown.parse(table(vcat(["W", "complex"], string.(0:(d - 1)), ["total"]), rows))
end

# ------------------------------------------------------------------------------------
# Spherical Artin groups: the types A to H, then one generic row for the dihedral types I₂(p).

spherical(dihedral) = [k => e for (k, e) in ordered_tables("spherical_artin_groups") if startswith(k, "I2(") == dihedral]

# The values for I₂(p), valid for every p ≥ 3: the homology follows from the presentation
# complex of B(I₂(p)), and B*(I₂(p)) has p atoms, any two of which have Δ as lcm. The rows
# of the tables below write them with the letter p.
dihedral_trivial(p) = isodd(p) ? ["ℤ", "ℤ", "0"] : ["ℤ", "ℤ²", "ℤ"]
dihedral_sign(p) = ["ℤ/2ℤ", "ℤ/$(p)ℤ", "0"]
dihedral_cells(p) = [1, p, p - 1]

const DIHEDRAL_HOMOLOGY_ROWS = Dict("trivial" => [["I₂(p), p odd", "ℤ", "ℤ", "0"], ["I₂(p), p even", "ℤ", "ℤ²", "ℤ"]],
                                    "sign" => [["I₂(p)", "ℤ/2ℤ", "ℤ/pℤ", "0"]])

# The dihedral types of the files, with their p: the I₂(p), and A₂ and B₂ for p = 3 and 4.
function dihedral_entries()
    D = Dict(ordered_tables("spherical_artin_groups"))
    E = [parse(Int, match(r"^I2\((\d+)\)$", k)[1]) => e for (k, e) in spherical(true)]
    for (p, k) in ((3, "A2"), (4, "B2"))
        haskey(D, k) && push!(E, p => D[k])
    end
    return E
end

# The computed values of the files must agree with the generic rows: otherwise, an error
# stops the build of the site.
function check_dihedral()
    for (p, e) in dihedral_entries()
        e["trivial"] == dihedral_trivial(p) && e["sign"] == dihedral_sign(p) ||
            error("I₂($p): the homology of the files differs from the generic rows")
        haskey(e, "cells_minimal") && e["cells_minimal"] != dihedral_cells(p) &&
            error("I₂($p): the numbers of cells of the files differ from the generic row")
    end
    return nothing
end

function spherical_homology(key)
    check_dihedral()
    return Markdown.parse(homology_table(spherical(false), key; more = DIHEDRAL_HOMOLOGY_ROWS[key]))
end

function spherical_cells()
    check_dihedral()
    E = [k => e for (k, e) in spherical(false) if haskey(e, "cells_minimal")]
    d = maxlength(E, "cells_minimal")
    return Markdown.parse(cells_table(E; more = [vcat(["I₂(p)", "1", "p", "p − 1"], fill("", d - 3), ["2p"])]))
end

# The reduced lcm resolution of the classical braid monoid B⁺(W) is not recorded in the
# files: for W of rank n, it has binomial(n, k) cells in degree k, which the long tests
# check. One row for each rank of the types A to H (n + 1 homology groups for rank n).
function spherical_classical_cells()
    ranks = sort!(unique(length(e["trivial"]) - 1 for (_, e) in spherical(false)))
    d = maximum(ranks) + 1
    header = vcat(["Rank"], string.(0:(d - 1)), ["total"])
    rows = [vcat([string(n)], string.(binomial.(n, 0:n)), fill("", d - n - 1), [string(2^n)]) for n in ranks]
    return Markdown.parse(table(header, rows))
end

# ------------------------------------------------------------------------------------
# Imprimitive groups: the G(m, m, n), one block for each n in each section.

mpn(k) = Tuple(parse.(Int, match(r"^G\((\d+),(\d+),(\d+)\)$", k).captures))

imprimitive() = [k => e for (k, e) in ordered_tables("imprimitive_braid_groups")]

imprimitive(n) = [k => e for (k, e) in imprimitive() if haskey(e, "trivial") && mpn(k)[3] == n && mpn(k)[1] == mpn(k)[2]]

imprimitive_ranks() = sort!(unique(mpn(k)[3] for (k, e) in imprimitive() if haskey(e, "trivial")))

unknown(e) = all(==("?"), e["sign"])

imprimitive_title(n) = "G(m, m, $n) for " * condition("m", (mpn(k)[1] for (k, _) in imprimitive(n)))

# The block of the G(m, m, n) for the module `key` ("trivial" or "sign"); with ℤε, the
# values not computed yet are listed below the table.
function imprimitive_homology_block(n, key)
    E = imprimitive(n)
    key == "trivial" && return details(imprimitive_title(n), homology_table(E, key))
    known = [k => e for (k, e) in E if !unknown(e)]
    missing_m = [mpn(k)[1] for (k, e) in E if unknown(e)]
    parts = String[]
    isempty(known) || push!(parts, homology_table(known, key), "")
    isempty(missing_m) || push!(parts, "Not computed for " * condition("m", missing_m) * " yet.")
    return details(imprimitive_title(n), join(parts, "\n"))
end

imprimitive_homology(key) =
    Markdown.parse(join([imprimitive_homology_block(n, key) for n in imprimitive_ranks()], "\n\n"))

imprimitive_cells() =
    Markdown.parse(join([details(imprimitive_title(n), cells_table(imprimitive(n))) for n in imprimitive_ranks()], "\n\n"))

end
