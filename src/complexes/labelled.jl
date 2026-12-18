############################
# Labelled sparse matrices #
############################

# Sparse matrices over a monoid algebra, stored as integer matrices whose stored entries carry labels

"""
    LabelledSparseMatrix{L <: Union{Integer, NTuple{2, Integer}}, Tv}

The concrete type of the sparse matrices over a monoid algebra (see [`MonoidAlgebra`](@ref)).

A matrix ``D`` of size ``m × n`` is written ``D = \\sum_γ D_γ·γ``, where the ``D_γ`` are integer matrices and ``γ`` runs over the elements of the monoid. All the matrices ``D_γ`` are stored in a single CSC (Compressed Sparse Column) structure, in which each stored integer carries the corresponding element ``γ``, called its *label*. A label is the index of an element of the monoid (of type `Int32`), or the pair of the indices of the elements ``σ`` and ``τ`` for a bimodule (of type `NTuple{2, Int32}`), so that a term of a differential of bimodules reads ``c·σ[y]τ``.

The column `j` is the image of the `j`-th element of the basis of the source. Its stored entry of index `k` is the monomial `nzval[k]·label[k]` in the row `rowval[k]`, and the coefficient in the row `i` is the sum of the monomials of the column `j` in the row `i`.

The constructor from the CSC arrays checks the following invariants (see [`check_invariants`](@ref)):
1. `m` and `n` are nonnegative, and `m ≤ typemax(Int32)`;
1. `length(colptr) == n + 1`, `colptr[1] == 1`, `colptr` is nondecreasing, and `colptr[n + 1] - 1` is the common length of `rowval`, `label` and `nzval`;
1. `1 ≤ rowval[k] ≤ m` holds for every `k`;
1. in each column, the pairs `(rowval[k], label[k])` are strictly increasing, so that the storage is canonical: two equal matrices have equal arrays;
1. no stored coefficient is zero;
1. the labels are nonnegative, the label `0` (or `(0, 0)`) being the identity.

The possible constructors are the following:
- `LabelledSparseMatrix(I, J, L, V, m, n)`: the matrix of a list of monomials;
- `LabelledSparseMatrix(m, n, colptr, rowval, label, nzval; check = true)`: the matrix of the given CSC arrays (`check = false` skips verification of the invariants);
- `LabelledSparseMatrix{L, Tv}(m, n)`: the zero matrix of size ``m × n``.

The first two constructors are distinguished by their first argument, which is a vector of rows or a number of rows. The accessors are `size`, `nrows`, `ncols`, `nnz`, `nzrange`, `rowvals` and `nonzeros`, as for the sparse matrices of SparseArrays, together with [`labels`](@ref).
"""
struct LabelledSparseMatrix{L <: Union{Integer, NTuple{2, Integer}}, Tv}
    m::Int                  # the number of rows
    n::Int                  # the number of columns
    colptr::Vector{Int}     # the stored entries of the column j are those of indices colptr[j]:(colptr[j + 1] - 1)
    rowval::Vector{Int32}   # rowval[k]: row of the stored entry k
    label::Vector{L}        # label[k]: label of the stored entry k
    nzval::Vector{Tv}       # nzval[k]: integer coefficient of the stored entry k
    function LabelledSparseMatrix{L, Tv}(m::Integer, n::Integer, colptr::Vector{Int},
                                         rowval::Vector{Int32}, label::Vector{L},
                                         nzval::Vector{Tv}; check::Bool = true) where {L, Tv}
        d = new{L, Tv}(Int(m), Int(n), colptr, rowval, label, nzval)
        check && check_invariants(d)
        return d
    end
end

LabelledSparseMatrix(m::Integer, n::Integer, colptr::Vector{Int}, rowval::Vector{Int32},
                     label::Vector{L}, nzval::Vector{Tv}; check::Bool = true) where {L, Tv} =
    LabelledSparseMatrix{L, Tv}(m, n, colptr, rowval, label, nzval; check)

function LabelledSparseMatrix{L, Tv}(m::Integer, n::Integer) where {L, Tv}
    m >= 0 && n >= 0 || throw(ArgumentError("LabelledSparseMatrix: the size is negative ($m×$n)"))
    return LabelledSparseMatrix{L, Tv}(m, n, ones(Int, Int(n) + 1), Int32[], L[], Tv[])
end

# Tests whether the label l is valid, that is, nonnegative
_label_valid(l::Integer) = l >= 0
_label_valid(l::NTuple{2, Integer}) = l[1] >= 0 && l[2] >= 0

"""
    check_invariants(d::LabelledSparseMatrix)

Checks the invariants of `d` (see [`LabelledSparseMatrix`](@ref)) and returns `d` if they hold; otherwise, an `ArgumentError` naming the first violated invariant is thrown. The number of operations is linear in the length of the CSC arrays of `d`.
"""
function check_invariants(d::LabelledSparseMatrix)
    m, n = d.m, d.n
    m >= 0 && n >= 0 || throw(ArgumentError("LabelledSparseMatrix: the size is negative ($m×$n)"))
    m <= typemax(Int32) || throw(ArgumentError("LabelledSparseMatrix: there are too many rows ($m > typemax(Int32))"))
    length(d.colptr) == n + 1 ||
        throw(ArgumentError("LabelledSparseMatrix: colptr has a wrong length ($(length(d.colptr)) instead of $(n + 1))"))
    k = length(d.rowval)
    length(d.label) == k && length(d.nzval) == k ||
        throw(ArgumentError("LabelledSparseMatrix: rowval, label and nzval have different lengths ($k, $(length(d.label)), $(length(d.nzval)))"))
    d.colptr[1] == 1 || throw(ArgumentError("LabelledSparseMatrix: colptr does not begin with 1 (colptr[1] = $(d.colptr[1]))"))
    d.colptr[n + 1] == k + 1 ||
        throw(ArgumentError("LabelledSparseMatrix: colptr does not end with the number of stored entries plus one (colptr[end] = $(d.colptr[n + 1]) instead of $(k + 1))"))
    for j ∈ 1:n
        a, b = d.colptr[j], d.colptr[j + 1] - 1
        a <= b + 1 && b <= k || throw(ArgumentError("LabelledSparseMatrix: colptr is not nondecreasing (column $j)"))
        for p ∈ a:b
            r = d.rowval[p]
            1 <= r <= m || throw(ArgumentError("LabelledSparseMatrix: a row is out of range (row $r not in 1:$m, column $j, entry $p)"))
            _label_valid(d.label[p]) ||
                throw(ArgumentError("LabelledSparseMatrix: a label is negative (label $(d.label[p]), column $j, entry $p)"))
            iszero(d.nzval[p]) && throw(ArgumentError("LabelledSparseMatrix: a stored coefficient is zero (column $j, entry $p)"))
            if p > a
                r0 = d.rowval[p - 1]
                r0 < r || (r0 == r && isless(d.label[p - 1], d.label[p])) ||
                    throw(ArgumentError("LabelledSparseMatrix: the pairs (row, label) are not strictly increasing (column $j, entry $p)"))
            end
        end
    end
    return d
end

"""
    LabelledSparseMatrix(I::AbstractVector{<:Integer}, J::AbstractVector{<:Integer},
                         L::AbstractVector, V::AbstractVector, m::Integer, n::Integer)

Returns the [`LabelledSparseMatrix`](@ref) of size ``m × n`` whose monomials are `V[k]·L[k]` in the row `I[k]` and the column `J[k]`.

The arguments come in the order of those of `SparseArrays.sparse`, with the labels `L` before the values `V`. The monomials with the same row, column and label are summed (with checked arithmetic for machine integers), and the zero sums are removed. An `ArgumentError` is thrown if the four vectors have different lengths, if a row or a column is out of range, or if a label is negative.

The cost of the matrix construction is that of a counting sort on the columns, in ``O(k + n)`` operations for ``k`` monomials, followed by a sort inside each column.
"""
function LabelledSparseMatrix(I::AbstractVector{<:Integer}, J::AbstractVector{<:Integer},
                              L::AbstractVector{LT}, V::AbstractVector{Tv},
                              m::Integer, n::Integer) where {LT, Tv}
    k = length(I)
    length(J) == k && length(L) == k && length(V) == k ||
        throw(ArgumentError("LabelledSparseMatrix: I, J, L and V have different lengths ($k, $(length(J)), $(length(L)), $(length(V)))"))
    m >= 0 && n >= 0 || throw(ArgumentError("LabelledSparseMatrix: the size is negative ($m×$n)"))
    m <= typemax(Int32) || throw(ArgumentError("LabelledSparseMatrix: there are too many rows ($m > typemax(Int32))"))

    # 1. Counting sort of the monomials on the columns, without merging
    ptr = zeros(Int, n + 1)
    for p ∈ 1:k
        i, j = I[p], J[p]
        1 <= j <= n || throw(ArgumentError("LabelledSparseMatrix: a column is out of range (column $j not in 1:$n, monomial $p)"))
        1 <= i <= m || throw(ArgumentError("LabelledSparseMatrix: a row is out of range (row $i not in 1:$m, monomial $p)"))
        _label_valid(L[p]) || throw(ArgumentError("LabelledSparseMatrix: a label is negative (label $(L[p]), monomial $p)"))
        ptr[j + 1] += 1
    end
    ptr[1] = 1
    for j ∈ 1:n
        ptr[j + 1] += ptr[j]
    end
    rows = Vector{Int32}(undef, k)
    labs = Vector{LT}(undef, k)
    vals = Vector{Tv}(undef, k)
    next = ptr[1:n]
    for p ∈ 1:k
        j = J[p]
        q = next[j]
        next[j] = q + 1
        rows[q] = I[p]
        labs[q] = L[p]
        vals[q] = V[p]
    end

    # 2. Sort of each column by (row, label), sum of the monomials with the same row and label, and compaction in place
    colptr = Vector{Int}(undef, n + 1)
    colptr[1] = 1
    buf = Tuple{Int32, LT, Tv}[]
    w = 0
    for j ∈ 1:n
        empty!(buf)
        for p ∈ ptr[j]:(ptr[j + 1] - 1)
            push!(buf, (rows[p], labs[p], vals[p]))
        end
        sort!(buf; by = t -> (t[1], t[2]))
        q = 1
        while q <= length(buf)
            r, l, v = buf[q]
            q += 1
            while q <= length(buf) && buf[q][1] == r && buf[q][2] == l
                v = _checked_add(v, buf[q][3])
                q += 1
            end
            if !iszero(v)
                w += 1
                rows[w] = r
                labs[w] = l
                vals[w] = v
            end
        end
        colptr[j + 1] = w + 1
    end
    resize!(rows, w)
    resize!(labs, w)
    resize!(vals, w)
    return LabelledSparseMatrix{LT, Tv}(m, n, colptr, rows, labs, vals; check = false)
end

AbstractAlgebra.number_of_rows(d::LabelledSparseMatrix) = d.m
AbstractAlgebra.number_of_columns(d::LabelledSparseMatrix) = d.n
Base.size(d::LabelledSparseMatrix) = (d.m, d.n)
Base.size(d::LabelledSparseMatrix, i::Integer) = i == 1 ? d.m : i == 2 ? d.n : 1
SparseArrays.nnz(d::LabelledSparseMatrix) = length(d.nzval)
SparseArrays.nzrange(d::LabelledSparseMatrix, j::Integer) = d.colptr[j]:(d.colptr[j + 1] - 1)
SparseArrays.rowvals(d::LabelledSparseMatrix) = d.rowval
SparseArrays.nonzeros(d::LabelledSparseMatrix) = d.nzval

"""
    labels(d::LabelledSparseMatrix)

Returns the labels of the stored entries of `d`, in the order of the storage.
"""
labels(d::LabelledSparseMatrix) = d.label

Base.iszero(d::LabelledSparseMatrix) = isempty(d.nzval)

Base.:(==)(d::LabelledSparseMatrix, e::LabelledSparseMatrix) =
    d.m == e.m && d.n == e.n && d.colptr == e.colptr && d.rowval == e.rowval &&
    d.label == e.label && d.nzval == e.nzval
Base.hash(d::LabelledSparseMatrix, h::UInt) =
    hash(d.nzval, hash(d.label, hash(d.rowval, hash(d.colptr, hash((d.m, d.n), h)))))

function Base.show(io::IO, d::LabelledSparseMatrix{L, Tv}) where {L, Tv}
    k = nnz(d)
    print(io, d.m, "×", d.n, " LabelledSparseMatrix{", L, ", ", Tv, "} with ", k,
          k == 1 ? " stored entry" : " stored entries")
end

"""
    extend_scalars(d::LabelledSparseMatrix)
    extend_scalars(d::LabelledSparseMatrix, χ)

Returns the integer matrix obtained from `d` by extending the scalars along the character `χ` of the monoid ``M`` (or of ``M × M^{\\mathrm{op}}`` for a bimodule), which is the trivial character if omitted. Each monomial ``c·γ`` is sent to the integer ``χ(γ)c``, or to ``c`` for the trivial character, and the images of the monomials of a given row and column are summed, whatever their labels. The result is a `SparseMatrixCSC{Tv, Int}` without stored zeros, computed in one pass over the stored entries, with checked arithmetic for machine integers.

The character `χ` is any callable admitting a label as input and returning an integer; the label is the index of an element of the monoid, or the pair of the indices of ``σ`` and ``τ`` for a bimodule. For instance, the character ``(σ, τ) ↦ (-1)^{ℓ(τ)}`` of the sign module on the right (``ℤ_ε``) is given by `l -> (-1)^length(G, l[2])` for a germ `G`.

For an lcm resolution `P` computed by GarsideHomology, the same construction is done with modules of coefficients by `homology(P, X)` and `GarsideHomology.tensor_product`, where `X` is a module of coefficients.
"""
extend_scalars(d::LabelledSparseMatrix) = _extend_scalars(d, nothing)
extend_scalars(d::LabelledSparseMatrix, χ) = _extend_scalars(d, χ)

# Returns the image of the monomial v·l by the character χ (v for the trivial character, given as nothing)
_weight(::Nothing, l, v) = v
_weight(χ, l, v::Tv) where {Tv} = _checked_mul(convert(Tv, χ(l)), v)

# Returns the extension of scalars of d along the character χ (nothing for the trivial character)
# Computed in one pass over the stored entries, since in each column the monomials of a row are consecutive, sorted by label
function _extend_scalars(d::LabelledSparseMatrix{L, Tv}, χ) where {L, Tv}
    colptr = Vector{Int}(undef, d.n + 1)
    colptr[1] = 1
    rowval = Int[]
    nzval = Tv[]
    sizehint!(rowval, nnz(d))
    sizehint!(nzval, nnz(d))
    for j ∈ 1:d.n
        p, b = d.colptr[j], d.colptr[j + 1] - 1
        while p <= b
            r = d.rowval[p]
            acc = _weight(χ, d.label[p], d.nzval[p])
            p += 1
            while p <= b && d.rowval[p] == r
                acc = _checked_add(acc, _weight(χ, d.label[p], d.nzval[p]))
                p += 1
            end
            if !iszero(acc)
                push!(rowval, r)
                push!(nzval, acc)
            end
        end
        colptr[j + 1] = length(rowval) + 1
    end
    return SparseMatrixCSC{Tv, Int}(d.m, d.n, colptr, rowval, nzval)
end
