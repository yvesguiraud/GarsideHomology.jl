##################################################
# Tensor products and homology with coefficients #
##################################################

# Tensor products of the complexes over a monoid algebra by modules of coefficients, on one side or on both, and homology with coefficients

# The coefficients are modules of coefficients or rings, a ring standing for its trivial module, as in homology(P, ℤ) and ℤ ⊗ P ⊗ ℤ
const _Coefficients = Union{AbstractMonoidModule, AbstractAlgebra.Ring}

# Returns the module of coefficients given by M (the trivial module for a ring)
_module(M::AbstractMonoidModule) = M
_module(A::AbstractAlgebra.Ring) = TrivialModule(A)

"""
    GarsideHomology.tensor_product(N, C::AbstractChainComplex)
    GarsideHomology.tensor_product(C::AbstractChainComplex, M)
    GarsideHomology.tensor_product(N, C::AbstractChainComplex, M)
    N ⊗ C,  C ⊗ M                  (with `using GarsideHomology: ⊗`, or with Chevie loaded)

Returns the tensor product over the monoid algebra of the complex `C` of free modules over a [`MonoidAlgebra`](@ref) by a module of coefficients `N` on the left (as a right module), by a module of coefficients `M` on the right (as a left module), or by both. The arguments `N` and `M` are [`AbstractMonoidModule`](@ref)s over the ring of the coefficients of `C` (``ℤ`` for now), or rings (of type `AbstractAlgebra.Ring`), a ring standing for its trivial module, so that `ℤ ⊗ C ⊗ ℤ` is `TrivialModule() ⊗ C ⊗ TrivialModule()`, that is, [`extend_scalars`](@ref)`(C)`.

The result depends on the sides of `C`, as follows:
- if `C` is a complex of bimodules, such as an lcm resolution, then `N ⊗ C` is the complex of free right modules in which each term ``c·σ[y]τ`` becomes ``χ_N(σ)c·[y]τ`` (with the labels of ``τ`` and the side `:right`), and `C ⊗ M` is the complex of free left modules in which each term becomes ``χ_M(τ)c·σ[y]`` (with the labels of ``σ`` and the side `:left`); in each column, the terms with the same row and label are summed; `tensor_product(N, C, M)`, or `(N ⊗ C) ⊗ M`, is the complex over the ring whose terms are ``χ_N(σ)χ_M(τ)c·[y]``;
- if `C` is a complex of right modules, such as `N ⊗ P`, then `C ⊗ M` is a complex of modules over the base ring; if `C` is a complex of left modules, then `N ⊗ C` is a complex of modules over the base ring.

An `ArgumentError` is thrown if a side that is already tensored is tensored again, if `C` is not a complex over a monoid algebra, or if a module is not of rank one over the ring of the coefficients of `C` (which must be ``ℤ`` for now).

The resulting complexes share the bases of `C`, whose elements are still the generating cells for a resolution. For a resolution `P`, `homology(P, M)` is the homology of `TrivialModule() ⊗ P ⊗ M`, that is, the homology of the monoid with coefficients in `M` (see [`homology`](@ref)).

The name `tensor_product` is exported by Hecke and Oscar, and the name `⊗` by Hecke, Oscar and Chevie (the `⊗` of FinitePosets), so that neither is exported by GarsideHomology. If Chevie is loaded, the extension adds the same methods to the `⊗` of Chevie for the complexes of GarsideHomology, so that `ℤ ⊗ P ⊗ ℤ` works without importing the `⊗` of GarsideHomology.
"""
function tensor_product end

"""
    ⊗(N, C::AbstractChainComplex)
    ⊗(C::AbstractChainComplex, M)

Returns the tensor products `GarsideHomology.tensor_product(N, C)` and `GarsideHomology.tensor_product(C, M)`, where `N` and `M` are modules of coefficients or rings, standing for their trivial modules. The name is public but not exported: write `using GarsideHomology: ⊗`, which takes precedence over the exports of `⊗` by Hecke, Oscar and Chevie. If Chevie is loaded, the `⊗` of Chevie (that of FinitePosets) has the same methods for the complexes of GarsideHomology, and `ℤ ⊗ P ⊗ ℤ` works without the import.
"""
⊗(N::_Coefficients, C::AbstractChainComplex) = tensor_product(N, C)
⊗(C::AbstractChainComplex, M::_Coefficients) = tensor_product(C, M)

# Returns N ⊗ C
# The arguments are not reassigned (a module for a ring), so that the local names left and right keep a single type each
# The first line is counted only by some compiled instances in the coverage of Julia
function tensor_product(N::_Coefficients, C::AbstractChainComplex{<:MonoidAlgebra})  # COV_EXCL_LINE
    left = _module(N)
    A = base_ring(C)
    _check_coefficients(A, left)
    A.side === :right &&
        throw(ArgumentError("tensor_product: the left side of the complex is already tensored"))
    χ = _character(left, A.monoid)
    A.side === :left && return extend_scalars(C, χ)
    return _one_sided(C, :right, l -> (χ(l[1]), l[2]))
end

# Returns C ⊗ M
# The first line is counted only by some compiled instances in the coverage of Julia
function tensor_product(C::AbstractChainComplex{<:MonoidAlgebra}, M::_Coefficients)  # COV_EXCL_LINE
    right = _module(M)
    A = base_ring(C)
    _check_coefficients(A, right)
    A.side === :left &&
        throw(ArgumentError("tensor_product: the right side of the complex is already tensored"))
    χ = _character(right, A.monoid)
    A.side === :right && return extend_scalars(C, χ)
    return _one_sided(C, :left, l -> (χ(l[2]), l[1]))
end

# Returns N ⊗ C ⊗ M, in one pass for a complex of bimodules
function tensor_product(N::_Coefficients, C::AbstractChainComplex{<:MonoidAlgebra},
                        M::_Coefficients)
    left, right = _module(N), _module(M)
    A = base_ring(C)
    A.side === :both || return tensor_product(tensor_product(left, C), right)
    _check_coefficients(A, left)
    _check_coefficients(A, right)
    χN, χM = _character(left, A.monoid), _character(right, A.monoid)
    return extend_scalars(C, l -> χN(l[1]) * χM(l[2]))
end

# Throws an ArgumentError for a complex that is not over a monoid algebra
tensor_product(::_Coefficients, ::AbstractChainComplex) =
    throw(ArgumentError("tensor_product: the complex is not over a monoid algebra"))
tensor_product(::AbstractChainComplex, ::_Coefficients) =
    throw(ArgumentError("tensor_product: the complex is not over a monoid algebra"))
tensor_product(::_Coefficients, ::AbstractChainComplex, ::_Coefficients) =
    throw(ArgumentError("tensor_product: the complex is not over a monoid algebra"))

# Checks that the module M is of rank one over the ring of the coefficients of the monoid algebra A, which must be the ring of integers for now (throws an ArgumentError otherwise)
function _check_coefficients(A::MonoidAlgebra, M::AbstractMonoidModule)
    base_ring(M) isa AbstractAlgebra.Integers ||
        throw(ArgumentError("tensor_product: modules over the integers only are supported for now (not over $(base_ring(M)))"))
    base_ring(M) == base_ring(A) ||
        throw(ArgumentError("tensor_product: the module and the complex are over different rings ($(base_ring(M)) and $(base_ring(A)))"))
    rank(M) == 1 || throw(ArgumentError("tensor_product: modules of rank one only are supported for now"))
    return nothing
end

# Returns the complex of one-sided modules obtained from the complex of bimodules C by the function f, which sends a label (σ, τ) to the pair made of a weight and of the label kept (τ for side = :right and σ for side = :left)
function _one_sided(C::AbstractChainComplex{<:MonoidAlgebra}, side::Symbol, f)
    A = base_ring(C)
    B = MonoidAlgebra(base_ring(A), A.monoid, side)
    degrees = range(C)
    modules = [BasedFreeModule(B, basis(C[n])) for n ∈ degrees]
    maps = [_one_sided_matrix(differential(C, n), f) for n ∈ first(degrees):(last(degrees) - 1)]
    return ChainComplex(modules, maps; lo = first(degrees))
end

# Returns the matrix with one-sided labels obtained from d by the function f (see _one_sided), the weights being multiplied into the coefficients
function _one_sided_matrix(d::LabelledSparseMatrix{NTuple{2, Int32}, Tv}, f) where {Tv}
    rows, labs, vals = rowvals(d), labels(d), nonzeros(d)
    I, J, L, V = Int[], Int[], Int32[], Tv[]
    for j ∈ 1:size(d, 2), k ∈ nzrange(d, j)
        w, l = f(labs[k])
        iszero(w) && continue
        push!(I, rows[k]); push!(J, j); push!(L, l)
        push!(V, Complexes._checked_mul(convert(Tv, w), vals[k]))
    end
    return LabelledSparseMatrix(I, J, L, V, size(d)...)
end

"""
    homology(P::AbstractChainComplex{<:MonoidAlgebra}, M; kwargs...)
    homology(P::AbstractChainComplex{<:MonoidAlgebra}, M, n::Integer; kwargs...)

Returns the homology of the monoid with coefficients in the module `M`, computed from a resolution `P` of bimodules, such as an lcm resolution, in all degrees, or in the degree `n` only. It is the homology over the ring of `M` of the complex `TrivialModule() ⊗ P ⊗ M` (see [`tensor_product`](@ref)). Since the monoid is a Garside monoid, this is also the homology of its enveloping group with coefficients in `M` (see the page [Mathematical background](../user_guide/background.md) of the user guide).

The argument `M` is a module of coefficients (see [`AbstractMonoidModule`](@ref)), or a ring standing for its trivial module, so that `homology(P, ℤ)` is `homology(P, TrivialModule())`. For a complex `C` of right modules, such as `TrivialModule() ⊗ P`, the result is the homology of `C ⊗ M`; for a complex of left modules, an `ArgumentError` is thrown. The keyword arguments are passed to the solver, as for `homology(C)`.

Without coefficients, `homology(P)` throws an `ArgumentError`, since the homology of the resolution itself is not that of the monoid.
"""
Complexes.homology(C::AbstractChainComplex{<:MonoidAlgebra}, M::_Coefficients; kwargs...) =
    homology(_with_coefficients(C, _module(M)); kwargs...)

Complexes.homology(C::AbstractChainComplex{<:MonoidAlgebra}, M::_Coefficients, n::Integer; kwargs...) =
    homology(_with_coefficients(C, _module(M)), n; kwargs...)

"""
    homology(G::AbstractGerm, M = TrivialModule(); ordering::LCMOrdering = LCMOrdering(), kwargs...)
    homology(G::AbstractGerm, M, n::Integer; ordering::LCMOrdering = LCMOrdering(), kwargs...)
    homology(G::AbstractGerm, n::Integer; ordering::LCMOrdering = LCMOrdering(), kwargs...)

Returns the homology of the monoid corresponding to the germ `G` with coefficients in the module `M`, in all degrees, or in the degree `n` only. The module is trivial by default, and a ring stands for its trivial module, as in `homology(G, ℤ)`. Since the monoid is a Garside monoid, this is also the homology of its enveloping group.

The homology is computed from the lcm resolution for `ordering`, as `homology(lcm_resolution(G, ordering), M)`. The resolution is built at each call: to compute several homologies of the same monoid, build it once with [`lcm_resolution`](@ref). The other keyword arguments are passed to the solver, as for `homology(C)`.

If Chevie is loaded, the same forms apply to a `BraidMonoid` or a `DualBraidMonoid` of Chevie, through its germ (see [`germ`](@ref)): for instance, `homology(BraidMonoid(coxgroup(:A, 2)))` is the homology of the braid group on three strands.
"""
Complexes.homology(G::AbstractGerm, M::_Coefficients = TrivialModule();
                   ordering::LCMOrdering = LCMOrdering(), kwargs...) =
    homology(lcm_resolution(G, ordering), M; kwargs...)

Complexes.homology(G::AbstractGerm, M::_Coefficients, n::Integer;
                   ordering::LCMOrdering = LCMOrdering(), kwargs...) =
    homology(lcm_resolution(G, ordering), M, n; kwargs...)

Complexes.homology(G::AbstractGerm, n::Integer; ordering::LCMOrdering = LCMOrdering(), kwargs...) =
    homology(lcm_resolution(G, ordering), TrivialModule(), n; kwargs...)

# Returns the complex over the ring of M whose homology is that of C with coefficients in M, which is TrivialModule() ⊗ C ⊗ M for a complex of bimodules, and C ⊗ M for a complex of right modules (throws an ArgumentError for a complex of left modules)
function _with_coefficients(C::AbstractChainComplex{<:MonoidAlgebra}, M::AbstractMonoidModule)
    A = base_ring(C)
    A.side === :left &&
        throw(ArgumentError("homology: the complex is a complex of left modules (tensor its left side first, as in homology(ℤ ⊗ C))"))
    A.side === :right && return tensor_product(C, M)
    return tensor_product(TrivialModule(base_ring(M)), C, M)
end
