# Overview

```@meta
CurrentModule = GarsideHomology
```

The Examples section gathers the results obtained so far on the homology of spherical Artin groups and some complex braid groups:
- [Spherical Artin groups](spherical.md): the braid groups of the irreducible finite Coxeter groups, up to rank ``10`` or ``12`` depending on the type.
- [Exceptional complex braid groups](exceptional.md): the 26 well-generated exceptional groups.
- [Imprimitive complex braid groups](imprimitive.md): the groups ``G(m, m, n)`` and ``G(m, 1, n)``, for ``3 ≤ n ≤ 8`` and some ``3 ≤ m ≤ 30``.

For each group, we give its homology with coefficients in the trivial module (``ℤ``) and into the sign module (``ℤ_ε``), together with the number of cells of the reduced lcm resolution in every degree. The tables will be completed as computations progress (see below).

The page [Comparing lcm orderings](orderings.md) shows, on an example, the difference between the Dehornoy–Lafont resolution and the reduced lcm resolution.

## Experimental protocol

For each group, the package function [`lcm_resolution`](@ref) is used to obtain the reduced lcm resolution of a Garside submonoid: the classical braid monoid for spherical Artin groups, and the dual braid monoid for all cases. Then the resolution is tensored with the module of coefficients (``ℤ`` or ``ℤ_ε``). Finally, the function [`homology`](@ref) calls [SparseElementaryDivisors.jl](https://github.com/yvesguiraud/SparseElementaryDivisors.jl) to obtain the elementary divisors of the differentials, and deduces the homology groups.

The values are stored in the files `test/data/expected/*.toml` of the [repository](https://github.com/yvesguiraud/GarsideHomology.jl). The long tests of the package recompute them (using the environment variable `GARSIDE_HOMOLOGY_LONG_TESTS`). The tables of the pages are generated from these files at each build of the site.

## To be computed

For the following groups, the package is not yet able to compute the lcm resolution:
- the eight exceptional complex braid groups that are not well-generated: ``G₇``, ``G₁₁``, ``G₁₂``, ``G₁₃``, ``G₁₅``, ``G₁₉``, ``G₂₂``, and ``G₃₁``;
- the imprimitive group with too many roots for the current implementation: ``G(29, 29, 7)``.

For several groups, the lcm resolution and the homology with trivial coefficients can be computed, but not the homology with coefficients in the sign module. This is due to coefficients appearing in the matrices during elimination that outgrow the largest integer type used for now (`Int128`). The concerned groups are:
- the complex braid group of type ``G₃₇`` (its homology with coefficients in ``ℤ_ε`` was still computed, but using Magma);
- the following imprimitive complex braid groups:
  - ``G(29, 29, 6)``,
  - ``G(m, m, 7)`` for ``m ∈ {7, …, 28}`` and ``m = 30``,
  - ``G(m, m, 8)`` for ``m ∈ {3, …, 7}``.

Finally, an objective is to extend the possible coefficients to include the module of Laurent polynomials ``k[t, t⁻¹]``, where the braid reflections act by ``t``.
