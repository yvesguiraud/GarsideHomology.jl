# Spherical Artin groups

```@meta
CurrentModule = GarsideHomology
```

Spherical Artin groups ``B(W)``, i.e. the braid groups of finite Coxeter groups ``W``, are Garside groups for (at least) two Garside submonoids: the classical braid monoid ``B⁺(W)`` and the dual braid monoid ``B^*(W)``. The lcm resolution and homology groups have been computed for both monoids for each irreducible finite Coxeter group ``W``, and it has been checked that the two families of homology groups so obtained do coincide.

Note that the Coxeter types ``H₃``, ``F₄``, ``H₄``, ``E₆``, ``E₇`` and ``E₈`` respectively correspond to the exceptional complex reflection groups ``G₂₃``, ``G₂₈``, ``G₃₀``, ``G₃₅``, ``G₃₆`` and ``G₃₇``: the results obtained with both points of view also coincide (see [Exceptional complex braid groups](exceptional.md)).

The last rows of the tables give the values for the dihedral types ``I₂(p)``, for every ``p ≥ 3`` (note that ``I₂(3) = A₂``, ``I₂(4) = B₂`` and ``I₂(6) = G₂``). The homology groups follow from a direct computation on the presentation complex of ``B(I₂(p))``, and the numbers of cells from the fact that the dual braid monoid ``B^*(I₂(p))`` has ``p`` atoms, any two of which have ``Δ`` as lcm. The package has computed these values for ``3 ≤ p ≤ 30``, and the construction of this page checks that they agree with the generic rows.

## Homology with coefficients in the trivial module ``ℤ``

```@eval
Main.ExamplesTables.spherical_homology("trivial")
```

## Homology with coefficients in the sign module ``ℤ_ε``

```@eval
Main.ExamplesTables.spherical_homology("sign")
```

## The lcm resolution of the classical monoid ``B⁺(W)``

The reduced lcm resolution of the classical braid monoid ``B⁺(W)`` has exactly ``\binom{n}{k}`` generating cells in degree ``k``, for ``W`` of rank ``n``: these are the same numbers as those of the resolution of Squier [Squ94] and of the complex of Salvetti [Sal94]. The following table gives these numbers of cells, up to rank 12.

```@eval
Main.ExamplesTables.spherical_classical_cells()
```

## The lcm resolution of the dual monoid ``B^*(W)``

The following table gives the numbers of cells of the reduced lcm resolution of the dual braid monoid ``B^*(W)``. The lcm resolutions of the dual braid monoids of types ``A₁₀``, ``A₁₁``, ``A₁₂``, ``B₉``, ``B₁₀``, ``D₉`` and ``D₁₀`` were not computed: they lie beyond the range of the computations made so far (only for monoids with at most 25 080 simples, which is the number of simples of ``B^*(E₈)``); moreover, for ``A₁₂``, whose dual braid monoid has 742 900 simples, the package cannot build the germ yet (lazy germs are not available for dual braid monoids for the moment).

```@eval
Main.ExamplesTables.spherical_cells()
```