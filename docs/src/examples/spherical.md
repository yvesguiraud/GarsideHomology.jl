# Spherical Artin groups

```@meta
CurrentModule = GarsideHomology
```

Spherical Artin groups ``B(W)``, i.e. the braid groups of finite Coxeter groups ``W``, are Garside groups for (at least) two Garside submonoids: the classical braid monoid ``B⁺(W)`` and the dual braid monoid ``B^*(W)``. The lcm resolution and homology groups have been computed for both monoids for each irreducible finite Coxeter group ``W``, and it has been checked that the two families of homology groups so obtained do coincide.

Note that the Coxeter types ``H₃``, ``F₄``, ``H₄``, ``E₆``, ``E₇`` and ``E₈`` respectively correspond to the exceptional complex reflection groups ``G₂₃``, ``G₂₈``, ``G₃₀``, ``G₃₅``, ``G₃₆`` and ``G₃₇``: the results obtained with both points of view also coincide (see [Exceptional braid groups](exceptional.md)).

## Homology with coefficients in the trivial module ``ℤ``

```@eval
Main.ExamplesTables.spherical_homology("trivial")
```

```@eval
Main.ExamplesTables.spherical_dihedral("trivial")
```

## Homology with coefficients in the sign module ``ℤε``

```@eval
Main.ExamplesTables.spherical_homology("sign")
```

```@eval
Main.ExamplesTables.spherical_dihedral("sign")
```

## The lcm resolution of the classical monoid ``B⁺(W)``

The reduced lcm resolution of the classical braid monoid ``B⁺(W)`` is minimal, with ``\binom{n}{k}`` generating cells in degree ``k`` for ``W`` of rank ``n``: these are the same numbers as for the resolution of Squier and the complex of Salvetti. The following table gives these numbers, which the long tests of the package check.

```@eval
Main.ExamplesTables.spherical_classical_cells()
```

## The lcm resolution of the dual monoid ``B^*(W)``

The following table gives the numbers of cells of the reduced lcm resolution of the dual braid monoid ``B^*(W)``.

```@eval
Main.ExamplesTables.spherical_cells()
```

```@eval
Main.ExamplesTables.spherical_without_cells()
```
