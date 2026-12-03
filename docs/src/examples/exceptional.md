# Exceptional complex braid groups

```@meta
CurrentModule = GarsideHomology
```

The 26 well-generated exceptional groups are Garside groups for their dual braid submonoids: the lcm resolution was computed for these monoids, and then the homology in both modules of coefficients (except for ``G₃₇``, see below). The values correspond to the already known ones [CM14, Mar17, Gar24] (there are three typos in the tables of [Gar24]: two of them are corrected in an [erratum](https://ogarnier.github.io/pub/erratum.pdf), and the value of ``H₇(B(G₃₆),  ℤ_ε)`` should be ``0`` and not ``ℤ``).

The eight other exceptional groups, ``G₇``, ``G₁₁``, ``G₁₂``, ``G₁₃``, ``G₁₅``, ``G₁₉``, ``G₂₂`` and ``G₃₁``, are not well-generated: they have no dual braid monoid, and the package cannot compute their homology for now. Nevertheless, their homology with coefficients in ``ℤ`` and ``ℤ_ε`` has already been computed, by other means [CM14, Mar17, Gar24].

In the following tables, the column *Class* gives, when it exists, the real type of the complex reflection group ``W``, or the representative of its isodiscriminantality class: braid groups of the same isodiscriminantality class are isomorphic, by an isomorphism that sends braid reflections to braid reflections, hence have the same homology.

## Homology with coefficients in the trivial module ``ℤ``

```@eval
Main.ExamplesTables.exceptional_homology("trivial")
```

## Homology with coefficients in the sign module ``ℤ_ε``

```@eval
Main.ExamplesTables.exceptional_homology("sign")
```

† The homology of ``G₃₇`` with coefficients in ``ℤ_ε`` cannot be computed by the package for now: the coefficients appearing in the matrices during the elimination outgrow the largest possible integer type (`Int128`). The values given here were obtained by handing to Magma the computation of the elementary divisors.

## The lcm resolution of the dual monoid ``B^*(W)``

```@eval
Main.ExamplesTables.exceptional_cells()
```

For five of these groups, Table 1 of [Gar24] gives the numbers of cells of the Dehornoy–Lafont resolution for two orders of the atoms: the order used by Marin in [Mar17], and a different order introduced by Garnier in [Gar24] to reduce the number of cells. The following table compares these values with the ones of the reduced lcm resolution.

```@eval
Main.ExamplesTables.exceptional_dehornoy_lafont()
```
