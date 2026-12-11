# Imprimitive complex braid groups

```@meta
CurrentModule = GarsideHomology
```

The imprimitive complex braid groups ``G(m, m, n)`` are Garside groups for their dual braid submonoids. The lcm resolution has been computed for ``3 ≤ n ≤ 8`` and some ``3 ≤ m ≤ 30``, when the complex reflection group has at most 32 767 roots (which leaves out ``G(29, 29, 7)``), and when the dual braid monoid has at most 25 080 simples (as many as ``B^*(E₈)``). With coefficients in ``ℤ``, the computed homology groups ``H₀``, ``H₁`` and ``H₂`` agree with Theorem 6.4 of [CM14].

For ``3≤m≤8`` and ``2≤n≤8``, the dual germ of ``G(m, 1, n)`` is isomorphic to that of the Coxeter group ``Bₙ`` (found by [`germ_isomorphism`](@ref)). Thus, the braid groups of ``G(m, 1, n)`` and of ``Bₙ`` are isomorphic, by an isomorphism that sends braid reflections to braid reflections. The corresponding homology groups are given in the tables of the spherical Artin groups.

## Homology with coefficients in the trivial module ``ℤ``

```@eval
Main.ExamplesTables.imprimitive_homology("trivial")
```

## Homology with coefficients in the sign module ``ℤ_ε``

```@eval
Main.ExamplesTables.imprimitive_homology("sign")
```

## The lcm resolution of the dual monoid ``B^*(W)``

```@eval
Main.ExamplesTables.imprimitive_cells()
```
