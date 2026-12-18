# Homology of monoids

```@meta
CurrentModule = GarsideHomology
```

This page lists the types and functions used to compute the homology of monoids: modules of coefficients and tensor products of complexes, the function `homology`, and the type of finitely generated graded modules used as output of `homology`. The types and functions for chain complexes are described on the page [The Complexes submodule](complexes.md).

Exported names: `TrivialModule`, `SignModule`, `ℤ`, `ℤε`, `ℤϵ`, `FinitelyGeneratedModule`, `FinitelyGeneratedAbelianGroup`, `FinitelyGeneratedGradedModule`, `FinitelyGeneratedGradedAbelianGroup`, `torsion` and `homology`. The other names are public only: `AbstractMonoidModule`, `tensor_product`, `⊗`, and `ZZ` (the ring of integers of AbstractAlgebra.jl, which is the same object as the exported `ℤ`).

Some of these names are also those of other packages:
- `ZZ` is not exported here, because Nemo, Hecke and Oscar export another object with this name (the ring of integers of Nemo.jl);
- with Hecke or Oscar loaded, `homology` and `differential` must be written `GarsideHomology.homology` and `GarsideHomology.differential`, since these packages also export functions with these names;
- with Chevie loaded, `⊗` can be written without qualification, since the extension adds methods to the `⊗` of Chevie.

## Types and functions for modules of coefficients

```@docs
AbstractMonoidModule
TrivialModule
ℤ
SignModule
ℤε
ℤϵ
```

## Tensor products of complexes

```@docs
tensor_product
⊗
```

## Finitely generated modules

```@docs
FinitelyGeneratedModule
FinitelyGeneratedAbelianGroup
FinitelyGeneratedGradedModule
FinitelyGeneratedGradedAbelianGroup
torsion
```

## The function `homology`

```@docs
homology
```
