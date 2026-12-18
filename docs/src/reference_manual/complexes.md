# The Complexes submodule

```@meta
CurrentModule = GarsideHomology.Complexes
```

```@docs
Complexes
```

The exported names of `GarsideHomology.Complexes` are also exported by `GarsideHomology`. The following public names of `Complexes` are also public in `GarsideHomology`: `rank`, `basis`, `MonoidAlgebra`, `GradedBasis`, `BasedFreeModuleElement` and `Differential`. The other public names are called with the name of the submodule, as in `GarsideHomology.Complexes.AbstractChainComplex`. If Chevie is loaded, `basis` and `rank` can be written without qualification, since the extension adds methods to the corresponding functions of Chevie.

The function `homology` and the types and functions for `FinitelyGeneratedModule`s are described on the page [Homology of monoids](homology.md).

## Types and functions for monoids and monoid algebras

```@docs
AbstractMonoid
MonoidAlgebra
label_type
identity_label
```

## Types and functions for free modules

```@docs
AbstractModule
BasedFreeModule
BasedFreeModuleElement
basis
```

## Types and functions for labelled sparse matrices

```@docs
LabelledSparseMatrix
labels
extend_scalars
check_invariants
```

## Types and functions for chain complexes

```@docs
AbstractChainComplex
ChainComplex
GradedBasis
Differential
differential
is_square_zero
collapsible_pairs
```

## Display

```@docs
Notation
notation
set_notation!
```
