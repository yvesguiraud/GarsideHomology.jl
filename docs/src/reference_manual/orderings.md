# LCM orderings

```@meta
CurrentModule = GarsideHomology
```

The construction of the lcm resolution depends on an lcm ordering, built from a preorder given as a parameter to the function [`lcm_resolution`](@ref). The page [`LCM resolutions`](../user_guide/resolutions.md) describes how the lcm ordering is used in the construction.

The package proposes two prebuilt preorders:
- the preorder `ComplementDeglex()`, the default, giving the reduced lcm resolution;
- the preorder `TrivialPreorder()`, giving the order resolution of Dehornoy and Lafont [DL03].

Exported names: `LCMOrdering`, `ComplementDeglex`, `TrivialPreorder`, `FunctionPreorder`. The other names are public only.

## The type of lcm orderings

```@docs
LCMOrdering
```

## Types of preorders

```@docs
AbstractLCMPreorder
ComplementDeglex
TrivialPreorder
FunctionPreorder
```

## Functions about preorders

```@docs
precedes
extends_divisibility
```
