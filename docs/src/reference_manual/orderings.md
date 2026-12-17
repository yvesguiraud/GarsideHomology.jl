# LCM orderings

```@meta
CurrentModule = GarsideHomology
```

The construction of the lcm resolution depends on an ordering, given as a parameter. With the preorder `ComplementDeglex()`, the default, the result is the reduced lcm resolution. With `TrivialPreorder()`, it is the order resolution of Dehornoy and Lafont [DL03].

Exported names: `LCMOrdering`, `ComplementDeglex`, `TrivialPreorder`, `FunctionPreorder`. The other names are public only.

## Orderings

```@docs
LCMOrdering
```

## Preorders

```@docs
ComplementDeglex
TrivialPreorder
FunctionPreorder
```

## For developers

The following type and functions are used to define a new preorder.

```@docs
AbstractLCMPreorder
precedes
extends_divisibility
```
