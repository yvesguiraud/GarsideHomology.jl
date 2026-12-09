# Germs

```@meta
CurrentModule = GarsideHomology
```

A germ contains the simples of a Garside monoid, numbered by integers, and operations on them. For simples ``σ`` and ``τ`` and an atom ``α``, the germ gives:
- the product ``στ``, when it is a simple;
- the right complement ``σ \backslash τ`` when ``σ ≼ τ``, that is, the simple ``ω`` such that ``σω = τ``;
- the right least common multiple (right lcm) ``σ ∨ α``.

In the package, germs are encoded by the abstract type [`AbstractGerm`](@ref), with two main concrete subtypes:
- *Tabulated germs* ([`TableGerm`](@ref)) compute all the simples and some operations on them at construction, and store them in tables; they are used for small monoids.
- *Lazy germs* ([`CoxeterGerm`](@ref)) compute the simples and their products on demand; they are used for larger monoids, but only implemented for the classical braid monoids of finite Coxeter groups at the moment.

Exported names: `natoms`, `nsimples`, `simples`, `opposite`, `germ`, `dual_germ`. The other names are public only.

With Chevie loaded, `word` and `elements` can be written without qualification, since the extension adds methods to the corresponding functions of Chevie.

## Interface of a germ

```@docs
AbstractGerm
natoms
nsimples
simples
elements
Base.one
Base.isone
atoms
product
ldiv
is_left_divisor
left_descents
lcm_atom
opposite
word
isless_lex
isless_deglex
```

## Elements of germs

```@docs
GermElement
```

## Construction of germs

```@docs
germ
dual_germ
TableGerm
CoxeterGerm
hurwitz_orbit
```

## Checks

```@docs
verify
count_multichains
GermFingerprint
fingerprint
germ_isomorphism
```

## For developers

```@docs
StaticBitSet
tabulate
nnumbered
```
