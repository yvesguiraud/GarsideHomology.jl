# Garside germs

```@meta
CurrentModule = GarsideHomology
```

A (Garside) germ contains the simples of a Garside monoid, numbered by integers, and operations on them. For simples ``σ`` and ``τ`` and an atom ``α``, the germ gives:
- the product ``στ``, when it is a simple;
- the right complement ``σ \backslash τ`` when ``σ ≼ τ``, that is, the simple ``ω`` such that ``σω = τ``;
- the right least common multiple (right lcm) ``σ ∨ α``.

In the package, germs are encoded by the abstract type [`AbstractGerm`](@ref), with two main concrete subtypes:
- *Tabulated germs* ([`TableGerm`](@ref)) number all simples and compute some operations on them, at construction, storing them in tables; this type of germs is used for monoids with few simples.
- *Lazy germs* ([`CoxeterGerm`](@ref)) number the simples as they are encountered, and compute the operations on demand (storing the lcms with the atoms); this type of germs is used for monoids with a large number of simples, but it is only implemented for the classical braid monoids of finite crystallographic Coxeter groups at the moment.

Exported names: `natoms`, `nsimples`, `simples`, `opposite`, `germ`, `dual_germ`. The other names are public only.

With Chevie loaded, `word` and `elements` can be written without qualification, since the extension adds methods to the corresponding functions of Chevie.

## Types for germs and their elements

```@docs
AbstractGerm
TableGerm
CoxeterGerm
GermElement
```

## Construction of germs

```@docs
germ
dual_germ
opposite
```

## Interface for germs

```@docs
natoms
nsimples
simples
elements
Base.one
Base.isone
atoms
```

# Operations and relations on simples

```@docs
product
ldiv
is_left_divisor
left_descents
lcm_atom
word
isless_lex
isless_deglex
```

## Technical functions on germs

```@docs
verify
count_multichains
GermFingerprint
fingerprint
germ_isomorphism
hurwitz_orbit
StaticBitSet
tabulate
nnumbered
```
