# Generating cells

```@meta
CurrentModule = GarsideHomology
```

The generating cells of an lcm resolution are the elements ``x₁|⋯|xₙ`` of the Garside complex of the monoid (i.e. sequences of simples whose product is a simple), where each ``xᵢ`` is nontrivial and satisfies some minimality conditions (for an lcm ordering) with respect to the previous entries (see [LCM resolutions](../user_guide/resolutions.md)).

In the package, each generating cell is an element of type [`Cell`](@ref), and all the generating cells of an lcm resolution are stored in a tree of type [`CellTree`](@ref): a node corresponds to a generating cell ``x₁|⋯|xₙ``, and the children of that node are all the generating cells of the form ``x₁|⋯|xₙ|x_{n+1}``.

Exported names: `Cell`, `cell_weight`, `cell_degree`, `atom_sequence`, `ncells`. The other names are public only.

## Types for generating cells and trees

```@docs
Cell
CellTree
```

## Interface for the generating cells

```@docs
cell_weight(::Cell)
cell_degree(::Cell)
atom_sequence(::Cell)
```

## Interface for the trees

```@docs
ncells
cell_range
cell_weight(::CellTree, ::Integer)
cell_degree(::CellTree, ::Integer)
cell_letter
cell_atom
bar_form
atom_sequence(::CellTree, ::Integer)
cell_children
admissible_atoms
```

## The projection from the Garside complex to the lcm resolution

The projection is used to compute the boundaries of the generating cells. The names in this section are provisional.

```@docs
ChainTree
BimoduleTerm
LCMProjectionData
lcm_splitting
lcm_projection!
lcm_boundary
```
