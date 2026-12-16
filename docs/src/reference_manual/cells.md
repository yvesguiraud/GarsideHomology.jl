# Generating cells

```@meta
CurrentModule = GarsideHomology
```

The generating cells of an lcm resolution are stored as the nodes of a tree, indexed by integers. A [`Cell`](@ref) contains such an index together with the tree.

Exported names: `Cell`, `ncells`, `cell_weight`, `cell_degree`, `atom_sequence`. The other names are public only.

## Generating cells

```@docs
Cell
cell_weight(::Cell)
cell_degree(::Cell)
atom_sequence(::Cell)
```

## Tree of the cells

```@docs
CellTree
ncells
```

## For developers

### Accessors of the tree

These functions read information on generating cells of the tree from their index.

```@docs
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

### Projection

The projection computes the boundaries of the generating cells. The names in this section are provisional.

```@docs
ChainTree
BimoduleTerm
LCMProjectionData
lcm_splitting
lcm_projection!
lcm_boundary
```
