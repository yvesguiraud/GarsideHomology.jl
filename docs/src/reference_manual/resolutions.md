# LCM resolutions

```@meta
CurrentModule = GarsideHomology
```

The page [LCM resolutions](../user_guide/resolutions.md) describes the construction of an lcm resolution of a germ of a Garside monoid, with an lcm ordering given as parameter. The generating cells of the resolution are described on the page [Generating cells](cells.md).

Exported names: `lcm_resolution`, `certify`. The other names are public only.

## Types for lcm resolutions

```@docs
LCMResolution
CellBasis
```

## Construction and interface for lcm resolutions

```@docs
lcm_resolution
cell_tree
```

## Certificates and snapshots

```@docs
ResolutionCertificate
certify
is_correct
is_minimal
is_linear
write_snapshot
```
