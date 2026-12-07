# Comparing lcm orderings

```@meta
CurrentModule = GarsideHomology
```

The main parameter in the construction of the lcm resolution is the family of local orderings of atoms at each simple. In the package, this is encoded by the type [`LCMOrdering`](@ref), with two predefined values:
- [`TrivialPreorder`](@ref), giving the Dehornoy–Lafont resolution;
- [`ComplementDeglex`](@ref), the default, giving the reduced lcm resolution.

This page shows the main difference between these two orderings, and gives examples in the case of the dual braid monoid ``B^*(B₃)``, where the two resolutions differ. The numbers and the trees below are computed by the package when this site is built.

## The general situation

Consider a situation with three atoms ``α``, ``β`` and ``γ``, with ``α > β > γ`` for the order used at the simple ``1`` to compare all atoms. We focus on the generating cells of the form ``α|…`` to illustrate the potential differences between the two resolutions.

Both resolutions contain a generating cell in degree ``1``, corresponding to the atom ``α``.

In degrees ``2`` and ``3``, the situation depends on the respective values of the lcms ``α ∨ β`` and ``α ∨ γ``: both resolutions have the same numbers of generating cells ``α|…`` (but not always the same cells, see the example of the atom `4` in the resolution of ``B^*(B₃)`` below), except when ``α ∨ β`` is a strict left divisor of ``α ∨ γ``. In that case, we denote by ``x``, ``y`` and ``z`` the right complements defined by ``αx = α ∨ β``, ``αy = α ∨ γ``, and ``xz = y``.

In the Dehornoy–Lafont resolution, both ``β`` and ``γ`` satisfy the required conditions to give a generating ``2``-cell: ``β`` (resp. ``γ``) is strictly smaller than ``α``, it does not divide ``α``, it divides ``α ∨ β`` (resp. ``α ∨ γ``), and it is the smallest atom that satisfies these three conditions. Thus, the resolution contains the two generating ``2``-cells ``α|x`` and ``α|y``. Then, ``γ`` satisfies the required conditions to give a generating ``3``-cell ``α|x|z``.

However, we have ``xz = y`` so that, in the complex, the generating ``2``-cell ``α|y`` appears with a coefficient ``±1`` in the boundary of the generating ``3``-cell ``α|x|z``: these two generating cells can be eliminated without changing the homotopy type of the complex.

The local ordering used for the reduced lcm resolution eliminates such a pair of cells directly at the construction. Indeed, at the simple ``α``, the atoms``β`` and ``γ`` are first compared by considering the deglex order on the complements ``x`` and ``y``: because ``αx`` divides ``αy``, we deduce that ``x`` is strictly smaller than ``y`` for the deglex order, and thus ``β <_α γ`` (while we had ``β >₁ γ``). As a consequence, only ``β`` satisfies the required conditions to create a generating ``2``-cell, so that the resolution contains ``α|x`` but not ``α|y``. Moreover, there is no generating ``3``-cell ``α|x|z``, because ``γ ≮_α β`` and, thus, ``γ`` does not satisfy the conditions to create a generating ``3``-cell.

## A concrete example: ``B^*(B₃)``

One of the smallest examples on which the two resolutions differ is ``B^*(B₃)``. The following computation gives the number of generating cells in every degree for both:

```@example orderings
using GarsideHomology, Chevie

G = dual_germ(coxgroup(:B, 3))
P_DL = lcm_resolution(G, LCMOrdering(TrivialPreorder()))    # Dehornoy–Lafont, atom order 1:9
P_Red = lcm_resolution(G)                                   # ComplementDeglex
[ncells(P_DL, n) for n in 0:3], [ncells(P_Red, n) for n in 0:3]
```

Thus, the reduced lcm resolution `P_Red` has one fewer generating ``2``-cell and one fewer generating ``3``-cell than the Dehornoy–Lafont resolution `P_DL`, corresponding precisely to the situation presented above.

The function below prints the generating cells `x|…` constructed from a given one `x`, with the atom inducing each generating cell.

```@example orderings
function print_subtree(T, x, depth = 0)
    atom = x == 1 ? "" : "   (atom $(G(GarsideHomology.cell_atom(T, x))))"
    println("  "^depth, GarsideHomology.Cell(T, Int32(x)), atom)
    for c in GarsideHomology.cell_children(T, x)
        print_subtree(T, c, depth + 1)
    end
end

# The subtree of the generating cells starting at a generating 1-cell α (an atom), for both orderings
function compare_subtrees(α)
    for (name, P) in (("TrivialPreorder", P_DL), ("ComplementDeglex", P_Red))
        T = GarsideHomology.cell_tree(P)
        x = only(x for x in GarsideHomology.cell_range(T, 1) if GarsideHomology.bar_form(T, x) == [α])
        println(name, ":")
        print_subtree(T, x, 1)
    end
end
nothing # hide
```

The generating cells `9|…` come from the atoms `1`, `2` and `3`, whose respective lcms with `9` are `9·48`, `9·8` and `9·4`:

```@example orderings
compare_subtrees(9)
```

- `TrivialPreorder` keeps the order of the root to compare atoms at the simple `9`: the atom `1` is the smallest one and is thus kept, yielding the generating cell `9|48`. At the generating cell `9|4`, produced by the atom `3`, the atom `1` satisfies the required conditions to create the generating cell `9|4|8`.

- `ComplementDeglex` sorts the atoms at the simple `9` using the deglex order on the right complements of their lcms with `9`: the smallest one is the atom `3` (complement `4`), then the atom `2` (complement `8`), and finally the atom `1` (complement `48`). Thus we have `3 <₉ 1` and `3` divides `9 ∨ 1`, so that `1` does not satisfy the conditions to create generating cells, and neither `9|48` nor `9|4|8` appears in the resolution.

Apart from this situation, the two orderings can also give different sequences of atoms yielding different generating cells. For example, at the simple `4`, the two orderings give the same number of generating cells `4|…`, but the atoms `1` and `3` are ordered differently, leading to different generating cells:

```@example orderings
compare_subtrees(4)
```
