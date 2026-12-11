# Benchmarks

```@meta
CurrentModule = GarsideHomology
```

This page gives benchmarks on the construction of the reduced lcm resolution of seven Garside monoids: times to compute the germ, the generating cells, and the differential, and the peak memory of the whole Julia process. The values are compared with those of the preliminary implementation [Gauss.jl](https://plmlab.math.cnrs.fr/guiraud/gauss.jl).

The measurements were made in November 2026 on a workstation with an Intel Core Ultra 9 285 processor (24 threads, 128 GB of memory, Windows), with Julia 1.13.4 started with all threads (`--threads=auto`), Chevie 0.1.15 and the commit 169582c of the package.

The scripts used are in the folder `benchmark` of the repository, and the raw results are in `benchmark/results`.

## Benchmarks of the package

The protocol used is the following:
- each run is made in a fresh Julia session;
- a warm-up on a small monoid of the same type compiles the code first (the remaining compilation only concerns the germ);
- each time is the minimum of three runs, and each peak memory is the largest of the three (the three runs of a case differ by at most 5%);
- the construction of the reflection group by Chevie is not counted in the times, but it is in the peak memory.

The package builds the resolution in three steps, which are timed separately: construction of the germ, using [`germ`](@ref) for the classical braid monoid ``B⁺(E₈)`` (whose germ is lazy), or [`dual_germ`](@ref) for the dual braid monoids; computation of the generating cells; computation of the differential. All the dual braid monoids are built with the Coxeter element given by the product of the generators of the group in the order of Chevie.

The peak memory includes about 0.8 GiB for Julia, Chevie and the package.

| Monoid | Germ | Generating cells | Differential | Total time | Peak memory |
|---|---|---|---|---|---|
| B*(G₃₄) | 0.21 s | < 0.01 s | 0.023 s | 0.23 s | 0.86 GiB |
| B*(G₃₅) | 0.092 s | < 0.01 s | < 0.01 s | 0.10 s | 0.79 GiB |
| B*(G₃₆) | 0.032 s | < 0.01 s | 0.13 s | 0.17 s | 0.87 GiB |
| B*(G₃₇) | 0.41 s | 0.014 s | 3.25 s | 3.68 s | 1.75 GiB |
| B*(H₄) | 0.26 s | < 0.01 s | < 0.01 s | 0.26 s | 0.81 GiB |
| B*(D₈) | 0.12 s | < 0.01 s | 0.67 s | 0.79 s | 1.04 GiB |
| B⁺(E₈) | < 0.01 s | < 0.01 s | 1 min 14 s | 1 min 14 s | 9.13 GiB |

## Comparison with Gauss.jl

For Gauss.jl, the benchmark measures the two steps of the construction of the reduced lcm resolution with the variant `Gauss_a`: the computation of the generating cells (`lcm_gen_data`) and that of the differential (`filtered_lcm_differential`). The time given below is the sum of both steps. Despite a warm-up, compilation still takes a significant part of this time in the smallest cases: for example, 2.8 s of the 3.7 s for ``B^*(G₃₅)``.

To compare both implementations on an equal footing, here the package computes the germs from the braid monoids constructed by Chevie, so that both programs build exactly the same resolutions. This explains the differences with the previous section, where the germs are built from the reflection groups: for the four monoids ``B^*(Gₚ)`` considered here, Chevie does not number the atoms as `dual_germ` does, so that the resolutions have the same numbers of generating cells but different differentials. The construction of the monoid by Chevie is not counted in the time of either program (it takes 4 min 1 s for ``B^*(G₃₄)``), but it is in the peak memory of both.

The column Ratio gives the time of Gauss.jl divided by that of the package.

| Monoid | Time (Gauss.jl) | Time (package) | Ratio | Peak memory (Gauss.jl) | Peak memory (package) |
|---|---|---|---|---|---|
| B*(G₃₄) | 42 min 43 s | 0.17 s | 14900 | 2.12 GiB | 2.43 GiB |
| B*(G₃₅) | 3.70 s | 0.065 s | 57 | 0.83 GiB | 0.84 GiB |
| B*(G₃₆) | 22.5 s | 0.23 s | 98 | 1.79 GiB | 0.89 GiB |
| B*(G₃₇) | 7 min 11 s | 4.09 s | 105 | 24.3 GiB | 1.99 GiB |
| B*(H₄) | 1 min 55 s | 0.22 s | 523 | 0.88 GiB | 0.84 GiB |
| B*(D₈) | 7 min 47 s | 0.84 s | 556 | 3.75 GiB | 1.05 GiB |
| B⁺(E₈) | 19 min 20 s | 1 min 13 s | 15.9 | 41.7 GiB | 8.94 GiB |