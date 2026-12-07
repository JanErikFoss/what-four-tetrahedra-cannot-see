# What Four Tetrahedra Cannot See

This repository accompanies Jan Erik Sola Foss’s preprint *What Four Tetrahedra Cannot See: Hidden Coherence in a Quantum Four-Simplex*.

[Read the preprint (PDF)](what_four_tetrahedra_cannot_see.pdf)

`verify_simplex.jl` reproduces the exact marginal ranks in Table 3 and checks that the two basis coherences at spin 1 vanish when any one of the five tetrahedra is traced out. The script uses exact integer and rational arithmetic and requires only Julia’s standard library. It was verified with Julia 1.12.3.

```sh
julia verify_simplex.jl
```

Expected ranks, in order from one retained tetrahedron to all five:

| Triangle spin | Symmetry-sector dimension | Marginal ranks |
| --- | ---: | --- |
| 1/2 | 2 | 1, 3, 4, 4, 4 |
| 1 | 7 | 2, 10, 39, 45, 49 |

The script also prints `Both basis coherences vanish on tracing out each of the five tetrahedra.`

This supplement covers the exact marginal calculation. Reproducing the spin-foam estimates in Table 2 requires separate amplitude archives and analysis scripts.

GPT‑6.2 in OpenAI Codex developed the verifier as part of the research and manuscript work disclosed in the preprint.
