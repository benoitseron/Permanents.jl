# Permanents.jl

> **This package is no longer maintained.** For matrix permanents, use
> [MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl):
>
> ```julia
> julia> ] add MatrixPermanents
> ```
>
> [BosonSampling.jl](https://github.com/benoitseron/BosonSampling.jl), the main user of
> this package, has moved to MatrixPermanents.jl.

Permanents.jl computes permanents of square matrices with Ryser's and Glynn's formulas,
tensor permanents for partially distinguishable bosons, and hafnians. The registered
version, v0.2.0, stays installable, so existing code keeps working.

## Known problems in v0.2.0

- **Integer inputs can give silently wrong results.** The accumulators are `Int` and
  overflow without an error. For example, `fast_glynn_perm(ones(Int, 20, 20))` returns
  about 8.2e12 instead of 20! ≈ 2.4e18.
- **`Rational` inputs** to `ryser` throw an `OverflowError`, even for 2 × 2 matrices.
- **`hafnian`** (including `loop = true`) is wrong for most matrix sizes. The trace
  formula was missing the sign (-1)^(n/2-|Z|) and the division by the multiplicity
  factorials (Björklund, Gupt & Quesada 2019,
  [doi:10.1145/3325111](https://doi.org/10.1145/3325111)).

These are fixed in the replacements below.

## Where things went

| Permanents.jl | Replacement |
| --- | --- |
| `naive`, `ryser`, `fast_glynn_perm` | `MatrixPermanents.permanent(A)`, which also handles rectangular matrices and integer, rational and big-number inputs exactly, with overflow detection. The algorithm can be chosen with `method` (for example `method = :ryser` or `:glynn`). |
| `naive_tensor`, `ryser_tensor` | `BosonSampling.naive_tensor`, `BosonSampling.ryser_tensor` |
| `hafnian` | `BosonSampling.hafnian` (corrected) |
| `glynn`, `glynn_precision` (randomised estimators), `multi_dim_ryser`, `positive_entry`, `incomplete_rank` | No direct replacement; v0.2.0 remains available. |

## Authors

Benoît Seron and Antoine Restivo. MIT licence.
