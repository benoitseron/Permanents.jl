# Permanents

> **This package is no longer maintained.** For new code, use
> [MatrixPermanents.jl](https://github.com/randsley/MatrixPermanents.jl), which is
> registered in the General registry:
>
> ```julia
> using Pkg
> Pkg.add("MatrixPermanents")
> ```

Permanents.jl provides functions to compute matrix permanents. Its original author,
Benoit Seron, no longer maintains it, and has agreed that users should be pointed to
MatrixPermanents.jl (see [#27](https://github.com/benoitseron/Permanents.jl/issues/27)).

MatrixPermanents.jl covers the same ground and adds:

- exact results for integer, rational and Gaussian-integer matrices, with overflow
  detection, so a wrong value is never returned silently;
- rectangular matrices;
- multithreading, and optional GPU support;
- structure-aware methods for sparse, banded and repeated-row/column matrices.

See the [MatrixPermanents.jl documentation](https://randsley.github.io/MatrixPermanents.jl/stable/)
for details. [BosonSampling.jl](https://github.com/benoitseron/BosonSampling.jl), which
depends on Permanents.jl, will move to MatrixPermanents.jl.
