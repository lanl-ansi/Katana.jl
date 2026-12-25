# Katana.jl

Katana is a JuMP/MathOptInterface solver for continuous convex nonlinear
programs. It uses the [Extended Cutting-Plane (ECP)](https://doi.org/10.1137/0108053)
method, combining an LP solver with a cutting-plane generator.

Tests are configured in [GitHub Actions](.github/workflows/ci.yml).

## Installation
With Julia 1.10 or newer, run `julia --project -e 'using Pkg; Pkg.instantiate(); Pkg.test()'`
from this checkout. To use the checkout in another environment, run
`Pkg.develop(path="/path/to/Katana.jl")` and `Pkg.add(["JuMP", "HiGHS"])`
to install the modeling interface and LP backend used below.

```julia
using JuMP, Katana, HiGHS

model = Model(() -> Katana.Optimizer(HiGHS.Optimizer))
@variable(model, -2 <= x <= 2)
@variable(model, -2 <= y <= 2)
@objective(model, Min, -x - y)
@constraint(model, x^2 + y^2 <= 1)
optimize!(model)
```

Katana assumes convexity; it does not verify it. Nonlinear inequalities
must be one-sided, and functions with restricted domains may need a valid
primal start. An unbounded LP relaxation is not a proof of nonlinear
unboundedness. See the [manual](docs/src/manual.md) for details.

Build docs with `julia --project=docs -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'`
followed by `julia --project=docs docs/make.jl` from the repository root.


## License
This code is provided under a BSD license as part of the Polyhedral Approximation in Julia: Automatic Reformulations for InTeger Optimization (PAJARITO) project, LA-CC-15-088.
