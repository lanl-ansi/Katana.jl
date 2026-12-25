# Katana.jl Documentation

Katana.jl is a JuMP/MathOptInterface solver for continuous convex nonlinear
programs. The [Extended Cutting-Plane (ECP)](https://doi.org/10.1137/0108053)
method combines an LP solver with a cutting-plane generator.

#### Example use

Katana can be used as a solver within a JuMP model. Consider the following non-linear program:

```julia
using Katana, JuMP, HiGHS

m = Model(() -> Katana.Optimizer(HiGHS.Optimizer))

# square-root cone constraint, non-linear constraint intersection example:
@variable(m, x, start=0.1)
@variable(m, y, start=0.1)
@variable(m, z)

@objective(m, Min, x+y)
@constraint(m, sqrt(x^2 + y^2) <= z-0.25)
@constraint(m, x^2 + y^2 <= -z + 1)

optimize!(m)
termination_status(m)
```

For details on solver parameters, see [`Katana.Optimizer`](@ref).

## Customising Katana for your use case

Katana's default separator generates cuts by linearizing violated nonlinear
constraints at the current LP solution. To use a different separation
strategy, pass a custom [`AbstractKatanaSeparator`](@ref) to
[`Katana.Optimizer`](@ref).

`obj_eps` can stop the solve when the LP objective stops changing. If this
happens before nonlinear feasibility, Katana returns `OTHER_LIMIT`, not `OPTIMAL`.

Consult the [User Manual](manual.md) for more.
