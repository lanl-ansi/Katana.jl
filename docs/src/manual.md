# Katana User Manual

A more in-depth guide on customising, tweaking and extending Katana.

## Implementing Custom Separators

[`KatanaFirstOrderSeparator`](@ref) caches constraint values, the Jacobian, and
its sparsity pattern. The default cut is a first-order approximation of a
violated constraint at the current LP point.

To reuse those evaluations with a different cut generator, pass a callable
`algo(sep, point, bounds, i)` to `KatanaFirstOrderSeparator(algo)`. Here,
`bounds` holds the lower and upper bounds of constraint `i`. The callable
returns a `JuMP.AffExpr` for a valid cut. If you need different state or
evaluations, implement the [`AbstractKatanaSeparator`](@ref) interface instead.

## Cut pruning

Katana keeps all cuts by default (`max_cut_age=0`). To try a smaller LP
relaxation on a problem that generates many cuts, opt in with
`Katana.Optimizer(HiGHS.Optimizer; max_cut_age=50)`. Katana retires generated
cuts that stay safely slack for more than the chosen number of iterations.
Original constraints, variable bounds, and cuts used to initialize or bound the
relaxation are not retired. Pruning can reduce LP solve time, but it can also
increase the number of iterations.

After solving, `getKatanaModel(model)` gives access to [`numcuts`](@ref), the
cumulative count, and [`numactivecuts`](@ref), the count after subtracting cuts
that are still retired. Both counts include original affine constraints.

## Visualising linear cuts

`KatanaNonlinearModel` provides a method to retrieve every linear cut generated during the solve process, as well as incremental LP solution vectors. Enable this feature by including `:VisData` in the list of features passed to `KatanaSolver`. Retrieve this information by calling
[`getKatanaCuts`](@ref) and [`getKatanaSols`](@ref) respectively.

See the [visualization script](https://github.com/lanl-ansi/Katana.jl/blob/master/vis/vis.jl)
for a two-variable example. The script requires Plots.

## Model requirements

Write affine rows using `@constraint` so that Katana can copy them directly
to the LP. Katana supports one-sided smooth nonlinear rows, including
quadratic constraints, and both the current JuMP nonlinear syntax and legacy
`@NLconstraint` / `@NLobjective`. Use convex functions for upper bounds and
minimization, and concave functions for lower bounds and maximization. Katana
does not check curvature, and does not support integer variables or native
conic constraints.

For restricted-domain functions, specify variable bounds where practical and
use `start` values where the functions and their gradients are defined. If
Katana cannot cut an unbounded LP relaxation, it returns `OTHER_LIMIT`
unless it can prove unboundedness of the original model. For quadratic
objectives with affine or quadratic constraints, it can return
`DUAL_INFEASIBLE` if it verifies a feasible improving ray for that model.

## Logging

Progress is emitted with Julia's `Logging` standard library. `log_level`
sets how many iterations to aggregate between progress messages; `0`
disables progress. The console shows the model and solver settings before
the progress table. `New cuts` counts cuts from the listed iteration only.
`LP time` and `Non-LP time` are totals for the logging interval; the latter
includes nonlinear evaluation, cut generation, and other work outside the LP
solves. Use `JuMP.set_silent(model)` to suppress Katana's progress and warnings.
The LP backend is silent by default. Set `lp_silent=false` on `Katana.Optimizer`
to let the backend use its own logging settings independently of Katana.
