Katana.jl Change Log
====================

### v0.2.0 (unreleased)
- Require Julia 1.10 or newer and replace `REQUIRE` with `Project.toml`.
- Replace MathProgBase and JuMP 0.17 with MathOptInterface and JuMP 1.
- Use HiGHS and Ipopt in the test suite and remove GLPK.
- Report quadratic models as unbounded when a feasible improving ray is certified ([#13](https://github.com/lanl-ansi/Katana.jl/issues/13)).
- Add opt-in cut pruning (`max_cut_age`) and active-cut counts (`numactivecuts`).
- Switch to Julia's `Logging` standard library with model statistics and a progress table.
- Silence the LP solver by default; use `lp_silent=false` to allow its output.
- Add regression tests for solver statuses, logging, and cut pruning.
- Update the documentation and replace Travis CI with GitHub Actions.
