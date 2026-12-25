export AbstractKatanaSeparator, KatanaFirstOrderSeparator
export initialize!, precompute!, gencut, isconstrsat

"""
Interface for nonlinear separation oracles used by Katana.
"""
abstract type AbstractKatanaSeparator end

"""
    initialize!(sep::AbstractKatanaSeparator, linear_model, num_var, num_constr, oracle)

Initialize a separator before generating cuts.

`linear_model` is the internal linear model of the `KatanaNonlinearModel`.

`num_var` is the number of solution variables, as passed by Katana. `num_constr` is the number of
constraints in the problem, as passed by Katana. See solver implementation for details.

`oracle` is an `MOI.AbstractNLPEvaluator` exposing nonlinear rows and their
first derivatives. Initialize its desired features in this method.
"""
function initialize! end

"""
    gencut(sep::AbstractKatanaSeparator, xstar, bounds, i)

Generate a cut given an LP solution `xstar` for constraint `i`. `bounds` is a 2-tuple of `(lb,ub)`. Since constraints are convex,
one of the tuple bounds will be finite, and defines the level set of the constraint function.
This method MUST be overridden for a subtype of `AbstractKatanaSeparator`. It is called by Katana as part of the solve routine.

Return a JuMP.AffExpr object.
"""
function gencut end

"""
    isconstrsat(sep::AbstractKatanaSeparator, i, lb, ub, f_tol)

Returns true if the ``i``th constraint is satisfied for the given bounds and tolerance.
This method MUST be overriden for a subtype of `AbstractKatanaSeparator` as querying evaluated constraints is
implementation-dependent.
"""
function isconstrsat end

"""
    precompute!(sep::AbstractKatanaSeparator, xstar)

Implement this method for a subtype of AbstractKatanaSeparator if your separator might only need to evaluate
certain information once for all constraints using a solution from the internal LP model.

`xstar` is the solution vector from the `KatanaNonlinearModel`'s LP model
"""
precompute!(sep::AbstractKatanaSeparator, xstar) = nothing

"""
An implementation of `AbstractKatanaSeparator` for any first-order cutting algorithm.
"""
mutable struct KatanaFirstOrderSeparator <: AbstractKatanaSeparator
    sp_cols :: Vector{Vector{Int}} # column indices in Jacobian by row
    sp_col_inds :: Vector{Vector{Int}} # original indices in sparse Jacobian vector

    linear_model :: JuMP.Model # JuMP LP model used by KatanaNonlinearModel
    oracle :: MOI.AbstractNLPEvaluator

    num_var :: Int
    num_constr :: Int

    # first-order derivative information:
    xstar :: Vector{Float64}
    g     :: Vector{Float64}
    jac   :: Vector{Float64} # jacobian sparse matrix

    algo # cutting-plane generator that takes: separator, point and constraint index and returns an AffExpr

    KatanaFirstOrderSeparator(algo) = (s = new(); s.algo = algo; s)
    KatanaFirstOrderSeparator() = KatanaFirstOrderSeparator(linear_oa_cut)
end

# Implements initialize! for KatanaFirstOrderSeparators. This initialises the oracle with necessary features
#  and processes the sparsity structure of the Jacobian to allow faster lookups of non-zero entries by row.
function initialize!(sep          :: KatanaFirstOrderSeparator,
                     linear_model :: JuMP.Model,
                     num_var      :: Int,
                     num_constr   :: Int,
                     oracle       :: MOI.AbstractNLPEvaluator)
    sep.linear_model = linear_model

    MOI.initialize(oracle, [:Jac])
    sep.oracle = oracle

    # map info of Jacobian J_g to allow faster lookups of nonzero entries by row:
    sparsity = MOI.jacobian_structure(oracle)
    sep.sp_cols = [Int[] for _ in 1:num_constr]
    sep.sp_col_inds = [Int[] for _ in 1:num_constr]
    for (ind, (i, j)) in enumerate(sparsity)
        push!(sep.sp_cols[i], j) # column j is nonzero in row i
        push!(sep.sp_col_inds[i], ind)
    end

    sep.g = zeros(num_constr)
    sep.jac = zeros(length(sparsity))

    sep.num_var = num_var
    sep.num_constr = num_constr
end

# Implements precompute! for KatanaFirstOrderSeparators. This evaluates every constraint at the point xstar and computes
#  and stores the sparse Jacobian at xstar
function precompute!(sep::KatanaFirstOrderSeparator, xstar)
    MOI.eval_constraint(sep.oracle, sep.g, xstar)
    MOI.eval_constraint_jacobian(sep.oracle, sep.jac, xstar)

    sep.xstar = xstar # ensure that the x* point matches the gradient information that is precomputed
end

gencut(sep::KatanaFirstOrderSeparator, xstar, bounds, i) = sep.algo(sep, xstar, bounds, i)

isconstrsat(sep::KatanaFirstOrderSeparator, i, lb, ub, f_tol) = (sep.g[i] >= lb - f_tol) && (sep.g[i] <= ub + f_tol)
