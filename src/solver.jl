export Optimizer, KatanaSolver

const ScalarBounds = Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64},
                           MOI.EqualTo{Float64},MOI.Interval{Float64}}
const Affine = Union{MOI.VariableIndex,MOI.ScalarAffineFunction{Float64}}
const Nonlinear = Union{MOI.ScalarQuadraticFunction{Float64},MOI.ScalarNonlinearFunction}

mutable struct KatanaNonlinearModel
    status::MOI.TerminationStatusCode
    reason::String
    primal::Union{Nothing,Vector{Float64}}
    objective::Float64
    objective_bound::Float64
    iter::Int
    numcuts::Int
    retired_cuts::Int
    soltime::Float64
    num_var::Int
    linear_cuts::Vector{Tuple{JuMP.AffExpr,Float64,Float64}}
    lp_sols::Vector{Vector{Float64}}
end

KatanaNonlinearModel() = KatanaNonlinearModel(
    MOI.OPTIMIZE_NOT_CALLED, "", nothing, NaN, NaN, 0, 0, 0, 0.0, 0,
    Tuple{JuMP.AffExpr,Float64,Float64}[], Vector{Float64}[],
)

"""
    Optimizer(
        lp_solver;
        separator=KatanaFirstOrderSeparator(),
        features=Symbol[],
        f_tol=1e-6,
        log_level=10,
        iter_cap=10000,
        obj_eps=-1.0,
        cut_coef_rng=Inf,
        lp_silent=true,
        max_cut_age=0,
    )

Construct a continuous convex NLP optimizer using a JuMP-compatible LP
optimizer factory. `f_tol` is the absolute nonlinear feasibility tolerance.
`log_level` is the iteration interval for progress logs (0 disables them).
Set `lp_silent=false` to let the LP solver use its own logging settings,
independently of Katana's progress logs.
`iter_cap` limits the cut loop. A nonnegative `obj_eps` permits early termination
on relative LP objective stagnation, without claiming an optimal result.
`cut_coef_rng` is a legacy option and is ignored.
Set `max_cut_age` to a positive number of iterations to retire persistently
slack cuts. The default (`0`) keeps every cut. Original constraints and cuts
used to initialize or bound the relaxation are not retired.
Pass `features=[:VisData]` to retain cuts and LP points.
"""
mutable struct Optimizer <: MOI.AbstractOptimizer
    lp_solver::Any
    lp_silent::Bool
    separator::AbstractKatanaSeparator
    vis_data::Bool
    f_tol::Float64
    log_level::Int
    iter_cap::Int
    max_cut_age::Int
    obj_eps::Float64
    silent::Bool
    data::MOI.Utilities.UniversalFallback{MOI.Utilities.Model{Float64}}
    result::KatanaNonlinearModel
end

function Optimizer(
    lp_solver;
    separator=KatanaFirstOrderSeparator(),
    features=Symbol[],
    f_tol=1e-6,
    log_level=10,
    iter_cap=10000,
    obj_eps=-1.0,
    cut_coef_rng=Inf,
    lp_silent::Bool=true,
    max_cut_age::Int=0,
)
    all(==(:VisData), features) || throw(ArgumentError("Unknown Katana feature"))
    isfinite(f_tol) && f_tol > 0 || throw(ArgumentError("f_tol must be positive and finite"))
    iter_cap > 0 || throw(ArgumentError("iter_cap must be positive"))
    max_cut_age >= 0 || throw(ArgumentError("max_cut_age cannot be negative"))
    log_level >= 0 || throw(ArgumentError("log_level cannot be negative"))
    isfinite(obj_eps) || throw(ArgumentError("obj_eps must be finite"))
    isfinite(cut_coef_rng) && _warn_cut_coef_rng()
    return Optimizer(lp_solver, lp_silent, separator, :VisData in features, f_tol, log_level, iter_cap,
        max_cut_age, obj_eps, false, MOI.Utilities.UniversalFallback(MOI.Utilities.Model{Float64}()),
        KatanaNonlinearModel())
end

const KatanaSolver = Optimizer

MOI.supports_incremental_interface(::Optimizer) = false
MOI.is_empty(opt::Optimizer) = MOI.is_empty(opt.data)
function MOI.empty!(opt::Optimizer)
    MOI.empty!(opt.data)
    opt.result = KatanaNonlinearModel()
    return
end
function MOI.copy_to(opt::Optimizer, src::MOI.ModelLike)
    for (F, S) in MOI.get(src, MOI.ListOfConstraintTypesPresent())
        MOI.supports_constraint(opt, F, S) || throw(MOI.UnsupportedConstraint{F,S}())
    end
    opt.result = KatanaNonlinearModel()
    return MOI.copy_to(opt.data, src)
end

MOI.supports_constraint(::Optimizer, ::Type{<:Affine}, ::Type{<:ScalarBounds}) = true
MOI.supports_constraint(::Optimizer, ::Type{<:Nonlinear},
    ::Type{<:Union{MOI.LessThan{Float64},MOI.GreaterThan{Float64}}}) = true
MOI.supports(::Optimizer, ::MOI.ObjectiveFunction{F}) where {F<:Union{Affine,Nonlinear}} = true
MOI.supports(::Optimizer, ::Union{MOI.ObjectiveSense,MOI.NLPBlock,MOI.Silent}) = true
MOI.supports(::Optimizer, ::MOI.VariablePrimalStart, ::Type{MOI.VariableIndex}) = true

MOI.set(opt::Optimizer, ::MOI.Silent, value::Bool) = (opt.silent = value; nothing)
MOI.get(opt::Optimizer, ::MOI.Silent) = opt.silent
MOI.get(::Optimizer, ::MOI.SolverName) = "Katana"
MOI.get(opt::Optimizer, ::MOI.TerminationStatus) = opt.result.status
MOI.get(opt::Optimizer, ::MOI.RawStatusString) = opt.result.reason
MOI.get(opt::Optimizer, ::MOI.SolveTimeSec) = opt.result.soltime
MOI.get(opt::Optimizer, ::MOI.ObjectiveBound) = opt.result.objective_bound
MOI.get(opt::Optimizer, ::MOI.ResultCount) = Int(opt.result.primal !== nothing)
MOI.get(::Optimizer, ::MOI.DualStatus) = MOI.NO_SOLUTION
function MOI.get(opt::Optimizer, attr::MOI.PrimalStatus)
    return attr.result_index == 1 && opt.result.primal !== nothing ? MOI.FEASIBLE_POINT : MOI.NO_SOLUTION
end
function MOI.get(opt::Optimizer, attr::MOI.VariablePrimal, vi::MOI.VariableIndex)
    MOI.check_result_index_bounds(opt, attr)
    return opt.result.primal[vi.value]
end
function MOI.get(opt::Optimizer, attr::MOI.ObjectiveValue)
    MOI.check_result_index_bounds(opt, attr)
    return opt.result.objective
end
MOI.get(opt::Optimizer, attr::MOI.ConstraintFunction, ci::MOI.ConstraintIndex) =
    MOI.get(opt.data, attr, ci)
MOI.get(opt::Optimizer, attr::MOI.ConstraintPrimal, ci::MOI.ConstraintIndex) =
    MOI.Utilities.get_fallback(opt, attr, ci)
