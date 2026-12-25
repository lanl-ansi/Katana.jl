_bounds(s::MOI.LessThan) = (-Inf, s.upper)
_bounds(s::MOI.GreaterThan) = (s.lower, Inf)
_bounds(s::MOI.EqualTo) = (s.value, s.value)
_bounds(s::MOI.Interval) = (s.lower, s.upper)

_affine(f::MOI.VariableIndex, vars) = 1.0 * vars[f.value]
function _affine(f::MOI.ScalarAffineFunction, vars)
    expr = JuMP.AffExpr(f.constant)
    for term in f.terms
        JuMP.add_to_expression!(expr, term.coefficient, vars[term.variable.value])
    end
    return expr
end

function _addcut!(opt, lp, cut, lb, ub; pool=nothing)
    isfinite(cut.constant) && all(isfinite, values(cut.terms)) ||
        throw(DomainError(cut, "Non-finite cutting plane"))
    if all(iszero, values(cut.terms)) && lb <= cut.constant <= ub
        return
    end
    ref = if lb == ub
        JuMP.@constraint(lp, cut == lb)
    elseif isfinite(lb) && isfinite(ub)
        # Two inequalities also work with LP solvers without interval support.
        JuMP.@constraint(lp, cut >= lb)
        JuMP.@constraint(lp, cut <= ub)
    elseif isfinite(lb)
        JuMP.@constraint(lp, cut >= lb)
    elseif isfinite(ub)
        JuMP.@constraint(lp, cut <= ub)
    else
        return
    end
    opt.result.numcuts += 1
    opt.vis_data && push!(opt.result.linear_cuts, (copy(cut), lb, ub))
    if pool !== nothing && xor(isfinite(lb), isfinite(ub))
        _track_cut!(pool, ref)
    end
    return
end

function _setup!(opt, lp)
    data = opt.data
    indices = MOI.get(data, MOI.ListOfVariableIndices())
    sense = MOI.get(data, MOI.ObjectiveSense())
    n = length(indices)
    vars = JuMP.@variable(lp, x[1:n])
    lower, upper = fill(-Inf, n), fill(Inf, n)
    modern = MOI.Nonlinear.Model()
    modern_bounds = MOI.NLPBoundsPair[]
    for (F, S) in MOI.get(data, MOI.ListOfConstraintTypesPresent())
        for ci in MOI.get(data, MOI.ListOfConstraintIndices{F,S}())
            f = MOI.get(data, MOI.ConstraintFunction(), ci)
            s = MOI.get(data, MOI.ConstraintSet(), ci)
            lb, ub = _bounds(s)
            if f isa MOI.VariableIndex
                lower[f.value] = max(lower[f.value], lb)
                upper[f.value] = min(upper[f.value], ub)
            elseif f isa MOI.ScalarAffineFunction
                _addcut!(opt, lp, _affine(f, vars), lb, ub)
            else
                MOI.Nonlinear.add_constraint(modern, f, s)
                push!(modern_bounds, MOI.NLPBoundsPair(lb, ub))
            end
        end
    end
    for i in 1:n
        isfinite(lower[i]) && JuMP.set_lower_bound(vars[i], lower[i])
        isfinite(upper[i]) && JuMP.set_upper_bound(vars[i], upper[i])
    end

    legacy = MOI.get(data, MOI.NLPBlock())
    legacy_obj = sense != MOI.FEASIBILITY_SENSE && legacy !== nothing && legacy.has_objective
    ftype = MOI.get(data, MOI.ObjectiveFunctionType())
    f = sense == MOI.FEASIBILITY_SENSE || legacy_obj ? nothing :
        MOI.get(data, MOI.ObjectiveFunction{ftype}())
    modern_obj = f isa Nonlinear
    modern_obj && MOI.Nonlinear.set_objective(modern, f)
    blocks = NLPBlock[]
    if !isempty(modern_bounds) || modern_obj
        evaluator = MOI.Nonlinear.Evaluator(modern, MOI.Nonlinear.SparseReverseMode(), indices)
        push!(blocks, NLPBlock(evaluator, modern_bounds, modern_obj))
    end
    if legacy !== nothing && (!isempty(legacy.constraint_bounds) || legacy_obj)
        push!(blocks, NLPBlock(legacy.evaluator, legacy.constraint_bounds, legacy_obj))
    end

    lifted = legacy_obj || modern_obj
    if lifted
        # The separator indexes columns through lp[:x].
        push!(vars, JuMP.@variable(lp, epigraph))
        JuMP.set_objective(lp, sense, vars[end])
    elseif f !== nothing
        JuMP.set_objective(lp, sense, _affine(f, vars))
    end
    bounds = MOI.NLPBoundsPair[]
    for block in blocks
        for b in block.bounds
            if isfinite(b.lower) == isfinite(b.upper)
                throw(ArgumentError("Katana requires one-sided nonlinear constraints"))
            end
            push!(bounds, b)
        end
        if block.objective
            push!(bounds, sense == MOI.MIN_SENSE ? MOI.NLPBoundsPair(-Inf, 0.0) :
                MOI.NLPBoundsPair(0.0, Inf))
        end
    end

    # Honor primal starts, particularly for log, square root and perspective
    # functions where the default LP point may be outside the domain.
    seed = zeros(length(vars))
    default = copy(seed)
    for i in 1:n
        lower[i] <= upper[i] || continue
        default[i] = isfinite(lower[i]) && isfinite(upper[i]) ?
            lower[i] / 2 + upper[i] / 2 : clamp(0.0, lower[i], upper[i])
        start = MOI.get(data, MOI.VariablePrimalStart(), indices[i])
        seed[i] = start === nothing ? default[i] : clamp(start, lower[i], upper[i])
    end
    opt.result.num_var = length(vars)
    return vars, bounds, CuttingPlaneEvaluator(blocks, n, Tuple{Int,Int}[]),
        seed, default, lower, upper, lifted
end

function _evaluate!(sep, oracle, values, x)
    try
        precompute!(sep, x)
        if sep isa KatanaFirstOrderSeparator
            copyto!(values, sep.g)
            return all(isfinite, values) && all(isfinite, sep.jac)
        end
        MOI.eval_constraint(oracle, values, x)
        return all(isfinite, values)
    catch err
        err isa DomainError || rethrow()
        return false
    end
end

function _cuts!(opt, lp, bounds, x, values; target=x, all_rows=false, pool=nothing)
    sep = opt.separator
    added = 0
    violations = Float64[]
    for (i, b) in enumerate(bounds)
        if all_rows || target !== x || !isconstrsat(sep, i, b.lower, b.upper, opt.f_tol)
            cut = gencut(sep, x, (b.lower, b.upper), i)
            if target !== x
                v = JuMP.value(v -> target[JuMP.index(v).value], cut)
                b.lower - opt.f_tol <= v <= b.upper + opt.f_tol && continue
            end
            _addcut!(opt, lp, cut, b.lower, b.upper; pool)
            added += 1
            push!(violations, max(0.0, b.lower - values[i], values[i] - b.upper))
        end
    end
    return added, violations
end

# If an LP point is outside the evaluator domain, look for a finite
# linearization on the segment from the last valid point. Only add cuts that
# actually separate the LP point; do not claim convergence on an invalid point.
function _separate_invalid!(opt, lp, oracle, bounds, values, anchor, target)
    lo, hi = 0.0, 1.0
    for _ in 1:48
        a = (lo + hi) / 2
        x = anchor .+ a .* (target .- anchor)
        if _evaluate!(opt.separator, oracle, values, x)
            added, _ = _cuts!(opt, lp, bounds, x, values; target)
            added > 0 && return added
            lo = a
        else
            hi = a
        end
    end
    return 0
end

function _bound_ray!(opt, lp, ray, oracle, bounds, values, anchor)
    all(isfinite, ray) || return false
    scale = maximum(abs, ray; init=0.0)
    scale > 0 || return false
    direction = ray ./ scale
    # Probe geometrically along the LP improving direction from a point where
    # the evaluator is defined. Failure to cut the ray is not a proof that
    # the original nonlinear problem is unbounded.
    last = anchor
    for k in 0:40
        x = anchor .+ (2.0^k) .* direction
        if _evaluate!(opt.separator, oracle, values, x)
            added, _ = _cuts!(opt, lp, bounds, x, values)
            added > 0 && return true
            last = x
        elseif _separate_invalid!(opt, lp, oracle, bounds, values, last, x) > 0
            return true
        else
            return false
        end
    end
    return false
end

# Some LP backends do not return a usable ray. Use a temporary box to obtain
# trial points; only the global supporting planes survive removal of the box.
function _probe_box!(opt, lp, vars, oracle, bounds, values, anchor, solve_lp!)
    for k in 2:24
        radius = 2.0^k
        box = JuMP.@constraint(lp, [i in eachindex(vars)],
            anchor[i] - radius <= vars[i] <= anchor[i] + radius)
        point = try
            solve_lp!()
            JuMP.termination_status(lp) == MOI.OPTIMAL ? JuMP.value.(vars) : nothing
        finally
            JuMP.delete.(Ref(lp), box)
        end
        point === nothing && continue
        if _evaluate!(opt.separator, oracle, values, point)
            added, _ = _cuts!(opt, lp, bounds, point, values)
            added > 0 && return true
        elseif _separate_invalid!(opt, lp, oracle, bounds, values, anchor, point) > 0
            return true
        end
    end
    return false
end

function _stop!(opt, status, reason)
    opt.result.status = status
    opt.result.reason = reason
    return
end

function _solve!(opt, progress_started)
    lp = JuMP.Model(opt.lp_solver)
    opt.lp_silent && JuMP.set_silent(lp)
    vars, bounds, oracle, seed, default, lower, upper, lifted = _setup!(opt, lp)
    result = opt.result
    sep = opt.separator
    values = zeros(length(bounds))
    any(lower .> upper) && return _stop!(opt, MOI.INFEASIBLE, "Inconsistent variable bounds")
    progress = !opt.silent && opt.log_level > 0
    progress && _log_initial_lp(opt, lp, result.numcuts, lower, upper, bounds, lifted)
    anchor = seed
    if !isempty(bounds)
        initialize!(sep, lp, length(vars), length(bounds), oracle)
        nearby = copy(default)
        for i in eachindex(lower)
            nearby[i] = clamp(default[i] + (default[i] == upper[i] ? -0.1 : 0.1), lower[i], upper[i])
        end
        point = findfirst(x -> _evaluate!(sep, oracle, values, x), (seed, default, nearby))
        point === nothing && return _stop!(opt, MOI.INVALID_MODEL,
            "Nonlinear evaluation failed at the initial point; provide valid primal starts")
        anchor = (seed, default, nearby)[point]
        _cuts!(opt, lp, bounds, anchor, values; all_rows=true)
    end

    previous = nothing
    pool = opt.max_cut_age == 0 ? nothing : _CutPool(opt.max_cut_age, opt.f_tol)
    sense = JuMP.objective_sense(lp)
    ray_attempts = 0
    lp_time = 0.0
    outside_start = time()
    function solve_lp!()
        started = time()
        JuMP.optimize!(lp)
        lp_time += time() - started
        return
    end
    while result.iter < opt.iter_cap
        solve_lp!()
        status = JuMP.termination_status(lp)
        if status in (MOI.DUAL_INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED) && !isempty(bounds)
            if _restore_cuts!(pool, lp, result)
                pool = nothing
                previous = nothing
                continue
            end
            ray_attempts += 1
            progress && _log_probe(ray_attempts, status)
            ray = JuMP.primal_status(lp) == MOI.INFEASIBILITY_CERTIFICATE ? JuMP.value.(vars) : nothing
            if ray_attempts <= max(16, 2 * length(vars))
                _probe_box!(opt, lp, vars, oracle, bounds, values, anchor, solve_lp!) && continue
                ray !== nothing && _bound_ray!(opt, lp, ray, oracle, bounds, values, anchor) && continue
            end
            n = oracle.n
            if _proves_quadratic_unboundedness(opt.data, view(anchor, 1:n),
                    ray === nothing ? nothing : view(ray, 1:n), sense)
                result.objective_bound = sense == MOI.MIN_SENSE ? -Inf : Inf
                return _stop!(opt, MOI.DUAL_INFEASIBLE, "Certified unbounded quadratic model")
            end
            !opt.silent && _warn_unbounded_relaxation()
            return _stop!(opt, MOI.OTHER_LIMIT, "Could not bound the LP relaxation")
        elseif status != MOI.OPTIMAL
            return _stop!(opt, status, "LP relaxation: $(JuMP.raw_status(lp))")
        end
        result.iter += 1
        point = JuMP.value.(vars)
        opt.vis_data && push!(result.lp_sols, point)
        obj = JuMP.objective_value(lp)
        if opt.max_cut_age == 0 || isnan(result.objective_bound)
            result.objective_bound = obj
        elseif sense == MOI.MIN_SENSE
            result.objective_bound = max(result.objective_bound, obj)
        elseif sense == MOI.MAX_SENSE
            result.objective_bound = min(result.objective_bound, obj)
        end
        pool === nothing || _age_cuts!(pool, point)
        valid = isempty(bounds) || _evaluate!(sep, oracle, values, point)
        if valid
            anchor = point
            added, violations = _cuts!(opt, lp, bounds, point, values; pool)
        else
            added = _separate_invalid!(opt, lp, oracle, bounds, values, anchor, point)
            violations = Float64[]
            if added == 0
                if result.iter < opt.iter_cap && _restore_cuts!(pool, lp, result)
                    pool = nothing
                    previous = nothing
                    continue
                end
                return _stop!(opt, MOI.NUMERICAL_ERROR,
                    "Could not separate an LP point outside the nonlinear domain")
            end
        end
        converged = added == 0
        stalled = previous !== nothing && opt.obj_eps >= 0 &&
            abs(obj - previous) <= opt.obj_eps * max(1.0, abs(obj))
        if progress && (converged || stalled || result.iter == opt.iter_cap ||
                        result.iter % opt.log_level == 0)
            elapsed = time() - outside_start
            _log_progress(result.iter, result.numcuts, added, valid, violations, lp_time,
                elapsed - lp_time; header=!progress_started[])
            progress_started[] = true
            lp_time = 0.0
            outside_start = time()
        end
        if converged
            result.primal = point[1:oracle.n]
            # Report the original objective, not the lifted LP bound.
            result.objective = lifted ? only(
                MOI.eval_objective(block.evaluator, result.primal)
                for block in oracle.blocks if block.objective
            ) : obj
            return _stop!(opt, MOI.OPTIMAL, "Cutting-plane convergence")
        elseif stalled
            if result.iter < opt.iter_cap && _restore_cuts!(pool, lp, result)
                pool = nothing
                previous = nothing
                continue
            end
            return _stop!(opt, MOI.OTHER_LIMIT, "LP objective stabilized before nonlinear feasibility")
        end
        if pool !== nothing && result.iter % 10 == 0 && result.iter < opt.iter_cap
            _retire_cuts!(pool, lp, result)
        end
        previous = obj
    end
    return _stop!(opt, MOI.ITERATION_LIMIT, "Cutting-plane iteration limit")
end

function MOI.optimize!(opt::Optimizer)
    opt.result = KatanaNonlinearModel()
    start = time()
    progress_started = Ref(false)
    try
        _solve!(opt, progress_started)
    catch err
        if err isa DomainError
            _stop!(opt, MOI.NUMERICAL_ERROR, err.msg)
        else
            rethrow()
        end
    finally
        opt.result.soltime = time() - start
        progress_started[] && _log_progress_end()
    end
    return
end
