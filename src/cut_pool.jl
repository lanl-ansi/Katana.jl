const _PoolRow = Union{
    JuMP.ScalarConstraint{JuMP.AffExpr,MOI.LessThan{Float64}},
    JuMP.ScalarConstraint{JuMP.AffExpr,MOI.GreaterThan{Float64}},
}

mutable struct _TrackedCut
    ref::JuMP.ConstraintRef
    row::_PoolRow
    age::Int
end

struct _CutPool
    max_age::Int
    slack_tol::Float64
    active::Vector{_TrackedCut}
    retired::Vector{_PoolRow}
end

_CutPool(max_age, tol) = _CutPool(max_age, max(tol, 1e-6), _TrackedCut[], _PoolRow[])

function _track_cut!(pool, ref)
    push!(pool.active, _TrackedCut(ref, JuMP.constraint_object(ref), 0))
    return
end

_cut_slack(set::MOI.LessThan, v) = set.upper - v
_cut_slack(set::MOI.GreaterThan, v) = v - set.lower

function _age_cuts!(pool, point)
    # The internal LP allocates its variables in the same order as `point`.
    point_value(v) = point[JuMP.index(v).value]
    for cut in pool.active
        slack = _cut_slack(cut.row.set, JuMP.value(point_value, cut.row.func))
        cut.age = slack > pool.slack_tol ? cut.age + 1 : 0
    end
    return
end

function _retire_cuts!(pool, lp, result)
    # Batch deletions to limit churn in the LP backend.
    expired = findall(cut -> cut.age > pool.max_age, pool.active)
    isempty(expired) && return
    JuMP.delete(lp, [pool.active[i].ref for i in expired])
    append!(pool.retired, (pool.active[i].row for i in expired))
    deleteat!(pool.active, expired)
    result.retired_cuts = length(pool.retired)
    return
end

_restore_cuts!(::Nothing, lp, result) = false

function _restore_cuts!(pool, lp, result)
    isempty(pool.retired) && return false
    for row in pool.retired
        JuMP.add_constraint(lp, row)
    end
    empty!(pool.retired)
    result.retired_cuts = 0
    return true
end
