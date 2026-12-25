export getKatanaModel, getKatanaCuts, getKatanaSols, numiters, numcuts, numactivecuts

getKatanaModel(m::KatanaNonlinearModel) = m
getKatanaModel(opt::Optimizer) = opt.result
getKatanaModel(m::JuMP.Model) = getKatanaModel(JuMP.unsafe_backend(m))

"""Number of cutting-plane iterations in the last solve."""
numiters(m::KatanaNonlinearModel) = m.iter

"""Number of rows added to the relaxation, including original affine rows but not variable bounds."""
numcuts(m::KatanaNonlinearModel) = m.numcuts

"""The cumulative cut count minus cuts still retired at the end of the last solve."""
numactivecuts(m::KatanaNonlinearModel) = m.numcuts - m.retired_cuts

"""
    getKatanaCuts(m::KatanaNonlinearModel)

Return the recorded cut matrix. The first `N` columns hold the coefficients
(including an epigraph variable if present), followed by the right-hand side
and direction (`-1` for `<=`, `1` for `>=`, or `0` for equality). A ranged
row is represented by two inequalities. Enable `:VisData` to record cuts.
"""
function getKatanaCuts(m::KatanaNonlinearModel)
    rows = sum((isfinite(lb) && isfinite(ub) && lb != ub ? 2 : 1
        for (_, lb, ub) in m.linear_cuts); init=0)
    table = zeros(rows, m.num_var + 2)
    i = 0
    for (cut, lb, ub) in m.linear_cuts
        sides = lb == ub ? ((lb, 0),) :
            isfinite(lb) && isfinite(ub) ? ((lb, 1), (ub, -1)) :
            isfinite(lb) ? ((lb, 1),) : ((ub, -1),)
        for (rhs, direction) in sides
            i += 1
            for (v, coef) in cut.terms
                table[i, JuMP.index(v).value] = coef
            end
            table[i, end-1] = rhs - cut.constant
            table[i, end] = direction
        end
    end
    return table
end

"""Return the LP solution vectors recorded with `features=[:VisData]`."""
getKatanaSols(m::KatanaNonlinearModel) = m.lp_sols
