# this requires a first order separator for which first-order information near a point has been precomputed
#  that means, `a` is not used, but exists for API compatibility
function linear_oa_cut(sep::KatanaFirstOrderSeparator, point, bounds, i::Int)
    # construct the affine expression from sparse gradient:
    #  g_i(a) + (x-a) ⋅ ∇g_i(a)
    cut = JuMP.AffExpr(sep.g[i])
    for (col, colix) in zip(sep.sp_cols[i], sep.sp_col_inds[i])
        partial = sep.jac[colix]
        cut.constant -= sep.xstar[col] * partial
        JuMP.add_to_expression!(cut, partial, sep.linear_model[:x][col])
    end
    return cut
end

