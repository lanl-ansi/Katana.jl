# Evaluate the coefficients of f(point + t * direction) exactly for the stored
# model. A tiny curvature or a tiny constraint violation is not a certificate.
_line_polynomial(v::MOI.VariableIndex, p, d) = (p[v.value], d[v.value], 0)

function _line_polynomial(f::MOI.ScalarAffineFunction, p, d)
    isfinite(f.constant) && all(t -> isfinite(t.coefficient), f.terms) || return nothing
    c = Rational{BigInt}(f.constant)
    b = zero(c)
    for term in f.terms
        i, a = term.variable.value, Rational{BigInt}(term.coefficient)
        c += a * p[i]
        b += a * d[i]
    end
    return c, b, zero(c)
end

function _line_polynomial(f::MOI.ScalarQuadraticFunction, p, d)
    affine = _line_polynomial(MOI.ScalarAffineFunction(f.affine_terms, f.constant), p, d)
    affine === nothing && return nothing
    all(t -> isfinite(t.coefficient), f.quadratic_terms) || return nothing
    c, b, a = affine
    for term in f.quadratic_terms
        i, j = term.variable_1.value, term.variable_2.value
        q = Rational{BigInt}(term.coefficient)
        i == j && (q /= 2)  # MOI stores the diagonal of the Hessian.
        c += q * p[i] * p[j]
        b += q * (p[i] * d[j] + p[j] * d[i])
        a += q * d[i] * d[j]
    end
    return c, b, a
end

function _certifies_recession(data, objective, point, direction, sense)
    all(isfinite, point) && all(isfinite, direction) || return false
    p, d = Rational{BigInt}.(point), Rational{BigInt}.(direction)
    poly = _line_polynomial(objective, p, d)
    poly === nothing && return false
    _, b, a = poly
    sense == MOI.MAX_SENSE && ((b, a) = (-b, -a))
    (a < 0 || (iszero(a) && b < 0)) || return false

    for (F, S) in MOI.get(data, MOI.ListOfConstraintTypesPresent())
        F <: Union{Affine,MOI.VariableIndex,MOI.ScalarQuadraticFunction{Float64}} || return false
        for ci in MOI.get(data, MOI.ListOfConstraintIndices{F,S}())
            f = MOI.get(data, MOI.ConstraintFunction(), ci)
            lb, ub = _bounds(MOI.get(data, MOI.ConstraintSet(), ci))
            poly = _line_polynomial(f, p, d)
            poly === nothing && return false
            c, b, a = poly
            if isfinite(lb)
                c >= Rational{BigInt}(lb) && b >= 0 && a >= 0 || return false
            elseif lb != -Inf
                return false
            end
            if isfinite(ub)
                c <= Rational{BigInt}(ub) && b <= 0 && a <= 0 || return false
            elseif ub != Inf
                return false
            end
        end
    end
    return true
end

function _proves_quadratic_unboundedness(data, point, ray, sense)
    F = MOI.ScalarQuadraticFunction{Float64}
    sense in (MOI.MIN_SENSE, MOI.MAX_SENSE) || return false
    MOI.get(data, MOI.ObjectiveFunctionType()) == F || return false
    MOI.get(data, MOI.NLPBlock()) === nothing || return false
    objective = MOI.get(data, MOI.ObjectiveFunction{F}())
    if ray !== nothing && _certifies_recession(data, objective, point, ray, sense)
        return true
    end

    # Some LP backends report infeasible-or-unbounded without an improving ray.
    # Try a coordinate that appears only linearly in the quadratic objective.
    quadratic_vars = Set(v for q in objective.quadratic_terms if !iszero(q.coefficient)
                         for v in (q.variable_1, q.variable_2))
    candidate = nothing
    for term in objective.affine_terms
        term.variable in quadratic_vars && continue
        if candidate === nothing || abs(term.coefficient) > abs(candidate.coefficient)
            candidate = term
        end
    end
    candidate === nothing && return false
    direction = zeros(length(point))
    sign_for_sense = sense == MOI.MIN_SENSE ? -1 : 1
    direction[candidate.variable.value] = sign_for_sense * sign(candidate.coefficient)
    return _certifies_recession(data, objective, point, direction, sense)
end
