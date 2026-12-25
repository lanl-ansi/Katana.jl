# Present native MOI nonlinear functions and the legacy JuMP NLP block to the
# separator as one first-order evaluator. The lifted objective is a final row
# of its own block, with derivative -1 in the epigraph variable.
struct NLPBlock
    evaluator::MOI.AbstractNLPEvaluator
    bounds::Vector{MOI.NLPBoundsPair}
    objective::Bool
end

mutable struct CuttingPlaneEvaluator <: MOI.AbstractNLPEvaluator
    blocks::Vector{NLPBlock}
    n::Int
    sparsity::Vector{Tuple{Int,Int}}
end

MOI.features_available(::CuttingPlaneEvaluator) = [:Jac]

function MOI.initialize(d::CuttingPlaneEvaluator, features)
    all(==(:Jac), features) || throw(ArgumentError("Only :Jac is supported"))
    empty!(d.sparsity)
    offset = 0
    for block in d.blocks
        m = length(block.bounds)
        required = vcat(m > 0 ? [:Jac] : Symbol[], block.objective ? [:Grad] : Symbol[])
        MOI.initialize(block.evaluator, required)
        if m > 0
            append!(d.sparsity, ((offset + i, j) for (i, j) in MOI.jacobian_structure(block.evaluator)))
        end
        offset += m
        if block.objective
            offset += 1
            append!(d.sparsity, ((offset, j) for j in 1:(d.n + 1)))
        end
    end
    return
end

MOI.jacobian_structure(d::CuttingPlaneEvaluator) = d.sparsity

function MOI.eval_constraint(d::CuttingPlaneEvaluator, g, x)
    point = view(x, 1:d.n)
    offset = 0
    for block in d.blocks
        m = length(block.bounds)
        if m > 0
            MOI.eval_constraint(block.evaluator, view(g, offset .+ (1:m)), point)
        end
        offset += m
        if block.objective
            offset += 1
            g[offset] = MOI.eval_objective(block.evaluator, point) - x[end]
        end
    end
    return
end

function MOI.eval_constraint_jacobian(d::CuttingPlaneEvaluator, jac, x)
    point = view(x, 1:d.n)
    offset = 0
    for block in d.blocks
        m = isempty(block.bounds) ? 0 : length(MOI.jacobian_structure(block.evaluator))
        if !isempty(block.bounds)
            MOI.eval_constraint_jacobian(block.evaluator, view(jac, offset .+ (1:m)), point)
        end
        offset += m
        if block.objective
            MOI.eval_objective_gradient(block.evaluator, view(jac, offset .+ (1:d.n)), point)
            offset += d.n + 1
            jac[offset] = -1.0
        end
    end
    return
end
