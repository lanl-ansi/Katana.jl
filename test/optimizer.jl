@testset "JuMP and HiGHS integration" begin
    model = Model(() -> KatanaSolver(HiGHS.Optimizer; log_level=0))
    @variable(model, x)
    @constraint(model, exp(x) <= 2.0)
    @objective(model, Max, x)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test value(x) ≈ log(2) atol=1e-6

    # At the initial point x=0 the tangent gives no bound on x.
    model = Model(() -> Katana.Optimizer(HiGHS.Optimizer; log_level=0))
    @variable(model, x)
    @constraint(model, x^2 <= 1)
    @objective(model, Max, x)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test value(x) ≈ 1 atol=1e-6

    model = Model(katana)
    @variable(model, 0.1 <= x <= 3)
    @objective(model, Max, log(x))
    @constraint(model, x^2 <= 4)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test objective_value(model) ≈ log(value(x))
    @test value(x) ≈ 2 atol=1e-6
    set_upper_bound(x, 1.0)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test value(x) ≈ 1

    # Legacy nonlinear syntax can express affine one-sided rows as well.
    model = Model(katana)
    @variable(model, x)
    @variable(model, y)
    @constraint(model, y == 0)
    @NLobjective(model, Min, x)
    @NLconstraint(model, x + y >= 1)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test value(x) ≈ 1
end

@testset "Statuses and result availability" begin
    model = Model(katana)
    @variable(model, x)
    @objective(model, Min, x)
    optimize!(model)
    @test termination_status(model) == MOI.DUAL_INFEASIBLE
    @test result_count(model) == 0
    @constraint(model, x >= 1)
    @constraint(model, x <= 0)
    optimize!(model)
    @test termination_status(model) == MOI.INFEASIBLE
    @test result_count(model) == 0
    @test solve_time(model) >= 0

    model = Model(katana)
    set_silent(model)
    @variable(model, x)
    @variable(model, y)
    @objective(model, Min, y^2 - x)
    optimize!(model)
    @test termination_status(model) == MOI.DUAL_INFEASIBLE
    @test objective_bound(model) == -Inf
    @test result_count(model) == 0
    data = unsafe_backend(model).data
    objective = MOI.get(data, MOI.ObjectiveFunction{MOI.ScalarQuadraticFunction{Float64}}())
    @test Katana._proves_quadratic_unboundedness(data, zeros(2), nothing, MOI.MIN_SENSE)
    @test !Katana._certifies_recession(data, objective, zeros(2), [1.0, 1e-10], MOI.MIN_SENSE)

    # The same improving direction is not feasible once x is bounded.
    set_upper_bound(x, 2.0)
    optimize!(model)
    @test termination_status(model) == MOI.OPTIMAL
    @test objective_value(model) ≈ -2.0 atol=1e-7
    @test !Katana._proves_quadratic_unboundedness(unsafe_backend(model).data,
        zeros(2), [1.0, 0.0], MOI.MIN_SENSE)

    # Katana cannot certify a ray through a general nonlinear constraint.
    delete_upper_bound(x)
    @constraint(model, exp(y) <= 2.0)
    optimize!(model)
    @test termination_status(model) == MOI.OTHER_LIMIT
    @test result_count(model) == 0

    for (kwargs, expected) in (((; iter_cap=1), MOI.ITERATION_LIMIT),
                               ((; obj_eps=10.0), MOI.OTHER_LIMIT))
        model = Model(() -> Katana.Optimizer(HiGHS.Optimizer; log_level=0, kwargs...))
        @variable(model, -2 <= x <= 2)
        @constraint(model, x^2 <= 1)
        @objective(model, Max, x)
        optimize!(model)
        @test termination_status(model) == expected
        @test result_count(model) == 0
        @test objective_bound(model) >= 1 - opt_atol
    end
end

@testset "Logging and visualization data" begin
    model = Model(() -> Katana.Optimizer(HiGHS.Optimizer; features=[:VisData], log_level=1))
    @variable(model, x)
    @variable(model, y)
    @constraint(model, 1 <= x + y <= 3)
    @constraint(model, x - y == 0)
    @objective(model, Min, x + y)
    @test_logs (:info, "Initial LP built") (:info, "Cutting-plane progress") optimize!(model)
    katana_model = getKatanaModel(model)
    @test numiters(katana_model) == 1
    @test numcuts(katana_model) == 2
    @test Set(Tuple.(eachrow(getKatanaCuts(katana_model)))) ==
        Set([(1, 1, 1, 1), (1, 1, 3, -1), (1, -1, 0, 0)])
    @test only(getKatanaSols(katana_model)) ≈ [0.5, 0.5]

    io = IOBuffer()
    Katana.Logging.with_logger(Katana.Logging.ConsoleLogger(io)) do
        optimize!(model)
        println(io, "Status: ", termination_status(model))
    end
    output = String(take!(io))
    @test occursin("Model: 2 variables, 2 affine constraints, 0 nonlinear constraints", output)
    @test occursin("Settings: feasibility tolerance 1.0e-6; iteration limit 10000", output)
    @test occursin(r"(?m)^ +Cuts +New +Max +Avg +LP +Non-LP\n +Iter +total +cuts +Violated +violation +violation +time \(s\) +time \(s\)\n-+$", output)
    @test first(findfirst("Settings:", output)) < first(findfirst("New cuts are", output))
    @test occursin(r"logging interval\.\n-+\n +Cuts", output)
    @test occursin(r"(?m)^ +1 +2 +0 +0 +0\.0 +0\.0 +\S+ +\S+\n-+\nStatus: OPTIMAL$", output)
    @test length(filter(line -> occursin(r"^-+$", line), split(output, '\n'))) == 3
    @test !occursin("[ Info:", output)

    Katana.Logging.with_logger(Katana.Logging.ConsoleLogger(io, Katana.Logging.Warn)) do
        optimize!(model)
    end
    @test isempty(take!(io))

    set_silent(model)
    @test_logs optimize!(model)
end

@testset "LP solver logging settings" begin
    for (options, expected_silent) in ((NamedTuple(), true), ((; lp_silent=false), false))
        inner = Ref{HiGHS.Optimizer}()
        lp = optimizer_with_attributes(() -> (inner[] = HiGHS.Optimizer()),
            "output_flag" => true, "log_to_console" => false)
        model = Model(() -> Katana.Optimizer(lp; options...))
        set_silent(model)
        @variable(model, x >= 0)
        @objective(model, Min, x)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test MOI.get(inner[], MOI.Silent()) == expected_silent
    end
end

@testset "Opt-in cut pruning" begin
    @test_throws ArgumentError Katana.Optimizer(lp; max_cut_age=-1)
    for age in (0, 50)
        model = Model(() -> Katana.Optimizer(lp; f_tol=1e-7, log_level=0, max_cut_age=age))
        @variable(model, x[1:10])
        @variable(model, -1 <= y <= 1)
        @constraint(model, y + x[1] <= 1)
        @objective(model, Min, -sum(x) - y / 2)
        @NLconstraint(model, sum(v^2 for v in x) <= 1.0)
        optimize!(model)
        @test termination_status(model) == MOI.OPTIMAL
        @test objective_value(model) ≈ -0.5 - sqrt(9.25) atol=1e-6
        @test sum(abs2, value.(x)) <= 1.0 + 1e-7
        @test value(y) + value(x[1]) ≈ 1.0 atol=1e-8
        result = getKatanaModel(model)
        @test (numactivecuts(result) < numcuts(result)) == (age > 0)
    end
end

@testset "Restore retired cuts" begin
    relaxation = Model(lp)
    set_silent(relaxation)
    @variable(relaxation, x >= 0)
    @variable(relaxation, y)
    protected = @constraint(relaxation, y == 0)
    cut = @constraint(relaxation, x + y <= 2)
    @objective(relaxation, Max, x)
    pool = Katana._CutPool(1, 1e-7)
    result = Katana.KatanaNonlinearModel()
    Katana._track_cut!(pool, cut)
    Katana._age_cuts!(pool, [0.0, 0.0])
    Katana._age_cuts!(pool, [2.0, 0.0]) # a tight cut resets its age
    Katana._age_cuts!(pool, [0.0, 0.0])
    Katana._retire_cuts!(pool, relaxation, result)
    @test is_valid(relaxation, cut)

    Katana._age_cuts!(pool, [0.0, 0.0])
    Katana._retire_cuts!(pool, relaxation, result)
    @test !is_valid(relaxation, cut)
    @test is_valid(relaxation, protected)
    optimize!(relaxation)
    @test termination_status(relaxation) in (MOI.DUAL_INFEASIBLE, MOI.INFEASIBLE_OR_UNBOUNDED)
    @test Katana._restore_cuts!(pool, relaxation, result)
    @test !Katana._restore_cuts!(pool, relaxation, result)
    optimize!(relaxation)
    @test termination_status(relaxation) == MOI.OPTIMAL
    @test value(x) ≈ 2.0
end
