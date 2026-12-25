@testset "basic tests" begin
    # very simple tests, just to perform basic code correctness checks

    @testset "pass through of linear model components" begin
        m = Model()

        @variable(m, x)
        @variable(m, y)

        @objective(m, Min, x)
        @constraint(m, x+y <= 5)
        @constraint(m, 2*x-y <= 3)
        @constraint(m, 3*x+9*y >= -10)
        @constraint(m, 10*x-y >= -20)
        @constraint(m, -x+2*y <= 8)

        set_optimizer(m, ipopt)
        optimize!(m)
        status = termination_status(m)
        @test status == MOI.LOCALLY_SOLVED

        ipopt_val = objective_value(m)
        ipopt_x = value(x)
        ipopt_y = value(y)

        #println("Ipopt Solve: $ipopt_val, $ipopt_x, $ipopt_y")
        #println("")

        set_optimizer(m, katana)
        optimize!(m)
        status = termination_status(m)
        @test status == MOI.OPTIMAL

        katana_val = objective_value(m)
        katana_x = value(x)
        katana_y = value(y)

        @test isapprox(katana_val, ipopt_val, atol=opt_atol, rtol=opt_rtol)
        @test isapprox(katana_x, ipopt_x, atol=sol_atol, rtol=sol_rtol)
        @test isapprox(katana_y, ipopt_y, atol=sol_atol, rtol=sol_rtol)
    end

    @testset "fixpoint convergence" begin
        m = Model()

        @variable(m, -2 <= x <= 2)
        @variable(m, -2 <= y <= 2)

        @objective(m, Min, -x-y)
        @constraint(m, x^2 + y^2 <= 1.0)

        set_optimizer(m, ipopt)
        optimize!(m)
        status = termination_status(m)
        @test status == MOI.LOCALLY_SOLVED

        ipopt_val = objective_value(m)
        ipopt_x = value(x)
        ipopt_y = value(y)

        #println("Ipopt Solve: $ipopt_val, $ipopt_x, $ipopt_y")
        #println("")

        set_optimizer(m, katana)
        optimize!(m)
        status = termination_status(m)
        @test status == MOI.OPTIMAL

        katana_val = objective_value(m)
        katana_x = value(x)
        katana_y = value(y)

        @test isapprox(katana_val, ipopt_val, atol=opt_atol, rtol=opt_rtol)
        @test isapprox(katana_x, ipopt_x, atol=sol_atol, rtol=sol_rtol)
        @test isapprox(katana_y, ipopt_y, atol=sol_atol, rtol=sol_rtol)
    end

    @testset "lifting of nonlinear objective function" begin
        m = Model(katana)

        @variable(m, x)
        @variable(m, y)

        @objective(m, Min, (x-1)^2 + (y-2)^2)
        @constraint(m, x+y <= 5)
        @constraint(m, 2*x-y <= 3)
        @constraint(m, 3*x+9*y >= -10)
        @constraint(m, 10*x-y >= -20)
        @constraint(m, -x+2*y <= 8)

        optimize!(m)
        status = termination_status(m)
        @test status == MOI.OPTIMAL

        @test isapprox(objective_value(m), 0.0, atol=opt_atol, rtol=opt_rtol)
        @test isapprox(value(x), 1.0, atol=sol_atol, rtol=sol_rtol)
        @test isapprox(value(y), 2.0, atol=sol_atol, rtol=sol_rtol)
    end
end