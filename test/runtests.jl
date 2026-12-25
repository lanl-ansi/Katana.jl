using Test
using JuMP
using Katana
import Ipopt
import HiGHS
import MathOptInterface as MOI

opt_rtol = 1e-6
opt_atol = 1e-6

sol_rtol = 1e-3
sol_atol = 1e-3

ipopt = optimizer_with_attributes(Ipopt.Optimizer, "print_level" => 0)
# The legacy tests check coordinates on nearly flat curved boundaries, where
# coordinate error can scale as the square root of the feasibility tolerance.
lp = optimizer_with_attributes(HiGHS.Optimizer, "primal_feasibility_tolerance" => 1e-9)
katana = () -> Katana.Optimizer(lp; f_tol=1e-7, log_level=0)
solver = katana

@testset "Katana" begin
    include("basic.jl")
    include("lpqp.jl")
    include("2d.jl")
    include("3d.jl")
    include("misc.jl")
    include("optimizer.jl")
end

