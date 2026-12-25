using JuMP
using Katana
using Plots

function visualiseKatanaCuts(m :: JuMP.Model;
                             xlims = (-2,2),
                             ylims = xlims,
                             stepsz = 0.1,
                             gif = false,
                             gifname = "anim")
    rd = 4

    katana_model = getKatanaModel(m)
    sol = katana_model.primal
    sol === nothing && error("Katana did not return a primal solution")
    length(sol) == 2 || error("Visualization requires exactly two model variables")
    table = getKatanaCuts(katana_model)
    psols = getKatanaSols(katana_model) # get each solve of the LP

    xs = sol[1]
    ys = sol[2]

    x = collect(xlims[1]:stepsz:xlims[2])

    plt = plot(size=(800,600)) # empty plot

    M,N = size(table)
    anim = gif ? Animation() : nothing
    for i in 1:M
        if N == 4 || table[i,3] == 0 # skip cuts involving the epigraph variable
            # we have a_1*x_1 + a_2*x_2 = c essentially
            # can restate x_2 as affine transform of x_1: x_2 = -(a_1/a_2)x_1 + c/a_2
            a_1 = table[i,1]
            a_2 = table[i,2]
            c = table[i,end-1]
            direction = table[i,end]
            cmp = direction == 0 ? "=" : direction > 0 ? "≥" : "≤"
            constr_lab = "$(round(a_1; digits=rd))x + $(round(a_2; digits=rd))y $cmp $(round(c; digits=rd))"
            if !iszero(a_2)
                plot!(plt, x, -(a_1/a_2).*x .+ c/a_2; xlims, ylims, lab=constr_lab)
            elseif !iszero(a_1)
                vline!(plt, [c/a_1]; xlims, ylims, lab=constr_lab)
            else
                continue
            end
            gif && frame(anim, plt)
        end
    end

    # add scatter points of LP solutions along the way
    for xstar in psols
       scatter!(plt, [xstar[1]], [xstar[2]], lab="") 
    end

    scatter!(plt, [xs], [ys], lab="solution", color=:blue)

    gif && frame(anim, plt) # add extra frame at end
    gif && frame(anim, plt) # add extra frame at end
    gif && frame(anim, plt) # add extra frame at end
    gif && Plots.gif(anim, "$(gifname).gif", fps=1)
    gui(plt) # display plot

end
