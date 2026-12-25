function _log_initial_lp(opt, lp, cuts, lower, upper, bounds, lifted)
    variable_bounds = count(isfinite, lower) + count(isfinite, upper)
    nonlinear_rows = length(bounds)
    logger = current_logger()
    if logger isa ConsoleLogger
        _log_to_console(logger) do
            sense = JuMP.objective_sense(lp)
            objective = sense == MOI.MIN_SENSE ? "minimize" :
                        sense == MOI.MAX_SENSE ? "maximize" : "feasibility"
            pruning = opt.max_cut_age == 0 ? "off" : "age limit $(opt.max_cut_age) iterations"
            stagnation = opt.obj_eps < 0 ? "" : "\n          objective stagnation tolerance: $(opt.obj_eps)"
            nlp_constraints = nonlinear_rows - lifted
            variables = _count_label(length(lower), "variable")
            affine = _count_label(cuts, "affine constraint")
            nonlinear = _count_label(nlp_constraints, "nonlinear constraint")
            var_bounds = _count_label(variable_bounds, "finite variable bound")
            return """
                Katana — $(JuMP.solver_name(lp)) LP backend
                Model: $variables, $affine, $nonlinear
                       $var_bounds; objective: $objective$(lifted ? " (nonlinear, epigraph reformulation)" : "")
                Settings: feasibility tolerance $(opt.f_tol); iteration limit $(opt.iter_cap)
                          log interval (iterations): $(opt.log_level); cut pruning: $pruning$stagnation
                """
        end
    else
        @info "Initial LP built" linear_constraints=cuts variable_bounds nonlinear_rows
    end
    return
end

_count_label(n, label) = n == 1 ? "1 $label" : "$n $(label)s"

const _PROGRESS_WIDTHS = (5, 7, 7, 8, 10, 10, 9, 9)
const _PROGRESS_RULE = repeat("-", sum(_PROGRESS_WIDTHS) + 2 * (length(_PROGRESS_WIDTHS) - 1))

function _progress_row(values...)
    return join((lpad(value, width) for (value, width) in zip(values, _PROGRESS_WIDTHS)), "  ")
end

_log_number(x) = string(round(x; sigdigits=3))
_log_number(::Nothing) = "-"

# Keep Julia's logging filters and destination without adding a prefix to the table.
struct _PlainConsoleLogger <: AbstractLogger
    parent::ConsoleLogger
end

Logging.min_enabled_level(logger::_PlainConsoleLogger) = Logging.min_enabled_level(logger.parent)
Logging.shouldlog(logger::_PlainConsoleLogger, args...) = Logging.shouldlog(logger.parent, args...)

function Logging.handle_message(logger::_PlainConsoleLogger, level, message, mod, group,
                                id, file, line; kwargs...)
    stream = logger.parent.stream
    isopen(stream) || (stream = stderr)
    write(stream, string(chomp(message), '\n'))
    return
end

function _log_to_console(format, logger)
    with_logger(_PlainConsoleLogger(logger)) do
        @info format()
    end
    return
end

function _log_progress(iteration, cuts, added, valid, violations, lp_seconds, other_seconds;
                       header)
    violated_constraints = valid ? length(violations) : nothing
    max_violation = valid ? maximum(violations; init=0.0) : nothing
    average_violation = !valid ? nothing : isempty(violations) ? 0.0 :
        sum(violations) / length(violations)
    logger = current_logger()
    if logger isa ConsoleLogger
        _log_to_console(logger) do
            row = _progress_row(iteration, cuts, added, something(violated_constraints, "-"),
                _log_number(max_violation), _log_number(average_violation),
                _log_number(lp_seconds), _log_number(other_seconds))
            header || return row
            top = _progress_row("", "Cuts", "New", "", "Max", "Avg", "LP", "Non-LP")
            bottom = _progress_row("Iter", "total", "cuts", "Violated", "violation",
                "violation", "time (s)", "time (s)")
            return """

                New cuts are for the listed iteration; times are per logging interval.
                $_PROGRESS_RULE
                $top
                $bottom
                $_PROGRESS_RULE
                $row
                """
        end
    else
        @info "Cutting-plane progress" iteration cuts added violated_constraints max_violation average_violation lp_seconds other_seconds
    end
    return
end

function _log_progress_end()
    logger = current_logger()
    if logger isa ConsoleLogger
        _log_to_console(() -> _PROGRESS_RULE, logger)
    end
    return
end

function _log_probe(attempt, status)
    @debug "Probing unbounded LP relaxation" attempt status
    return
end

function _warn_unbounded_relaxation()
    @warn "Could not bound the LP relaxation; nonlinear unboundedness is unproven"
    return
end

function _warn_cut_coef_rng()
    @warn "cut_coef_rng is ignored; truncating a cut can remove feasible points"
    return
end
