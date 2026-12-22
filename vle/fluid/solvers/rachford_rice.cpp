#include "../../vle_solvers.h"

#include <tuple>

namespace vlelib {
;

double rr_derivative(double split,
    const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values)
{
    constexpr double eps = 1e-8;

    double result = 0.0;
    for (Eigen::Index index = 0; index < molar_fraction.size(); ++index) {
        double z = molar_fraction(index);
        if (z == 0.0) {
            continue;
        }

        double K_minus_one = K_values(index) - 1.0;
        double denominator_sqrt = 1.0 + split * K_minus_one;
        if (std::abs(denominator_sqrt) < eps) {
            denominator_sqrt = eps * fixed_solvers::pseudo_sgn(denominator_sqrt);
        }
        double denominator = fixed_solvers::sqr(denominator_sqrt);
        double numerator = -z * fixed_solvers::sqr(K_minus_one);
        result += numerator / denominator;
    }

    return result;
}

rachford_rice2_t::rachford_rice2_t(const fluid_t* fluid, double pressure, double temperature,
    double vapor_fraction_initial)
    : fluid(fluid)
    , K_values(fluid->get_K_values(pressure, temperature))
    , pressure(pressure)
    , temperature(temperature)
    , vapor_fraction_initial(vapor_fraction_initial)
{
}

rachford_rice2_t::rachford_rice2_t(const fluid_t* fluid,
    const Eigen::VectorXd& K_values,
    double vapor_fraction_initial)
    : fluid(fluid)
    , K_values(K_values)
    , pressure(std::numeric_limits<double>::quiet_NaN())
    , temperature(std::numeric_limits<double>::quiet_NaN())
    , vapor_fraction_initial(vapor_fraction_initial)
{
}

double rachford_rice2_t::residuals(const double& split)
{
    const Eigen::VectorXd& molar_fraction = fluid->get_molar_fraction();
    return rr_equation(split, molar_fraction, K_values);
}

double rachford_rice2_t::jacobian_dense(const double& split)
{
    const Eigen::VectorXd& molar_fraction = fluid->get_molar_fraction();
    return rr_derivative(split, molar_fraction, K_values);
}

std::pair<double, double> rachford_rice2_t::get_k_boundaries() const
{
    const Eigen::VectorXd& molar_fraction = fluid->get_molar_fraction();
    const Eigen::Index components_count =
        static_cast<Eigen::Index>(fluid->get_components_count());

    double minimum = std::numeric_limits<double>::max();
    double maximum = std::numeric_limits<double>::min();
    bool has_nonzero_concentration = false;

    for (Eigen::Index index = 0; index < components_count; ++index) {
        if (molar_fraction(index) == 0.0) {
            continue;
        }

        double K = K_values(index);
        minimum = std::min(minimum, K);
        maximum = std::max(maximum, K);
        has_nonzero_concentration = true;
    }

    if (!has_nonzero_concentration) {
        throw std::runtime_error("Concentrations are zero");
    }

    std::pair<double, double> result{ minimum, maximum };
    return result;
}

std::pair<double, double> rachford_rice2_t::get_omega_boundaries() const
{
    auto [K_min, K_max] = get_k_boundaries();

    if (K_min < 1.0 && K_max > 1.0) {
        constexpr double eps = std::numeric_limits<double>::epsilon();
        double omega_min = 1.0 / (1.0 - K_max) + eps;
        double omega_max = 1.0 / (1.0 - K_min) - eps;

        std::pair<double, double> result{ omega_min, omega_max };
        return result;
    }

    std::pair<double, double> result{
        std::numeric_limits<double>::quiet_NaN(),
        std::numeric_limits<double>::quiet_NaN()
    };
    return result;
}

rachford_rice_result_t rachford_rice2_t::build_result(double vapor_split) const
{
    if (!std::isfinite(pressure) || !std::isfinite(temperature)) {
        throw std::runtime_error(
            "build_result requires finite pressure and temperature");
    }

    const Eigen::VectorXd& molar_fraction = fluid->get_molar_fraction();

    rachford_rice_result_t result;
    result.vapor_split = vapor_split;

    if (vapor_split >= 1.0) {
        result.y = molar_fraction;
        double pressure_dew = fluid->get_dew_point_at_given_temperature(temperature);
        Eigen::VectorXd K_dew = fluid->get_K_values(pressure_dew, temperature);

        result.x = Eigen::VectorXd::Zero(molar_fraction.size());
        for (Eigen::Index index = 0; index < molar_fraction.size(); ++index) {
            if (molar_fraction(index) == 0.0) {
                continue;
            }
            result.x(index) = molar_fraction(index) / K_dew(index);
        }
    }
    else if (vapor_split <= 0.0) {
        result.x = molar_fraction;
        double pressure_bubble = fluid->get_bubble_point_at_given_temperature(temperature);
        Eigen::VectorXd K_bubble = fluid->get_K_values(pressure_bubble, temperature);

        result.y = Eigen::VectorXd::Zero(molar_fraction.size());
        for (Eigen::Index index = 0; index < molar_fraction.size(); ++index) {
            if (molar_fraction(index) == 0.0) {
                continue;
            }
            result.y(index) = K_bubble(index) * molar_fraction(index);
        }
    }
    else {
        double omega_bound = std::min(1.0, std::max(vapor_split, 0.0));
        std::tie(result.x, result.y) =
            rr_calc_compositions(omega_bound, molar_fraction, K_values);
    }

    return result;
}

fixed_solver_result_t<1> rachford_rice2_t::solve(
    fixed_solver_result_analysis_t<1>* solver_analysis)
{
    fixed_solver_parameters_t<1, 0, golden_section_search> solver_parameters;
    solver_parameters.constraints.relative_boundary = 1.0;
    solver_parameters.argument_increment_norm = 1e-10;
    solver_parameters.residuals_norm = std::numeric_limits<double>::quiet_NaN();
    solver_parameters.line_search_fail_action = line_search_fail_action_t::TreatAsFail;
    solver_parameters.line_search.iteration_count = 100;

    double initial_value = std::isfinite(vapor_fraction_initial)
        ? vapor_fraction_initial
        : 0.5;

    auto [omega_min, omega_max] = get_omega_boundaries();
    solver_parameters.constraints.minimum = omega_min;
    solver_parameters.constraints.maximum = omega_max;
    solver_parameters.constraints.ensure_constraints(initial_value);

    if (solver_analysis != nullptr) {
        solver_parameters.analysis.argument_history = true;
        solver_parameters.analysis.line_search_explore = true;
        solver_parameters.analysis.steps = true;
    }

    fixed_solver_result_t<1> solver_result;
    fixed_newton_raphson<1>::solve_dense(
        *this, initial_value, solver_parameters, &solver_result, solver_analysis);

    return solver_result;
}

double rachford_rice2_t::try_nonphysical_solve() const
{
    auto [K_min, K_max] = get_k_boundaries();

    if (K_max < 1.0) {
        return 0.0;
    }
    if (K_min > 1.0) {
        return 1.0;
    }

    const Eigen::VectorXd& molar_fraction = fluid->get_molar_fraction();
    double f0 = rr_equation(0.0, molar_fraction, K_values);
    double f1 = rr_equation(1.0, molar_fraction, K_values);

    if (f0 > 0.0 && f1 > 0.0) {
        return 1.0;
    }
    if (f0 < 0.0 && f1 < 0.0) {
        return 0.0;
    }

    return std::numeric_limits<double>::quiet_NaN();
}

fixed_solver_result_t<1> rachford_rice2_t::solve_physical_constrained(
    fixed_solver_result_analysis_t<1>* solver_analysis)
{
    double vapor_split = try_nonphysical_solve();

    if (!std::isnan(vapor_split)) {
        fixed_solver_result_t<1> result;
        result.argument = vapor_split;
        result.result_code = numerical_result_code_t::Converged;
        return result;
    }

    fixed_solver_result_t<1> result = solve(solver_analysis);
    if (result.result_code == numerical_result_code_t::Converged) {
        result.argument = std::min(1.0, std::max(0.0, result.argument));
    }

    return result;
}

double calc_omega_extrapolation(const fluid_t* fluid, double P, double T)
{
    auto calc_omega_simple = [&](double pressure, double temperature) {
        rachford_rice2_t rr(fluid, pressure, temperature);
        auto rr_solver_result = rr.solve();
        return rr_solver_result.argument;
    };

    double P_bubble = fluid->get_bubble_point_at_given_temperature(T);

    if (P > P_bubble) {
        constexpr double eps = 1e-4;
        double dp = P_bubble * eps;
        double omega_plus = calc_omega_simple(P_bubble + dp, T);
        double omega_minus = calc_omega_simple(P_bubble - dp, T);
        double domega_dp = (omega_plus - omega_minus) / (2.0 * dp);
        double omega = sqrt(sqrt(P - P_bubble)) * domega_dp;
        return omega;
    }

    return calc_omega_simple(P, T);
}

}