#pragma once
#include <cmath>
#include <string>
#include <type_traits>
#include <utility>
#include <stdexcept>
#include <boost/math/tools/roots.hpp>

/// \brief The Solver1DMethod enum
enum class Solver1DMethod {
    Newton,
    Toms748,
    Bisect
};

/// \brief The Solver1DReport class
struct Solver1DReport {
    /// \brief converged
    bool converged = false;
    /// \brief root
    double root = 0.0;
    /// \brief residual
    double residual = 0.0;
    /// \brief iterations
    std::uintmax_t iterations = 0;
    /// \brief method_used
    Solver1DMethod method_used = Solver1DMethod::Toms748;
    /// \brief error_msg
    std::string error_msg;
};

/// \brief universal_solve_1d_safe
/// \param f
/// \param min
/// \param max
/// \param method
/// \param guess
/// \param tol_eps
/// \param max_residual
/// \param max_iter
/// \return
template <typename Func>
Solver1DReport universal_solve_1d_safe(
    Func&& f,
    double min,
    double max,
    Solver1DMethod method = Solver1DMethod::Toms748,
    double guess = std::numeric_limits<double>::quiet_NaN(),
    double tol_eps = 1e-12,
    double max_residual = 1e-6,
    std::uintmax_t max_iter = 100) 
{
    using RetType = std::invoke_result_t<Func, double>;
    // Проверяем на этапе компиляции, возвращает ли функция пару/кортеж {f, df}
    constexpr bool has_deriv = !std::is_arithmetic_v<RetType>;

    // Адаптер для методов без производных (отбрасывает второй элемент, если он есть)
    auto scalar_f = [&f](double x) -> double {
        if constexpr (has_deriv) {
            return std::get<0>(f(x));
        } else {
            return f(x);
        }
    };

    Solver1DReport report;
    report.method_used = method;
    std::uintmax_t iters = max_iter;

    // Критерий останова по ширине интервала
    auto tol = [tol_eps](double a, double b) {
        return std::abs(a - b) <= tol_eps;
    };

    try {
        if (method == Solver1DMethod::Newton) {
            // Защита от случайного вызова Ньютона с функцией без производной
            if constexpr (!has_deriv) {
                report.error_msg = "Newton method requires a function returning {f(x), df(x)}";
                return report;
            } else {
                // Если стартовая точка не задана явно, берем середину отрезка
                double start_x = std::isnan(guess) ? (min + max) / 2.0 : guess;
                // Переводим tol_eps в примерное количество верных бит мантиссы (макс. 53 для double)
                int digits = std::min(53, std::max(10, static_cast<int>(-std::log2(tol_eps))));
                
                report.root = boost::math::tools::newton_raphson_iterate(
                    f, start_x, min, max, digits, iters
                );
            }
        } 
        else if (method == Solver1DMethod::Toms748) {
            auto [a, b] = boost::math::tools::toms748_solve(scalar_f, min, max, tol, iters);
            report.root = (a + b) / 2.0;
        } 
        else { // Solver1DMethod::Bisect
            auto [a, b] = boost::math::tools::bisect(scalar_f, min, max, tol, iters);
            report.root = (a + b) / 2.0;
        }

        report.iterations = iters;
        report.residual = std::abs(scalar_f(report.root));

        // 1. Проверка исчерпания итераций
        if (iters >= max_iter) {
            report.converged = false;
            report.error_msg = "Exceeded maximum iterations";
            return report;
        }

        // 2. Проверка фактической невязки (отсекает ложную сходимость на разрывах функции)
        if (std::isnan(report.residual) || report.residual > max_residual) {
            report.converged = false;
            report.error_msg = "Residual is too high or NaN (possible discontinuity or flat region)"+std::to_string(report.residual);
            return report;
        }

        report.converged = true;
    } 
    catch (const std::exception& e) {
        // Перехват исключений Boost (одинаковый знак на концах [min, max], min >= max и т.д.)
        report.converged = false;
        report.iterations = iters;
        report.error_msg = e.what();
    }

    return report;
}

/// Вспомогательная функция: сужает интервал, отбрасывая шумные/асимптотические края
template <typename ScalarFunc>
std::pair<double, double> trim_bad_ends(ScalarFunc&& f, double min, double max, int steps = 20) {
    double h = (max - min) / steps;
    double prev_x = min;
    double prev_f = f(prev_x);

    for (int i = 1; i <= steps; ++i) {
        double curr_x = (i == steps) ? max : (min + i * h);
        double curr_f = f(curr_x);

        // Пропускаем NaN/Inf и ищем первую нормальную смену знака без "взбрыков"
        if (std::isfinite(prev_f) && std::isfinite(curr_f) && (prev_f * curr_f <= 0.0)) {
            return {prev_x, curr_x}; // Нашли чистый узкий интервал вокруг корня!
        }
        prev_x = curr_x;
        prev_f = curr_f;
    }
    return {min, max}; // Если не нашли смены знака на сетке, возвращаем исходный
}
