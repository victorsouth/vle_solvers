#pragma once

namespace vlelib {
;

/// @brief Доли компонента в паре и жидкости
struct component_phase_concentrations_t {
    /// @brief Доля компонента в жидкости
    double liquid{ std::numeric_limits<double>::quiet_NaN() };
    /// @brief Доля компонента в паре
    double vapor{ std::numeric_limits<double>::quiet_NaN() };
};

/// @brief Результаты расчета уравнения Речфорда-Райса
struct rachford_rice_result_t {
    /// @brief Состав жидкой фазы
    Eigen::VectorXd x;
    /// @brief Состав паровой фазы
    Eigen::VectorXd y;
    /// @brief Мольная доля отгона
    double vapor_split;
};

/// @brief Невязка уравнения Речфорда-Райса
/// @param split Доля отгона
/// @param molar_fraction Мольный химсостав
/// @param K_values Константы равновесия
/// @return Невязка по уравнению
inline double rr_equation(double split,
    const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values)
{
    double result = 0.0;
    for (Eigen::Index index = 0; index < molar_fraction.size(); ++index) {
        double z = molar_fraction(index);
        if (z == 0.0) {
            continue;
        }
        double K_minus_one = K_values(index) - 1.0;
        result += z * K_minus_one / (1.0 + split * K_minus_one);
    }
    return result;
}

/// @brief Первая производная уравнения Речфорда-Райса
/// @param split Доля отгона
/// @param molar_fraction Мольный химсостав
/// @param K_values Константы равновесия
/// @return Значение производной (с клампингом вблизи полюсов)
double rr_derivative(double split,
    const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values);

/// @brief Расчёт составов фаз x_i, y_i при заданной доле отгона
/// @param split Доля отгона
/// @param molar_fraction Мольный химсостав
/// @param K_values Константы равновесия
/// @param normalize_compositions Флаг нормировки составов
/// @return пара (x, y)
inline std::pair<Eigen::VectorXd, Eigen::VectorXd> rr_calc_compositions(
    double split, const Eigen::VectorXd& molar_fraction,
    const Eigen::VectorXd& K_values, bool normalize_compositions = false)
{
    Eigen::VectorXd x = Eigen::VectorXd::Zero(molar_fraction.size());
    Eigen::VectorXd y = Eigen::VectorXd::Zero(molar_fraction.size());

    for (Eigen::Index index = 0; index < molar_fraction.size(); ++index) {
        double z = molar_fraction(index);
        if (z == 0.0) {
            continue;
        }
        double K = K_values(index);
        x(index) = z / (1.0 + split * (K - 1.0));
        y(index) = K * x(index);
    }

    if (normalize_compositions) {
        normalize_concentration(x);
        normalize_concentration(y);
    }

    return std::make_pair(std::move(x), std::move(y));
}

/// @brief Усовершенствованная реализация Речфорда-Райса
/// Перевод на fixed-солверы
/// Аналитический расчет производной
/// Аккуратная работа с источниками литературы
/// Использование в задачах TV-flash, UV-flash
class rachford_rice2_t : public fixed_system_t<1> {
private:
    /// @brief Параметры потока
    const fluid_t* fluid;
    /// @brief Константы равновесия, предподсчитанные по начальным термобарическим условиям
    Eigen::VectorXd K_values;
    /// @brief Давление
    double pressure;
    /// @brief Температура
    double temperature;
    /// @brief Начальное значение доли отгона
    double vapor_fraction_initial;
public:
    /// @brief Запоминает флюид, термобарические условия. Предподсчитывает K_values
    /// @param fluid Флюид
    /// @param pressure Давление
    /// @param temperature Температура
    /// @param vapor_fraction_initial Начальное приближение доли отгона
    rachford_rice2_t(const fluid_t* fluid, double pressure, double temperature,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Запоминает флюид и заданный вектор K_i. Не вызывает get_K_values.
    /// @param fluid Флюид
    /// @param K_values Константы равновесия
    /// @param vapor_fraction_initial Начальное приближение доли отгона
    rachford_rice2_t(const fluid_t* fluid,
        const Eigen::VectorXd& K_values,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Уравнение Речфорда-Райса
    /// @param split Доля газа
    /// @return Невязка
    virtual double residuals(const double& split) override;
    /// @brief Производная уравнения Речфорда-Райса
    /// @param split Доля газа
    /// @return Значение производной
    virtual double jacobian_dense(const double& split) override;
    /// @brief Функция возвращает максимальное и минимальное значение констант равновесия для данной смеси
    /// без учета компонентов, имеющих 0-вые концентрации
    /// @return пара [минимальная К, максимальная К]
    /// @throws std::runtime_error если все концентрации равны нулю
    std::pair<double, double> get_k_boundaries() const;
    /// @brief Вычисляет границы omega между ближайшими разрывами
    /// К разрывам подходим с некоторым эпсилоном
    /// @return пара [минимальная omega, максимальная omega] или (NaN, NaN)
    std::pair<double, double> get_omega_boundaries() const;
    /// @brief Формирует результат расчета для заданной доли отгона
    /// @param vapor_split Доля отгона
    /// @return Результат Речфорда-Райса
    /// @throws std::runtime_error если давление или температура не конечны
    rachford_rice_result_t build_result(double vapor_split) const;
    /// @brief Решение уравнения Речфорда-Райса
    /// @param solver_analysis Аналитика сходимости
    /// @return Результат численного решения
    fixed_solver_result_t<1> solve(fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
    /// @brief Попытка найти вырожденное решение V=0 или V=1 без численного solve.
    /// @return 0.0, 1.0 или NaN, если двухфазный корень возможен.
    /// @throws std::runtime_error если все концентрации равны нулю
    double try_nonphysical_solve() const;
    /// @brief Решение RR с быстрым возвратом вырожденных V=0/V=1; при сходимости
    ///     `argument` приводится к [0, 1].
    /// @param solver_analysis Аналитика сходимости
    /// @return Результат численного решения
    fixed_solver_result_t<1> solve_physical_constrained(
        fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
};

/// @brief (legacy, TODO: удалить) Экстраполяция доли отгона в окрестности точки кипения
/// @param fluid Флюид
/// @param P Давление
/// @param T Температура
/// @return Оценка доли отгона
double calc_omega_extrapolation(const fluid_t* fluid, double P, double T);

}