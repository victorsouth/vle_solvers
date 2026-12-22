#include <vle/vle_solvers.h>

#include <gtest/gtest.h>

/// @brief Создаёт rachford_rice2_t с заданным составом z, вектором K и начальным приближением
inline std::pair<
    std::unique_ptr<vlelib::fluid_rault_dalton_t>,
    vlelib::rachford_rice2_t
> make_rr_convergence_case(const std::vector<double>& z, const std::vector<double>& K,
    double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN())
{
    std::vector<std::wstring> components = { L"CH4", L"C2H6" };
    auto fluid = components_database.create_fluid<vlelib::fluid_rault_dalton_t>(components, z);
    Eigen::VectorXd K_values = Eigen::VectorXd::Map(
        K.data(), static_cast<Eigen::Index>(K.size()));
    vlelib::rachford_rice2_t rr(fluid.get(), K_values, vapor_fraction_initial);
    return { std::move(fluid), std::move(rr) };
}

/// @brief Проверяет, что решатель сходится к аналитическому корню для бинарной двухфазной смеси
TEST(RachfordRiceConvergence, ConvergesToAnalyticRootForTwoPhaseBinary)
{
    // Arrange: z = [0.3, 0.7], K = [0.3, 3.0]; аналитический корень f(ω) = 0 равен 0.85
    auto [fluid, rr] = make_rr_convergence_case({ 0.3, 0.7 }, { 0.3, 3.0 });

    // Act: численный поиск корня методом Ньютона
    auto solver_result = rr.solve();

    // Assert: решатель сошёлся, найденный корень совпадает с аналитическим
    EXPECT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
    EXPECT_NEAR(solver_result.argument, 0.85, 1e-8);
}

/// @brief Проверяет, что решатель сходится при широком разбросе констант равновесия
TEST(RachfordRiceConvergence, ConvergesForWideKValuesRatio)
{
    // Arrange: z = [0.7, 0.3], K = [0.01, 100]; аналитический корень ≈ 0.29595960
    auto [fluid, rr] = make_rr_convergence_case({ 0.7, 0.3 }, { 0.01, 100.0 });

    // Act: численный поиск корня при K_min ≪ 1 ≪ K_max
    auto solver_result = rr.solve();

    // Assert: решатель сошёлся, корень близок к аналитическому значению
    EXPECT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
    EXPECT_NEAR(solver_result.argument, 0.29595960, 1e-7);
}

/// @brief Проверяет, что вырожденная смесь с K_i < 1 возвращается как жидкость без итераций
TEST(RachfordRiceConvergence, ReturnsLiquidForDegenerateKValuesBelowOne)
{
    // Arrange: z = [0.5, 0.5], K = [0.5, 0.8]; все K_i < 1
    auto [fluid, rr] = make_rr_convergence_case({ 0.5, 0.5 }, { 0.5, 0.8 });

    // Act: физически ограниченное решение
    auto solver_result = rr.solve_physical_constrained();

    // Assert: быстрый путь без итераций, доля отгона равна нулю
    EXPECT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
    EXPECT_DOUBLE_EQ(solver_result.argument, 0.0);
    EXPECT_EQ(solver_result.iteration_count, 0u);
}

/// @brief Проверяет, что вырожденная смесь с K_i > 1 возвращается как пар без итераций
TEST(RachfordRiceConvergence, ReturnsVaporForDegenerateKValuesAboveOne)
{
    // Arrange: z = [0.5, 0.5], K = [1.5, 2.0]; все K_i > 1
    auto [fluid, rr] = make_rr_convergence_case({ 0.5, 0.5 }, { 1.5, 2.0 });

    // Act: физически ограниченное решение
    auto solver_result = rr.solve_physical_constrained();

    // Assert: быстрый путь без итераций, доля отгона равна единице
    EXPECT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
    EXPECT_DOUBLE_EQ(solver_result.argument, 1.0);
    EXPECT_EQ(solver_result.iteration_count, 0u);
}

/// @brief Проверяет, что решатель сходится независимо от начального приближения
TEST(RachfordRiceConvergence, ConvergesRegardlessOfInitialApproximation)
{
    // Arrange: два варианта стартовой точки — близкая к корню и далёкая от неё
    auto [fluid_near, rr_near] = make_rr_convergence_case({ 0.3, 0.7 }, { 0.3, 3.0 }, 0.84);
    auto [fluid_far, rr_far] = make_rr_convergence_case({ 0.3, 0.7 }, { 0.3, 3.0 }, 0.05);

    // Act: численный поиск корня из двух начальных приближений
    auto solver_result_near = rr_near.solve();
    auto solver_result_far = rr_far.solve();

    // Assert: оба расчёта сошлись к одному и тому же корню
    EXPECT_EQ(solver_result_near.result_code, numerical_result_code_t::Converged);
    EXPECT_NEAR(solver_result_near.argument, 0.85, 1e-8);
    EXPECT_EQ(solver_result_far.result_code, numerical_result_code_t::Converged);
    EXPECT_NEAR(solver_result_far.argument, 0.85, 1e-8);
}

/// @brief Проверяет, что при запрошенной аналитике собирается история итераций и шагов
TEST(RachfordRiceConvergence, FillsAnalysisWhenRequested)
{
    // Arrange: z = [0.3, 0.7], K = [0.3, 3.0]; аналитика сходимости включена
    auto [fluid, rr] = make_rr_convergence_case({ 0.3, 0.7 }, { 0.3, 3.0 });
    fixed_solver_result_analysis_t<1> analysis;

    // Act: численный поиск корня с диагностикой
    auto solver_result = rr.solve(&analysis);

    // Assert: решатель сошёлся, история аргумента и величин шагов заполнены
    EXPECT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
    EXPECT_FALSE(analysis.argument_history.empty());
    EXPECT_FALSE(analysis.steps.empty());
}

/// @brief Проверяет, что составы фаз сохраняют материальный баланс при корневом ω
TEST(RachfordRiceConvergence, KeepsMaterialBalanceForComputedCompositions)
{
    // Arrange: z = [0.3, 0.7], K = [0.3, 3.0], доля отгона 0.85
    const std::vector<double> z{ 0.3, 0.7 };
    const std::vector<double> K{ 0.3, 3.0 };
    Eigen::VectorXd z_values = Eigen::VectorXd::Map(z.data(), static_cast<Eigen::Index>(z.size()));
    Eigen::VectorXd K_values = Eigen::VectorXd::Map(K.data(), static_cast<Eigen::Index>(K.size()));
    const double vapor_split = 0.85;

    // Act: расчёт составов фаз по формулам распределения
    auto [x, y] = vlelib::rr_calc_compositions(vapor_split, z_values, K_values);
    Eigen::VectorXd balance = (1.0 - vapor_split) * x + vapor_split * y;

    // Assert: суммы x и y равны единице, материальный баланс воспроизводит z
    EXPECT_NEAR(x.sum(), 1.0, 1e-12);
    EXPECT_NEAR(y.sum(), 1.0, 1e-12);
    EXPECT_NEAR(balance(0), z_values(0), 1e-12);
    EXPECT_NEAR(balance(1), z_values(1), 1e-12);
}

/// @brief Проверяет, что построение результата без валидных P и T бросает исключение
TEST(RachfordRiceResult, ThrowsWhenBuiltWithoutThermodynamicConditions)
{
    // Arrange: солвер создан с явным вектором K, поэтому pressure и temperature равны NaN
    auto [fluid, rr] = make_rr_convergence_case({ 0.3, 0.7 }, { 0.3, 3.0 });

    // Act: попытка построить результат без термобарических условий
    auto build = [&rr]() { return rr.build_result(0.5); };

    // Assert: выбрасывается runtime_error с диагностическим сообщением
    EXPECT_THROW(build(), std::runtime_error);
}
