#include <vle/vle_solvers.h>

#define GTEST_BREAK_ON_FAILURE 1
#define GTEST_CATCH_EXCEPTIONS 0
#define GTEST_HAS_SEH 0
#define _VARIADIC_MAX 10 /* for gtest */
#include <gtest/gtest.h>

#include <filesystem>

/// @brief Папка для артефактов исследования сходимости (создаётся в каталоге запуска тестов)
inline std::filesystem::path rr_convergence_research_dir()
{
    std::filesystem::path result = std::filesystem::current_path() / "rr_convergence_research";
    std::filesystem::create_directories(result);
    return result;
}

/// @brief Тест для исследования сходимости метода Ньютона-Рафсона в rachford_rice2_t::solve
/// с использованием данных из файла fluid_rault_dalton_t_flash_failed.xml
TEST(RachfordRiceDev, AnalyzesNewtonRaphsonConvergence) {
    // Arrange: состав и ТБУ из файла fluid_rault_dalton_t_flash_failed.xml
    std::vector<std::wstring> component_list = { L"C2H6", L"C3H8", L"CH4", L"H2", L"N2", L"i_C4H10", L"i_C5H12", L"n_C4H10", L"n_C5H12", L"n_C6H14" };
    std::vector<double> molar_fraction = { 1.15586443719354500e-04, 3.84658199773009133e-07, 9.68418229725081070e-01,
        1.46116051395065702e-04, 3.13196791348834755e-02, 3.19660802614982570e-09, 6.35994376675707756e-12,
        7.82460699454895649e-10, 1.27222147454362092e-12, 2.03053642131946728e-14 };

    double pressure = 5.95236297532545752e+05;
    double temperature = 1.39001595291202648e+02;

    auto fluid = components_database.create_fluid<vlelib::fluid_rault_dalton_t>(component_list, molar_fraction);
    vlelib::rachford_rice2_t rr(fluid.get(), pressure, temperature);

    // Act: решаем RR с включённой аналитикой сходимости
    fixed_solver_result_analysis_t<1> analysis_result;
    auto solver_result = rr.solve(&analysis_result);

    // Выводим информацию о сходимости
    std::wcout << L"Rachford-Rice convergence analysis:" << std::endl;
    std::wcout << L"Pressure: " << pressure << std::endl;
    std::wcout << L"Temperature: " << temperature << std::endl;
    std::wcout << L"Result: " << solver_result.argument << std::endl;
    std::wcout << L"Steps taken: " << analysis_result.steps.size() << std::endl;
    std::wcout << L"Converged: " << (solver_result.result_code == numerical_result_code_t::Converged ? L"true" : L"false") << std::endl;

    // Если есть история шагов, выводим их
    if (!analysis_result.steps.empty()) {
        std::wcout << L"Steps history:" << std::endl;
        for (size_t i = 0; i < analysis_result.argument_history.size() && i < 10; ++i) {  // Показываем первые 10 шагов
            std::wcout << L"  Step " << i << L": argument = " << analysis_result.argument_history[i]
                  << L", residual = " << rr.residuals(analysis_result.argument_history[i]) << std::endl;
        }
        if (analysis_result.steps.size() > 10) {
            std::wcout << L"  ... and " << (analysis_result.steps.size() - 10) << L" more steps" << std::endl;
        }
    }

    // Сохраняем результаты в таблицу для дальнейшего анализа
    if (!analysis_result.argument_history.empty()) {
        std::filesystem::path report_path = rr_convergence_research_dir() / "rr_convergence_analysis.md";
        std::ofstream file_out(report_path);
        file_out << "|шаг|argument | steps | residual|eps|" << std::endl;
        file_out << "|---|---------|------|---------|---|" << std::endl;
        file_out << std::setprecision(16);
        for (size_t i = 0; i < analysis_result.argument_history.size(); ++i) {
            file_out << '|' << i + 1 << '|' << analysis_result.argument_history[i] << "|"
                     << analysis_result.steps[i] << "|"
                     << rr.residuals(analysis_result.argument_history[i]) << "|"
                     << (i == 0 ? 0 : std::abs(analysis_result.argument_history[i] - analysis_result.argument_history[i - 1])) << "|" << std::endl;
        }
    }

    // Assert: метод сошёлся (проверяем после записи отчёта, чтобы артефакты исследования
    // создавались и в случае расхождения)
    ASSERT_EQ(solver_result.result_code, numerical_result_code_t::Converged);
}