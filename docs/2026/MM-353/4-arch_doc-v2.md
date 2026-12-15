# Архитектурный документ: Модуль RR-Bisection Solver

## 1. Назначение и границы ответственности

Модуль `rr_bisection_solver_t` предназначен для решения задачи парожидкостного равновесия (PT-flash) в рамках идеальной модели (законы Рауля и Дальтона) путем нахождения мольной доли отгона $\omega$ (vapor fraction). В основе лежит поиск корня уравнения Рачфорда–Райса методом бисекции или комбинированным методом (бисекция + секущие).

### Границы ответственности:
*   **Внутри модуля:**
    *   Инициализация вычислительного контекста на основе данных флюида ($z_i$, $k_i$).
    *   Детекция фазового состояния смеси (однофазная жидкость, однофазный пар или двухфазная область).
    *   Численный поиск корня $r(\omega) = 0$ на интервале $\omega \in [0, 1]$ с использованием `fixed_bisectional`.
    *   Формирование итогового объекта результатов `flash_calculation_result_t`.
*   **Вне модуля:**
    *   Расчет термодинамических коэффициентов $k_i$ и извлечение составов $z_i$ (выполняется методами `fluid_t`).
    *   Управление потокобезопасностью доступа к данным флюида (выполняется уровнем выше).
    *   Хранение и управление базой свойств компонентов.

---

## 2. Модель данных и контракты (C++17)

### 2.1. Входные параметры решателя
```cpp
namespace vle_solvers {

/// @brief Параметры численного поиска корня уравнения Рачфорда-Райса
struct rr_bisection_params_t {
    /// @brief Желаемая точность по мольной доле отгона (omega)
    double omega_precision{ 1e-8 };
    
    /// @brief Желаемая точность по невязке уравнения r(omega)
    double residual_precision{ 1e-8 };
    
    /// @brief Использовать комбинированный метод (бисекция + секущие)
    /// при условии, что интервал поиска позволяет перейти к методу секущих
    bool use_combined_method{ true };
};

} // namespace vle_solvers
```

### 2.2. Внутренний контекст (Residual Function)
Для взаимодействия с `fixed_bisectional<1>` используется внутренний тип, реализующий контракт `fixed_system_t<1>`.

```cpp
namespace vle_solvers {

/// @brief Внутренняя структура, представляющая функцию невязки r(omega)
/// Реализует интерфейс fixed_system_t<1>
struct rr_residual_function_t {
    /// @brief Вектор мольных долей входного потока z_i
    Eigen::VectorXd z;
    
    /// @brief Вектор коэффициентов фазового равновесия k_i
    Eigen::VectorXd k;

    /// @brief Вычисление невязки Рачфорда-Райса: r(omega) = sum( z_i * (k_i - 1) / (1 + omega * (k_i - 1)) )
    /// @param omega Текущая мольная доля отгона
    /// @return Значение невязки
    double residuals(double omega) const;
};

} // namespace vle_solvers
```

### 2.3. Интерфейс решателя
```cpp
namespace vle_solvers {

/// @brief Основной класс решателя задачи PT-flash методом бисекции
class rr_bisection_solver_t {
public:
    /// @brief Выполняет расчет парожидкостного равновесия
    /// @param fluid Указатель на объект флюида (источник z_i и k_i)
    /// @param pressure Давление системы (Па)
    /// @param temperature Температура системы (К)
    /// @param params Параметры точности и типа метода
    /// @return Полноценный результат расчета flash_calculation_result_t
    flash_calculation_result_t solve(
        const fluid_t* fluid,
        double pressure,
        double temperature,
        const rr_bisection_params_t& params = {}
    ) const;
};

} // namespace vle_solvers
```

---

## 3. Алгоритм и поток данных

### Пошаговое описание:
1.  **Initialization**: Извлечение $z$ через `fluid->get_molar_fraction()` и $k$ через `fluid->get_K_values(P, T)`.
2.  **Phase State Detection**:
    *   Вычисление $r(0) = \sum z_i k_i - 1$. Если $r(0) \le 0 \implies$ **Liquid Only**.
    *   Вычисление $r(1) = 1 - \sum z_i/k_i$. Если $r(1) \ge 0 \implies$ **Vapor Only**.
3.  **Root Finding** (если двухфазная область):
    *   Конструирование `rr_residual_function_t` с текущими $z$ и $k$.
    *   Вызов `fixed_bisectional<1>::solve` на интервале $[0, 1]$.
4.  **Post-processing**:
    *   Вычисление составов фаз: $x_i = z_i / (1 + \omega(k_i - 1))$ и $y_i = k_i x_i$.
    *   Заполнение `flash_calculation_result_t` (расходы $L, V$, составы, флаги состояний).

### Схема потока данных:
```mermaid
graph TD
    A[Input: fluid_t*, P, T] --> B{Phase Detection}
    B -- r(0) <= 0 --> C[Result: Liquid Only]
    B -- r(1) >= 0 --> D[Result: Vapor Only]
    B -- r(0)>0 & r(1)<0 --> E[Solver: fixed_bisectional]
    E --> F[Find root: omega]
    F --> G[Post-process: x_i, y_i, L, V]
    G --> H[Output: flash_calculation_result_t]
    C --> H
    D --> H
```

---

## 4. Численная устойчивость и краевые случаи

| Сценарий | Физический смысл | Реакция решателя |
| :--- | :--- | :--- |
| $\sum z_i k_i \approx 1$ | Точка появления первой капли (Bubble point) | Детектор фаз вернет Liquid или переход к бисекции вблизи 0. |
| $\sum z_i/k_i \approx 1$ | Точка появления первой пузырьковой фазы (Dew point) | Детектор фаз вернет Vapor или переход к бисекции вблизи 1. |
| $k_i \to 0$ (компонент уходит в жидкую фазу) | Очень тяжелый компонент | Знаменатель $1+\omega(k_i-1)$ остается $>0$ при $\omega \in [0,1]$. Бисекция стабильна. |
| $k_i \to \infty$ (компонент уходит в пар) | Очень легкий компонент | $r(\omega)$ устойчиво сходится. Возможна потеря точности при $k_i > 10^{15}$ (double limit). |
| $P \le 0$ | Нефизичное давление | Ошибка инициализации (за пределами `fluid_t`). |
| $\omega \in \{0, 1\}$ | Граничные состояния | Бисекция корректно обрабатывает границы интервала. |

---

## 5. Интеграция и тестирование

### Интеграция
Модуль интегрируется в `fluid_fundamental_data_t::flash`. При вызове `flash` создается экземпляр `rr_bisection_solver_t`, который выполняет расчет и возвращает результат, кэшируемый в `last_flash_result_`.

### Сценарии тестирования
1.  **Single Phase Liquid**: Смесь при $T < T_{bubble}$. Проверка, что $\omega=0$, $x_i=z_i$, `state_of_matter = Liquid`.
2.  **Single Phase Vapor**: Смесь при $T > T_{dew}$. Проверка, что $\omega=1$, $y_i=z_i$, `state_of_matter = Gas`.
3.  **Standard Two-Phase**: Типичная смесь в двухфазной области. Проверка сходимости $\omega$, соблюдения материального баланса $\sum x_i = 1, \sum y_i = 1$ и $\sum z_i = (1-\omega)x_i + \omega y_i$.
4.  **Extreme K-values**: Смесь с $k_{min} = 10^{-5}$ и $k_{max} = 10^5$. Проверка устойчивости к большим градиентам функции $r(\omega)$.
5.  **Boundary Convergence**: Проверка работы метода на точках $r(0)=0$ или $r(1)=0$ (точное попадание в границы фазовых состояний).
