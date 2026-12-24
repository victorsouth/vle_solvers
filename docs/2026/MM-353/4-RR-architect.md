# Архитектура модуля `rachford_rice2_t`

Документ описывает архитектурное устройство класса `rachford_rice2_t` (`vle/fluid/solvers/rachford_rice.h`, `rachford_rice.cpp`) и соотносит каждый элемент с бизнес-логикой, зафиксированной в `3-RR-busines-logic.md`.

## 1. Сигнатура класса

```cpp
/// @brief Усовершенствованная реализация Речфорда-Райса
/// Перевод на fixed-солверы
/// Аналитический расчет производной
/// Аккуратная работа с источниками литературы
/// Использование в задачах TV-flash, UV-flash
class rachford_rice2_t : public fixed_system_t<1> {
private:
    /// @brief Параметры потока
    const fluid_t* fluid;
    /// @brief Константы равновесия, предподсчитанные по начальным термобарическим-условиям
    Eigen::VectorXd K_values;
    /// @brief Точка начала кипения
    double pressure;
    /// @brief Точка начала конденсации
    double temperature;
    /// @brief Начальное значение доли отгона
    double vapor_fraction_initial;
public:
    /// @brief Запоминает флюид, термобарические условия. Предподсчитывает K_values
    rachford_rice2_t(const fluid_t* fluid, double pressure, double temperature,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Запоминает флюид и заданный вектор K_i. Не вызывает get_K_values.
    rachford_rice2_t(const fluid_t* fluid,
        const Eigen::VectorXd& K_values,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Уравнение Речфорда-Райса 
    /// @param split Доля газа
    /// @return Невязка
    virtual double residuals(const double& split) override;
    /// @brief Функция возвращает максимальное и минимальное значение констант равновесия для данной смеси
    /// без учета компонентов, имеющих 0-вые концентрации
    /// @return пара [минимальная К, максимальная К]
    std::pair<double, double> get_k_boundaries() const;
    /// @brief Вычисляет границы omega между ближайшими разрывами 
    /// К разрывам подходим с некоторым эпислоном
    std::pair<double, double> get_omega_boundaries() const;
    /// @brief Производная уравнения Речфорда-Райса 
    /// @param split Доля газа
    /// @return Невязка
    virtual double jacobian_dense(const double& split) override;
public:
    /// @brief Формирует результат расчета для заданной доли отгона
    /// @param vapor_split Доля отгона
    /// @return Результат Речфорда-Райса
    rachford_rice_result_t build_result(double vapor_split) const;
    /// @brief Решение уравнения Речфорда-Райса
    fixed_solver_result_t<1> solve(fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
    /// @brief Попытка найти вырожденное решение V=0 или V=1 без численного solve.
    /// @return 0.0, 1.0 или NaN, если двухфазный корень возможен.
    double try_nonphysical_solve() const;
    /// @brief Решение RR с быстрым возвратом вырожденных V=0/V=1; при сходимости
    ///     `argument` приводится к [0, 1].
    fixed_solver_result_t<1> solve_physical_constrained(
        fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
};
```

Сопутствующие free-функции и структуры (в том же заголовке):

```cpp
/// @brief Доли компонента в паре и жидкости
struct component_phase_concentrations_t {
    /// @brief Доля компонента в жидкости
    double liquid{std::numeric_limits<double>::quiet_NaN()};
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

/// @brief Уравнение Речфорда-Райса
/// https://chemicals.readthedocs.io/chemicals.rachford_rice.html#two-phase-implementations
/// @param split Доля отгона
/// @param molar_fraction Мольный химсостав
/// @param K_values Константы равновесия
/// @return Невязка по уравнению
inline double rr_equation(double split, const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values);

/// @brief Первая производная уравнения Речфорда-Райса
/// https://chemicals.readthedocs.io/chemicals.rachford_rice.html#two-phase-implementations
/// @param split 
/// @param molar_fraction 
/// @param K_values 
/// @return 
double rr_derivative(double split, const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values);

inline std::pair<Eigen::VectorXd, Eigen::VectorXd> rr_calc_compositions(
    double split, const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values, bool normalize_compositions = false);

// TODO: Удалить эту бестолочь
double calc_omega_extrapolation(const fluid_t* fluid, double P, double T);
```

## 2. Место в иерархии и зависимости

### 2.1 Наследование от `fixed_system_t<1>`

`rachford_rice2_t` наследуется от `fixed_system_t<1>` — обобщённой системы уравнений с одной скалярной переменной из библиотеки `fixed_solvers`. Это определяет **контракт солвера**:

| Метод системы | Реализация в `rachford_rice2_t` | Роль |
| :--- | :--- | :--- |
| `residuals(split)` | Делегирует `rr_equation(split, fluid->get_molar_fraction(), K_values)` | Невязка $r(\omega)$ — функция для поиска корня |
| `jacobian_dense(split)` | Делегирует `rr_derivative(split, ...)` | Аналитическая производная $r'(\omega)$ для Ньютона–Рафсона |

**Следствие для архитектуры:** класс сам не содержит итерационного цикла. Он лишь предоставляет «систему» (функцию + якобиан), а итерации выполняет обобщённый `fixed_newton_raphson<1>::solve_dense`. Это разделение ответственностей: *модель уравнения* (`rachford_rice2_t`) отдельно от *стратегии решения* (солверы `fixed_solvers`).

### 2.2 Зависимости

* `fluid_t` — источник состава смеси (`get_molar_fraction()`) и пересчёта $K_i$ при давлениях точки росы/кипения (`get_K_values(P, T)`, `get_dew_point_at_given_temperature`, `get_bubble_point_at_given_temperature`). Хранится как **указатель** (без владения).
* `Eigen::VectorXd` — векторные аргументы (составы, $K_i$).
* `fixed_solvers` — солверы (`fixed_newton_raphson`), параметры (`fixed_solver_parameters_t`), результаты (`fixed_solver_result_t`), ограничения (`constraints`).

## 3. Разбор по слоям ответственности

### Слой 1: Численное ядро уравнения (free-функции)

 Stateless-функции, не знающие ни о флюиде, ни о классе:

| Функция | Бизнес-логика (см. `3-RR-busines-logic.md`, §4.1–4.2) |
| :--- | :--- |
| `rr_equation` | Невязка $r(\omega)$; пропуск слагаемых при $z_i = 0$ |
| `rr_derivative` | Якобиан; аналитическая производная + защита от полюса (эпислон `1e-8`, `pseudo_sgn`) |
| `rr_calc_compositions` | Пересчёт $x_i, y_i$ по найденной доле отгона; опциональная нормализация |

**Архитектурный смысл:** ядро переиспользуемо — `rachford_rice2_t` вызывает его в `residuals`/`jacobian_dense` и `rr_calc_compositions` в `build_result`; free-функции можно использовать и без класса (например, в тестах или внешних контурах TV-flash/UV-flash).

### Слой 2: Состояние задачи (приватные поля)

| Поле | Назначение | Бизнес-смысл |
| :--- | :--- | :--- |
| `fluid` | Указатель на поток | Источник $z_i$ и возможности пересчитывать $K_i$ при новых $P, T$ |
| `K_values` | Предподсчитанные константы равновесия | Кэш «дорогого» расчёта $K_i(P, T)$; фиксируется один раз при конструировании |
| `pressure`, `temperature` | Термобарические условия | Нужны только для `build_result` (границы точки росы/кипения); во втором конструкторе — `NaN` |
| `vapor_fraction_initial` | Начальное приближение | Оптимизация сходимости Ньютона; `NaN` → значение по умолчанию `0.5` |

**Два конструктора — два сценария использования:**

1. **`rachford_rice2_t(fluid, P, T, ...)`** — полный PT-flash: класс сам вычисляет `K_values` через `fluid->get_K_values(P, T)`. Полный контекст задачи доступен, `build_result` работает.
2. **`rachford_rice2_t(fluid, K_values, ...)`** — «внешние» $K_i$ (например, предподсчитанные вызывающим кодом TV-flash/UV-flash, где $P$ и $T$ меняются на каждой итерации внешнего цикла). $P$ и $T$ — `NaN`, поэтому `build_result` в этом режиме выбрасывает `runtime_error` (см. §4.5 бизнес-логики): класс честно сигнализирует, что не может построить граничные составы без ТУ.

### Слой 3: Вспомогательная аналитика границ (публичные методы)

| Метод | Бизнес-логика (см. §4.3–4.4) | Архитектурная роль |
| :--- | :--- | :--- |
| `get_k_boundaries()` | $[K_{min}, K_{max}]$ по компонентам с $z_i \ne 0$; `runtime_error` при полностью нулевом составе | Первичная аналитика спектра $K_i$ |
| `get_omega_boundaries()` | Отрезок между ближайшими полюсами $1/(1-K_i)$; `(NaN, NaN)` если все $K_i$ по одну сторону от 1 | Карта область поиска корня; используется `solve()` |

**Следствие:** границы не захардкожены в солвере, а вычисляются из данных задачи — солвер остаётся универсальным, а «знание о RR» остаётся внутри класса.

### Слой 4: Численное решение

| Метод | Бизнес-логика | Архитектурная роль |
| :--- | :--- | :--- |
| `solve()` | Настройка `fixed_solver_parameters_t`: ограничения из `get_omega_boundaries()`, `ensure_constraints` для начального приближения, шаг `1e-10`, `line_search_fail_action_t::TreatAsFail`, запуск `fixed_newton_raphson<1>::solve_dense` | «Тонкая настройка» универсального солвера под RR |
| `try_nonphysical_solve()` | Анализ вырожденных случаев: все $K_i<1 \to 0$; все $K_i>1 \to 1$; анализ знаков $r(0)$, $r(1)$; иначе `NaN` | Быстрый путь без итераций |
| `solve_physical_constrained()` | Комбинация: `try_nonphysical_solve()` → при `NaN` запуск `solve()` → clipping результата в $[0, 1]$ | «Безопасный» фасад для вызывающего кода |

**Иерархия обёрток:** `solve()` — «сырой» запуск Ньютона; `solve_physical_constrained()` — бизнес-обёртка, гарантирующая физический результат. Вызывающий код выбирает уровень по задаче (например, во внешних контурах TV-flash может понадобиться сырой `solve()` с анализом сходимости).

### Слой 5: Постобработка результата

| Метод | Бизнес-логика (см. §4.5) |
| :--- | :--- |
| `build_result(vapor_split)` | Валидация конечности $P/T$; ветвление $\omega \ge 1$ / $\omega \le 0$ / двухфаза; пересчёт $K_i$ при давлениях точки росы/кипения для вырожденных ветвей; срезка `omega_bound` против negative flash |

**Архитектурный смысл:** `build_result` отделён от поиска корня — класс может использоваться как «генератор составов по заданной доле отгона» (например, при проверке гипотез или в анализе), а не только как решатель уравнения.

## 4. Сквозной поток данных (sequence)

```
Вызывающий код (PT-flash / TV-flash / UV-flash)
        │
        ▼
rachford_rice2_t(fluid, P, T)          ← кэш K_values, сохранение контекста
        │
        ▼
solve_physical_constrained()
        │
        ├─► try_nonphysical_solve()    ← get_k_boundaries() + знаки r(0), r(1)
        │        │
        │        ├─ ω = 0 / ω = 1 ──► результат (Converged), итерации не нужны
        │        └─ NaN (двухфаза)
        ▼
solve()
        │
        ├─► get_omega_boundaries()     ← ограничения Ньютона, ensure_constraints(0.5)
        ├─► fixed_newton_raphson<1>::solve_dense(*this, ...)
        │        │
        │        ├─► residuals(ω)      ← rr_equation
        │        └─► jacobian_dense(ω) ← rr_derivative
        ▼
clipping ω в [0, 1]
        │
        ▼
build_result(ω)                        ← x, y (+ пересчёт K при dew/bubble для вырожденных ветвей)
        │
        ▼
rachford_rice_result_t { x, y, vapor_split }
```

## 5. Соответствие принципам (SRP, Rule-of-7)

* **SRP:** класс совмещает три роли, но каждая вынесена в отдельную группу методов: *система уравнений* (`residuals`/`jacobian_dense` — контракт `fixed_system_t`), *солвер-обвязка* (`solve`, `solve_physical_constrained`, `try_nonphysical_solve`), *постобработка* (`build_result`). Free-функции вынесены за пределы класса полностью.
* **Инкапсуляция состояния:** все поля приватны; наружу отдаются только результаты (`rachford_rice_result_t`, `fixed_solver_result_t<1>`, пары границ).
* **Расширяемость:** поскольку итерационный метод инкапсулирован в `solve()` через универсальный солвер, замена Ньютона на бисекцию/секущие (см. `3-RR-busines-logic.md`, §5) не затрагивает ни слои 1–3, ни `build_result` — меняется только «тонкая настройка» параметров и вызов `fixed_bisectional` вместо `fixed_newton_raphson`.
* **Замечание (техдолг):** в заголовке присутствует free-функция `calc_omega_extrapolation` с пометкой `// TODO: Удалить эту бестолочь` — она не входит в описанную архитектуру и подлежит удалению.

## 6. Связь с документацией бизнес-логики

| Элемент архитектуры | Пункт бизнес-логики (`3-RR-busines-logic.md`) |
| :--- | :--- |
| `rr_equation`, `rr_derivative` | §4.1, §4.2 |
| `get_k_boundaries`, `get_omega_boundaries` | §4.3, §4.4 |
| `build_result` | §4.5 |
| `solve_physical_constrained` + `try_nonphysical_solve` | §4.6 |
| Область применимости, вырожденные случаи | §2 (этапы 1–3) и §4 спецификации `1-RR-description` |
| Численные методы (раздельная бизнес-логика Ньютона и бисекции, переиспользуемая логика) | §5 бизнес-логики (п. 5.1 — Ньютон, п. 5.2 — бисекция/секущие, п. 5.3 — переиспользуемая логика) |