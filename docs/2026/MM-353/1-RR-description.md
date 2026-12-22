# Архитектурный документ: модуль уравнения Рачфорда–Райса (`rachford_rice.h` / `rachford_rice.cpp`)

**Объект анализа:** `vle/fluid/solvers/rachford_rice.h`, `vle/fluid/solvers/rachford_rice.cpp`
**Внешние зависимости (рассматриваются как «чёрный ящик» по сигнатурам):** `fixed_newton_raphson<1>` (`fixed/fixed_nonlinear_solver.h`), `fluid_t` (`vle/fluid/fluid_base.h`).

---

## 1. Назначение и границы ответственности

### 1.1. Что делает модуль

Модуль решает скалярное нелинейное уравнение Рачфорда–Райса (RR) для многокомпонентной смеси:

$$
f(\omega) = \sum_{i=1}^{n} \frac{z_i (K_i - 1)}{1 + \omega (K_i - 1)} = 0,
$$

где `z_i` — мольные доли компонентов исходной смеси, `K_i` — константы фазового равновесия, `ω` (в коде — `split` / `vapor_split`) — мольная доля отгона (паровой фазы).

Возможности модуля:

* вычисление невязки `f(ω)` и её аналитической производной `f'(ω)`;
* детекция вырожденных (однофазных) состояний `ω = 0` / `ω = 1` без итерационного solve (`try_nonphysical_solve`);
* численный поиск корня методом Ньютона–Рафсона с регулировкой шага (`solve` через `fixed_newton_raphson<1>`) с ограничением области поиска интервалами между полюсами функции (`get_omega_boundaries`);
* «физически ограниченное» решение с гарантией `ω ∈ [0, 1]` (`solve_physical_constrained`);
* построение результатов расчёта — составов фаз `x_i`, `y_i` и доли отгона (`build_result`, `rr_calc_compositions`).

### 1.2. Что намеренно остаётся за пределами модуля

| Ответственность | Где живёт |
| :--- | :--- |
| Расчёт констант равновесия `K_i(P, T)` (модель Антуана / EOS) | `fluid_t::get_K_values` (чёрный ящик) |
| Получение мольного состава смеси `z_i` | `fluid_t::get_molar_fraction` (чёрный ящик) |
| Расчёт точек росы и кипения (`P_dew(T)`, `P_bubble(T)`) | `fluid_t::get_dew_point_at_given_temperature`, `fluid_t::get_bubble_point_at_given_temperature` |
| Определение фазового состояния смеси до запуска RR (`is_liquid_only`, `is_vapor_only`) и маршрутизация flash-расчёта | вызывающий код, например `fluid_rault_dalton_t::flash_unsafe` |
| Сам итерационный алгоритм Ньютона–Рафсона и регулировка шага | `fixed_newton_raphson<1>` (чёрный ящик) |
| Построение полного `flash_calculation_result_t` (плотности, энтальпии, Z-факторы) | код уровня `fluid_t` после получения `rachford_rice_result_t` |

**Входные границы:** указатель на `fluid_t` (состав `z`, перечень компонентов), скаляры `P`, `T` (Па, К) либо готовый вектор `K_values`, опциональное начальное приближение `vapor_fraction_initial`.
**Выходные границы:** `fixed_solver_result_t<1>` (аргумент `ω`, код сходимости, невязки, счётчик итераций, оценка качества) и/или `rachford_rice_result_t` (векторы `x`, `y`, скаляр `vapor_split`).

### 1.3. Интеграция

Модуль используется как в PT-flash (`fluid_rault_dalton_t::flash_unsafe`: создание `rachford_rice2_t(this, P, T)`, вызов `solve()`, затем `build_result(solver_result.argument)`), так и в UV-flash (`calc_omega_extrapolation`, `uv_flash_over_RR::residuals`).

---

## 2. Модель данных и контракты (C++17)

### 2.1. Структуры данных модуля

```cpp
/// @brief Доли компонента в паре и жидкости
struct component_phase_concentrations_t {
    /// @brief Доля компонента в жидкости
    double liquid{std::numeric_limits<double>::quiet_NaN()};
    /// @brief Доля компонента в паре
    double vapor{ std::numeric_limits<double>::quiet_NaN() };
};
```

Инварианты: оба поля — мольные доли, диапазон `[0, 1]`; по умолчанию `NaN` (значение «не рассчитано»).

```cpp
/// @brief Результаты расчета уравнения Речфорда-Райса
struct rachford_rice_result_t {
    /// @brief Состав жидкой фазы
    Eigen::VectorXd x;
    /// @brief Состав паровой фазы
    Eigen::VectorXd y;
    /// @brief Мольная доля отгона
    double vapor_split;
};
```

Инварианты: `x.size() == y.size() == z.size()`; `x_i`, `y_i ∈ [0, 1]`; `vapor_split` — мольная доля отгона (в физическом контуре `∈ [0, 1]`, в отрицательном flash может выходить за диапазон — см. `build_result`).

### 2.2. Класс `rachford_rice2_t`

Класс наследуется от `fixed_system_t<1>` — контракта скалярной системы уравнений для `fixed_newton_raphson<1>` (методы `residuals`, `jacobian_dense`; остальные виртуальные методы базового класса, такие как `objective_function` и `custom_success_criteria`, не переопределяются и используются в значениях по умолчанию).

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

Инварианты полей:

| Поле | Инвариант |
| :--- | :--- |
| `fluid` | Указатель без владения; время жизни гарантируется вызывающим кодом (как правило — сам флюид, создавший солвер) |
| `K_values` | Размерность равна числу компонентов смеси; `K_i > 0` физически; фиксируется при создании объекта и не пересчитывается в итерациях |
| `pressure`, `temperature` | В конструкторе с `(P, T)` — конечные значения; в конструкторе с готовым `K_values` — `NaN` (используются только в `build_result`, который в этом случае бросает исключение) |
| `vapor_fraction_initial` | `NaN` — «не задано»; иначе — начальное приближение `ω` для `solve` |

### 2.3. Вспомогательные функции модуля (сигнатуры)

```cpp
/// @brief Невязка уравнения Речфорда-Райса
/// @param split Доля отгона
/// @param molar_fraction Мольный химсостав
/// @param K_values Константы равновесия
/// @return Невязка по уравнению
inline double rr_equation(double split,
    const Eigen::VectorXd& molar_fraction, const Eigen::VectorXd& K_values);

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
    const Eigen::VectorXd& K_values, bool normalize_compositions = false);

/// @brief (legacy, помечен TODO на удаление) Экстраполяция доли отгона в окрестности точки кипения
double calc_omega_extrapolation(const fluid_t* fluid, double P, double T);
```

### 2.4. Контракты внешних зависимостей (чёрный ящик)

Используемые сигнатуры `fluid_t` (детали реализации не рассматриваются):

```cpp
const Eigen::VectorXd fluid_t::get_molar_fraction() const;          // состав z_i
Eigen::VectorXd       fluid_t::get_K_values(double P, double T) const; // K_i при данных P, T
size_t                fluid_t::get_components_count() const;
double                fluid_t::get_dew_point_at_given_temperature(double T) const;   // P_dew(T)
double                fluid_t::get_bubble_point_at_given_temperature(double T) const; // P_bubble(T)
```

Используемые сигнатуры `fixed_solvers` (детали реализации не рассматриваются; предполагается, что это метод Ньютона с регулировкой шага):

```cpp
// Контракт системы уравнений размерности 1
class fixed_system_t<1> {
    virtual double residuals(const double& x);                 // невязка
    virtual double jacobian_dense(const double& x);            // производная
    virtual double objective_function(const double& r);        // норма невязки (по умолчанию |r|)
    virtual bool   custom_success_criteria(...);               // пользовательский критерий (по умолчанию false)
};

// Запуск решателя
template <std::ptrdiff_t Dimension>
class fixed_newton_raphson {
    static void solve(fixed_system_t<Dimension>& residuals,
        const typename fixed_system_types<Dimension>::var_type& initial_argument,
        const fixed_solver_parameters_t<Dimension, ...>& solver_parameters,
        fixed_solver_result_t<Dimension>* result,
        fixed_solver_result_analysis_t<Dimension>* analysis = nullptr);
    static void solve_dense(...); // alias solve
};

struct fixed_solver_result_t<1> {
    double argument_increment_metric;      // метрика приращения аргумента
    bool   argument_increment_criteria;    // достигнут критерий по приращению
    numerical_result_code_t result_code;   // Converged / NotConverged / LineSearchFailed / ...
    convergence_score_t score;             // Excellent..Poor
    double residuals;                      // остаточная невязка
    double residuals_norm;                 // норма остаточной невязки
    double argument;                       // искомый аргумент (ω)
    size_t iteration_count;                // число итераций
};

struct fixed_solver_parameters_t<1, 0, golden_section_search> {
    fixed_solver_analysis_parameters_t analysis;
    fixed_solver_constraints<1> constraints; // minimum/maximum/relative_boundary
    typename golden_section_search::parameters_type line_search;
    line_search_fail_action_t line_search_fail_action;
    size_t iteration_count;
    double argument_increment_norm;         // критерий останова по приращению аргумента
    double residuals_norm;                  // NaN — критерий по невязке выключен
    ...
};
```

---

## 3. Алгоритм и поток данных

### 3.1. Схема потока данных

```mermaid
graph TD
    A[Вход: fluid_t*, P, T, vapor_fraction_initial?] --> B{Конструктор}
    B -- P, T заданы --> C[fluid->get_K_values(P, T)]
    B -- готовый K_values --> D[K_values копируется, P=T=NaN]
    C --> E[rachford_rice2_t готов к работе]
    D --> E

    E --> F[solve_physical_constrained]
    F --> G[try_nonphysical_solve]
    G -- "все K_i &lt; 1" --> H1["ω = 0 (жидкость)"]
    G -- "все K_i &gt; 1" --> H2["ω = 1 (пар)"]
    G -- "f(0), f(1) одного знака" --> H3["ω = 0 или 1 по знаку невязок"]
    G -- "разные знаки, корень внутри" --> I["solve: fixed_newton_raphson&lt;1&gt;"]

    I --> J[constraints = get_omega_boundaries]
    J --> K[Итерации Ньютона: residuals, jacobian_dense]
    K -- Converged --> L[argument обрезается к 0,1]
    K -- не сходится --> M[Код ошибки в result_code]

    H1 --> N[build_result]
    H2 --> N
    L --> N
    M --> N
    N --> O[Выход: rachford_rice_result_t x, y, vapor_split]
```

### 3.2. Пошаговое описание логики полного цикла

1. **Конструирование.** Вызывающий код (PT-flash) определяет, что смесь двухфазна, и создаёт `rachford_rice2_t(this, P, T)`. Конструктор предподсчитывает `K_values` один раз через `fluid->get_K_values(P, T)` — в итерациях солвера `K_i` фиксированы (линеаризация задачи по `ω` только).
2. **Быстрая проверка вырожденности.** `solve_physical_constrained` вызывает `try_nonphysical_solve`: если все `K_i < 1` — жидкость (`ω = 0`); если все `K_i > 1` — пар (`ω = 1`); иначе проверяются знаки невязок на границах `f(0)`, `f(1)`. Если корень найден без итераций — возвращается готовый `fixed_solver_result_t<1>` с `result_code = Converged`.
3. **Численный solve.** Для двухфазного случая `solve()` настраивает `fixed_solver_parameters_t<1, 0, golden_section_search>`: ограничения `[minimum, maximum] = get_omega_boundaries()` (интервал между ближайшими полюсами `f`), `argument_increment_norm = 1e-10`, `line_search_fail_action = TreatAsFail`, `line_search.iteration_count = 100`; начальное приближение `0.5` либо `vapor_fraction_initial`. Запуск `fixed_newton_raphson<1>::solve_dense`.
4. **Постобработка.** `build_result(ω)` строит составы фаз: при `ω ≥ 1` — `y = z`, `x_i = z_i / K_i^{dew}`; при `ω ≤ 0` — `x = z`, `y_i = K_i^{bub} z_i`; иначе — `rr_calc_compositions(ω, z, K)`.
5. **Выход.** Потребитель (например, `build_twophase_result2`) использует `rachford_rice_result_t` для формирования полного результата flash-расчёта.

### 3.3. Пошаговая реализация методов

#### 3.3.1. Вспомогательные функции

**`rr_equation(split, molar_fraction, K_values)` — невязка `f(ω)`**

1. Инициализирует аккумулятор `result = 0`.
2. Одним циклом проходит все компоненты `i = 0..n-1`.
3. Для компонента с `z_i != 0` добавляет слагаемое `z_i (K_i − 1) / (1 + ω (K_i − 1))`; компоненты с `z_i == 0` пропускаются (их вклад тождественно равен нулю, а пропуск защищает от порчи суммы при `K_i = 0` или NaN в `K_i` у «мёртвых» компонентов).
4. Возвращает `result`. Сложность `O(n)`, аллокаций нет.

**`rr_derivative(split, molar_fraction, K_values)` — производная `f'(ω)`**

1. Аналогично невязке проходит по компонентам, пропуская `z_i == 0`.
2. Числитель: `numerator = −z_i (K_i − 1)²` (аналитическая производная слагаемого).
3. Знаменатель: `denumerator_sqrt = 1 + ω (K_i − 1)`; если `|denumerator_sqrt| < eps` (`eps = 1e-8`), заменяется на `eps * pseudo_sgn(denumerator_sqrt)` — клампинг вблизи полюса `ω_pole = 1 / (1 − K_i)`, где `f` терпит разрыв, а `f'` неограниченно растёт (`pseudo_sgn` сохраняет знак нуля, чтобы не превратить кламп в модуль).
4. Знаменатель возводится в квадрат: `denumerator = sqr(denumerator_sqrt)`; слагаемое `numerator / denumerator` накапливается в `result`.
5. Возвращает `result`. Итог: `f'(ω)` ограничена снизу по модулю вблизи полюсов значением `~z_i (K_i−1)² / eps²` — это сдерживает ньютоновский шаг `Δω = −f/f'` от взрывного роста, но делает градиент искусственно «плоским» у полюса (см. раздел 4).

**`rr_calc_compositions(split, molar_fraction, K_values, normalize_compositions)` — составы фаз**

1. Создаёт векторы `x`, `y` размерности `n`.
2. Для `z_i != 0`: `x_i = z_i / (1 + ω (K_i − 1))`, `y_i = K_i x_i`. Для `z_i == 0`: `x_i = y_i = 0`.
3. Если `normalize_compositions == true` — вызывает `normalize_concentration(x)` и `normalize_concentration(y)` (нормировка сумм к 1; в вызовах из RR-модуля флаг по умолчанию `false`).
4. Возвращает `std::make_pair(std::move(x), std::move(y))`.

**`calc_omega_extrapolation(fluid, P, T)` — legacy-экстраполяция (помечена `// TODO: Удалить эту бестолочь`)**

1. Локальная лямбда `calc_omega_simple(P, T)` создаёт `rachford_rice2_t rr(fluid, P, T)`, вызывает `rr.solve()` и возвращает `rr_solver_result.argument` (код сходимости не проверяется).
2. Считает `P_bubble = fluid->get_bubble_point_at_given_temperature(T)` и `P_dew = fluid->get_dew_point_at_given_temperature(T)`.
3. Если `P > P_bubble` (давление выше давления кипения — RR-корень уже вне физической области, солвер работает за границей): берёт симметричную разностную производную `dω/dP` в точке `P_bubble` с шагом `dp = P_bubble * 1e-4` (два solve: `P_bubble ± dp`) и экстраполирует `ω = sqrt(sqrt(P − P_bubble)) * dω/dP` — степенная аппроксимация квадратного корня, учитывающая поведение `ω(P)` вблизи точки кипения.
4. Иначе возвращает `calc_omega_simple(P, T)` (ветка для `P < P_dew` закомментирована).
5. Используется только в `uv_flash.cpp` как внутренняя оценка `ω` для UV-flash; в PT-flash не участвует.

#### 3.3.2. Методы класса `rachford_rice2_t`

**Конструкторы**

* `rachford_rice2_t(fluid, pressure, temperature, vapor_fraction_initial = NaN)`: инициализирует список полей и в инициализаторе вызывает `fluid->get_K_values(pressure, temperature)`, запоминая результат в `K_values`; `pressure`, `temperature` сохраняются как есть.
* `rachford_rice2_t(fluid, K_values, vapor_fraction_initial = NaN)`: копирует заданный вектор `K_values` без вызова `get_K_values`; `pressure` и `temperature` инициализируются `quiet_NaN()` — это сигнал «термобарические условия неизвестны», который позже детектируется в `build_result`.

**`residuals(split)`** — реализация контракта `fixed_system_t<1>`: берёт `fluid->get_molar_fraction()` и делегирует `rr_equation(split, molar_fraction, K_values)`. Состояние не кэширует — каждый вызов солвера пересчитывает невязку «с нуля» (детерминированно и потокобезопасно в рамках одного объекта).

**`jacobian_dense(split)`** — аналогично: делегирование `rr_derivative(split, molar_fraction, K_values)`.

**`get_k_boundaries()`**

1. Инициализирует `minimum = std::numeric_limits<double>::max()`, `maximum = std::numeric_limits<double>::min()` (минимальное нормализованное положительное; см. замечание в разделе 4).
2. Проходит по компонентам `i = 0..get_components_count()−1`, обрабатывая только те, у которых `fluid->get_molar_fraction()[i] != 0.0`; обновляет `minimum`/`maximum` по `K_values[i]`.
3. Если ни одна пара не обновилась (все `z_i = 0` или вектор пуст), бросает `std::runtime_error("Сoncentrations are zero...")`.
4. Возвращает `std::make_pair(minimum, maximum)`.

**`get_omega_boundaries()`**

1. Деструктурирует результат `get_k_boundaries()` в `K_min`, `K_max`.
2. Если `K_min < 1` и `K_max > 1` — полюса `f(ω)` расположены по разные стороны от нуля: `ω_pole(K) = 1 / (1 − K)`. Возвращает пару `(omega_min, omega_max)`, где `omega_max = 1 / (1 − K_min) − eps_machine` (правый полюс — наименьший из полюсов при `K < 1`), `omega_min = 1 / (1 − K_max) + eps_machine` (левый полюс — наибольший отрицательный полюс при `K > 1`). Вычитание/прибавление `std::numeric_limits<double>::epsilon()` отодвигает границу от полюса на машинный эпсилон — «подход к разрыву с эпсилоном».
3. Иначе (все `K_i ≥ 1` или все `K_i ≤ 1`) возвращает `(NaN, NaN)` — ограничений нет, солвер работает без барьера (такой случай физически покрывается `try_nonphysical_solve` до входа в `solve`).

**`build_result(vapor_split)`**

1. Проверяет `std::isfinite(pressure) && std::isfinite(temperature)`; иначе бросает `std::runtime_error` с сообщением о логической ошибке — `build_result` вызван после конструктора с готовыми `K_values` (без валидных `P`, `T`), когда границы фаз невосстановимы.
2. Берёт `molar_fraction = fluid->get_molar_fraction()`; заполняет `result.vapor_split = vapor_split`.
3. Вычисляет `omega_bound = min(1, max(vapor_split, 0))` — срезка для «negative flash», чтобы при `vapor_split` вне `[0, 1]` составы считались на ближайшей границе и `x`, `y` суммарно давали 1.
4. Считает `pressure_dew = fluid->get_dew_point_at_given_temperature(temperature)` и `pressure_bubble = fluid->get_bubble_point_at_given_temperature(temperature)`.
5. Ветвление:
   * `vapor_split >= 1` (пар): `result.y = molar_fraction`; `K_values_dew_border = fluid->get_K_values(pressure_dew, temperature)`; `result.x(i) = y(i) / K_values_dew_border(i)` при `z_i != 0`, иначе `0` (защита от `0/0` при `z_i = 0, K_i = 0`).
    * `vapor_split <= 0` (жидкость): `K_values_bubble_border = fluid->get_K_values(pressure_bubble, temperature)`; `result.x = molar_fraction`; `result.y(i) = K_values_bubble_border(i) * molar_fraction(i)` для `z_i != 0`, иначе `0`.
   * `0 < vapor_split < 1`: `std::tie(result.x, result.y) = rr_calc_compositions(omega_bound, molar_fraction, K_values)` — составы по формулам распределения при корневом `K` (нормировка не включена).
6. Возвращает `result`.

**`solve(solver_analysis)`**

1. Создаёт `fixed_solver_parameters_t<1, 0, golden_section_search>` и настраивает: `constraints.relative_boundary = 1.0` (относительное ограничение шага), `argument_increment_norm = 1e-10` (критерий останова по относительному приращению `ω`), `line_search_fail_action = TreatAsFail` (неудача регулировки шага — сразу код `LineSearchFailed`), `line_search.iteration_count = 100`.
2. Определяет начальное приближение: `initial_value = 0.5`, если `vapor_fraction_initial` не конечен, иначе — заданное значение.
3. Заполняет `constraints.minimum/maximum` из `get_omega_boundaries()` и вызывает `constraints.ensure_constraints(initial_value)` — вписывание начальной точки в допустимый интервал (при `(NaN, NaN)` интервал не ограничен, точка остаётся как есть).
4. Если передан `solver_analysis` — включает диагностику: `argument_history`, `line_search_explore`, `steps`.
5. Вызывает `fixed_newton_raphson<1>::solve_dense(*this, initial_value, solver_parameters, &solver_result, solver_analysis)` — итерации Ньютона с золотым сечением; детали в чёрном ящике.
6. Возвращает `solver_result` (значение по умолчанию `fixed_solver_result_t<1>`, заполняемое солвером).

**`try_nonphysical_solve()`**

1. Получает `(k_min, k_max) = get_k_boundaries()` (может бросить `runtime_error` при нулевом составе).
2. Если `k_max < 1.0` — все компоненты «тяжёлые», смесь не испаряется: возвращает `0.0`.
3. Если `k_min > 1.0` — все компоненты «лёгкие»: возвращает `1.0`.
4. Иначе вычисляет `f0 = rr_equation(0.0, z, K)` и `f1 = rr_equation(1.0, z, K)`. Монотонность `f` (строго убывающая при `z_i > 0`) означает: `f0 > 0 && f1 > 0` — корень правее 1 → возвращает `1.0`; `f0 < 0 && f1 < 0` — корень левее 0 → возвращает `0.0`.
5. Если знаки разные — корень строго внутри `(0, 1)`, вырожденного решения нет: возвращает `NaN` (сигнал «нужен численный solve»).

**`solve_physical_constrained(solver_analysis)`**

1. `V = try_nonphysical_solve()`.
2. Если `V` не `NaN` — формирует `fixed_solver_result_t<1>` с `argument = V`, `result_code = Converged` и возвращает его без итераций (остальные поля — значения по умолчанию: `residuals_norm = 0`, `iteration_count = 0`, `score = Poor` — см. замечание в разделе 4).
3. Иначе вызывает `solve(solver_analysis)`; при `result_code == Converged` выполняет срезку `result.argument = min(1.0, max(0.0, result.argument))` и возвращает результат; при расхождении возвращает результат solve как есть (код ошибки сохраняется).

---

## 4. Численная устойчивость и краевые случаи

### 4.1. Особенности дискретной арифметики, заложенные в реализацию

* **Клампинг производной (`rr_derivative`).** Вблизи полюса `ω_pole = 1/(1 − K_i)` знаменатель `1 + ω(K_i − 1)` обращается в ноль, а `f'(ω) → −∞`. Код заменяет модуль знаменателя на `eps = 1e-8` (со знаком через `pseudo_sgn`), поэтому `|f'|` не превышает порядок `z_i (K_i−1)² / 1e-16`. Следствия: (а) ньютоновский шаг `Δω = −f/f'` у полюса затухает до `~1e-16`-масштаба — итерация «замирает» в плоском участке; (б) градиент искусственно ограничен, что снижает скорость сходимости вблизи полюсов, но исключает выброс итерации в сингулярность.
* **Границы поиска с машинным эпсилоном (`get_omega_boundaries`).** Границы отодвигаются от полюсов на `std::numeric_limits<double>::epsilon()` (`≈2.2e-16`): итерации Ньютона не могут попасть точно в полюс, но могут подойти на расстояние, где `f` уже вычисляется с тотальной потерей значащих цифр (вычитание близких чисел).
* **Критерий останова по приращению, а не по невязке.** `solve` выставляет `argument_increment_norm = 1e-10` и не задаёт `residuals_norm` (остаётся `NaN` — критерий по невязке выключен). Относительное приращение в солвере скалярного случая считается как `|Δω| / max(1, |ω|)`; порог `1e-10` на 4 порядка выше машинного эпсилона `2.2e-16`, поэтому достижим без «упирания» в предельную точность double. Если шаг упирается в клампинг производной и `Δω` становится меньше порога, солвер объявляет сходимость (`Converged`) при возможно большой невязке — это осознанный компромисс: детерминированный выход вместо зацикливания.
* **Пропуск компонентов с `z_i == 0`.** Во всех суммах (`rr_equation`, `rr_derivative`, `rr_calc_compositions`, `get_k_boundaries`) компоненты с нулевой долей исключены: их слагаемое тождественно ноль, а вычисление при `K_i = 0` или `K_i = NaN` («мёртвые» компоненты БД) испортило бы сумму произведением `0 * inf` / `0 * NaN`.
* **Инициализация `maximum = std::numeric_limits<double>::min()` в `get_k_boundaries`.** Это минимальное положительное нормализованное число (`≈2.2e-308`), а не «наименьшее возможное». Для физически корректных `K_i > 0` это безопасно (любое `K_i > 2.2e-308` увеличит `maximum`), но при `K_i ∈ (0, 2.2e-308)` или отрицательных `K_i` (нефизичные EOS-вырождения) `maximum` останется завышенно-малым. В ревью зафиксировано решение: считать инициализацию по `min()` допустимой, т.к. сравнение идёт с положительными `K_i`.
* **Деление `y_i / K_i^{dew}` в `build_result`.** Проверено только `z_i != 0`; при `K_i^{dew} → 0` (компонент полностью уходит в пар на границе росы) получается `inf`/`NaN` в `x_i` — известный дефект, вынесенный в раздел 2 ревью («Надо проанализировать»).
* **`score = Poor` у вырожденного результата.** `solve_physical_constrained` при быстром возврате `ω = 0/1` возвращает `fixed_solver_result_t<1>` со значениями по умолчанию: `score = Poor` (инициализация структуры), `residuals_norm = 0`, `iteration_count = 0`. Потребитель должен ориентироваться на `result_code == Converged` и `argument`, а не на `score`.
* **Плоские участки и монотонность.** `f(ω)` строго монотонно убывает по `ω` при всех `z_i > 0` (каждое слагаемое монотонно убывает), поэтому корень единственный, а знаковая логика `try_nonphysical_solve` (`f0`, `f1` одного знака ⇒ корень вне `(0,1)`) математически корректна; потеря монотонности возможна только из-за переполнения/NaN в `K_i`.

### 4.2. Таблица вырожденных сценариев

| # | Сценарий | Где возникает | Реакция модуля |
| :-- | :--- | :--- | :--- |
| 1 | Все `K_i < 1` (смесь нелетуча) | `try_nonphysical_solve` | Возврат `ω = 0.0`, `result_code = Converged` без итераций |
| 2 | Все `K_i > 1` (смесь полностью летуча) | `try_nonphysical_solve` | Возврат `ω = 1.0`, `result_code = Converged` без итераций |
| 3 | `f(0)` и `f(1)` одного знака (корень вне `[0,1]`) | `try_nonphysical_solve` | Возврат `0.0` / `1.0` по знаку невязок, без итераций |
| 4 | Все `z_i = 0` (пустой состав) | `get_k_boundaries` | `std::runtime_error("Сoncentrations are zero...")` |
| 5 | `K_min ≥ 1` или `K_max ≤ 1` (полюса с одной стороны) | `get_omega_boundaries` | Границы `(NaN, NaN)`: солвер без ограничений (сценарий покрыт `try_nonphysical_solve`) |
| 6 | Подход к полюсу `1 + ω(K_i−1) → 0` | `rr_derivative` | Клампинг знаменателя на `eps = 1e-8` со знаком; шаг Ньютона затухает, итерация не выбрасывается в сингулярность |
| 7 | `K_i = 1` (компонент не разделяется) | `rr_equation`, `rr_derivative` | Слагаемое тождественно `0` (`K_i − 1 = 0`), на невязку и производную не влияет |
| 8 | `z_i = 0` при любом `K_i` (в т.ч. `K_i = 0`, `NaN`) | все суммы | Компонент пропускается: `0 * inf` / `0 * NaN` не портит результат |
| 9 | `ω` вышел за `[0, 1]` при сходимости | `solve_physical_constrained` | Срезка `argument = clamp(ω, 0, 1)` |
| 10 | `ω < 0` или `ω > 1` в `build_result` (negative flash) | `build_result` | Составы считаются на `omega_bound = clamp(vapor_split, 0, 1)`, суммы `x`, `y` стремятся к 1 |
| 11 | `build_result` после конструктора с готовыми `K_values` (`P = T = NaN`) | `build_result` | `std::runtime_error` с диагностическим сообщением о логической ошибке вызова |
| 12 | `z_i = 0` и `K_i^{dew} = 0` на границе росы | `build_result` | Ветка `z_i != 0` не выполняется, `x_i = 0`; но при `z_i != 0`, `K_i^{dew} → 0` — деление на ноль, `inf`/`NaN` в `x_i` (известный дефект) |
| 13 | Неудача регулировки шага (золотое сечение не нашла спуск) | `fixed_newton_raphson<1>` при `line_search_fail_action = TreatAsFail` | `result_code = LineSearchFailed`, расчёт прекращён; `solve_physical_constrained` не срезает аргумент и возвращает код как есть |
| 14 | NaN/Inf в невязке на итерации | `fixed_newton_raphson<1>` (чёрный ящик) | `result_code = NumericalNanValues`, `score = Error`; в `rr_equation` NaN возможен только от нефизичных `K_i` от `fluid_t` |
| 15 | Нулевой/микроскопический шаг (`Δω < 1e-10`) | критерий `argument_increment_norm` | `Converged` с `argument_increment_criteria = true`; при клампинге производной возможно достижение порога при заметной невязке |
| 16 | Лимит итераций (`iteration_count = 100` для line search; общий лимит солвера) | `fixed_newton_raphson<1>` | `NotConverged`, `score = Poor` (или ниже по числу итераций); вызывающий код PT-flash бросает `crashdump_and_throw` |
| 17 | `P ≤ 0`, `T ≤ 0` | вне модуля | Ответственность `fluid_t::get_K_values`; RR-модуль получает уже посчитанные `K_i` и их не валидирует |

### 4.3. Замечания по поведению за пределами `[0, 1]`

Численный `solve` не ограничен интервалом `[0, 1]` жёстко: `get_omega_boundaries` отодвигает только полюса `f`, а физический диапазон обеспечивается двумя механизмами — (а) `try_nonphysical_solve` отсекает однофазные случаи до итераций; (б) срезка `clamp(0, 1)` после сходимости в `solve_physical_constrained`. Прямой вызов `solve()` (как в PT-flash `flash_unsafe`) полагается на предварительную фильтрацию фазового состояния (`is_liquid_only` / `is_vapor_only`) вызывающим кодом.

---

## 5. Описание теста сходимости

Тест сходимости: `testing/RachfordRiceConvergence.cpp` (подключается в `testing/testing_main.cpp` и в `TESTING_SOURCE`/`TESTING_HEADERS` файла `CMakeLists.txt`).

### 5.1. Цель

Проверить, что итерационный контур `rachford_rice2_t::solve()` / `solve_physical_constrained()` (метод Ньютона–Рафсона с регулировкой шага золотого сечения) сходится к корню уравнения Рачфорда–Райса на двухфазных смесях с известным аналитическим (или заранее вычисленным эталонным) значением доли отгона `ω`, и что результат удовлетворяет контракту `fixed_solver_result_t<1>`.

### 5.2. Организация теста

**Фикстура.** Тест строится по образцу `testing/test_rachford_physical_constrained.h`: helper создаёт флюид Рауля–Дальтона из перечня компонентов и состава `z`, затем `rachford_rice2_t` с явным вектором `K_values` (второй конструктор, `P = T = NaN`), что делает расчёт детерминированным и независимым от модели Антуана.

**Проверяемые свойства (на каждый набор `(z, K)`):**

1. **Факт сходимости:** `result.result_code == numerical_result_code_t::Converged`.
2. **Точность корня:** `result.argument` близок к эталонному `ω` (например, для бинарной смеси с `K = [K1, K2]` корень находится аналитически из квадратного уравнения, сводящегося к `f(ω) = 0`), с допуском не хуже выставленного в `solve` критерия `argument_increment_norm = 1e-10` (практический допуск `EXPECT_NEAR` — порядка `1e-8`, с учётом клампинга производной).
3. **Монотонность сходимости (при включённой аналитике):** при передаче `fixed_solver_result_analysis_t<1>` заполняются `argument_history` и `steps`; последовательность невязок `|f(ω_k)|` по итерациям не возрастает, `residuals_norm` в итоге мала.
4. **Лимит итераций:** `result.iteration_count` не превышает разумный порог (деградация сходимости вблизи полюсов выявляется именно по числу итераций и по `score`: `Excellent..Poor`).
5. **Физичность результата:** для `solve_physical_constrained` — `0 ≤ result.argument ≤ 1` (срезка), а для вырожденных входов (`K` одного знака относительно 1) — быстрый путь без итераций (`iteration_count == 0`, `argument == 0.0` или `1.0`).

### 5.3. Наборы данных

| Набор | `(z, K)` | Ожидаемое поведение |
| :--- | :--- | :--- |
| Бинарная двухфазная смесь | `z = [0.3, 0.7]`, `K = [0.3, 3.0]` | Численный solve, корень внутри `(0, 1)`, сходимость |
| Смесь с широким разбросом `K` | `K_min ≪ 1 ≪ K_max` (полярные `K` близко к границам `[0,1]`) | Сходимость с учётом клампинга `f'`; контроль `iteration_count` |
| Вырожденный набор | все `K < 1` или все `K > 1` | Быстрый возврат `0.0` / `1.0` без итераций |
| Начальное приближение | `vapor_fraction_initial` близко к корню и далеко от него | Сходимость в обоих случаях (устойчивость к старту) |

### 5.4. Критерии приёмки

* Все `TEST(...)`-кейсы зелёные при `RUN_ALL_TESTS()`.
* Ни один набор не приводит к `LineSearchFailed` / `NumericalNanValues` на физически корректных входах.
* Расхождение `argument` с эталоном не превышает допуск фикстуры на всех наборах.