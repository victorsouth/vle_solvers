# Архитектура внедрения `rachford_rice_bisection_t`

Документ описывает архитектурные соображения по внедрению солвера Речфорда–Райса на методе бисекции/секущих как **отдельного класса** `rachford_rice_bisection_t`, не дублируя общий функционал с `rachford_rice2_t` (Ньютон–Рафсон). Связанные документы: `3-RR-busines-logic.md` (бизнес-логика, в т.ч. §5 — раздельные методы и переиспользуемая логика), `4-RR-architect.md` (архитектура текущего `rachford_rice2_t`).

## 1. Постановка задачи

1. Метод бисекции/секущих (на базе `fixed_bisectional<1>` из `fixed_solvers`) должен стать отдельным классом `rachford_rice_bisection_t`.
2. **Запрет на копипаст:** общий функционал (невязка, границы, вырожденные случаи, постобработка) не дублируется между двумя солверами, а выделяется в общий код.
3. Должен быть определён сценарий «Ньютон не сошёлся → бисекция».
4. Клиентский код (PT-flash, UV-flash, тесты) должен получать новый солвер безболезненно.

## 2. Что именно является общим (инвентаризация)

Из анализа `rachford_rice.h/.cpp` и §5 бизнес-логики («Переиспользуемая логика») общий слой — это:

| Функционал | Текущее место | Потребитель |
| :--- | :--- | :--- |
| Невязка $r(\omega)$ | `rr_equation` (free) | Ньютон (`residuals`), бисекция |
| Границы $[K_{min}, K_{max}]$ | `get_k_boundaries()` | Ньютон (через omega-границы), бисекция (сжатие отрезка) |
| Границы $\omega$ между полюсами | `get_omega_boundaries()` | Ньютон (ограничения решателя), бисекция (отрезок локализации) |
| Вырожденные случаи $V=0/V=1$ | `try_nonphysical_solve()` | Оба солвера (быстрый путь до итераций) |
| Постобработка $x_i, y_i$ | `build_result()`, `rr_calc_compositions` | Оба солвера |
| Состояние задачи (`fluid`, `K_values`, `P`, `T`, `vapor_fraction_initial`) | приватные поля `rachford_rice2_t` | Оба солвера |
| Срезка в $[0, 1]$ | `solve_physical_constrained()` | Ньютон (нужна); бисекции не нужна по построению |

**Не общее (раздельно по п. 5 бизнес-логики):** итерационный цикл, критерии сходимости, обработка неудачи, якобиан (только Ньютон).

## 3. Выделение общего кода: три варианта

### Вариант A: базовый класс `rachford_rice_base_t` (рекомендуемый)

Общее состояние и аналитика выносятся в базовый класс; солверы наследуются и добавляют только свою численную стратегию.

```cpp
/// @brief Общее состояние и аналитика задачи Речфорда-Райса
/// (невязка, границы, вырожденные случаи, постобработка)
class rachford_rice_base_t {
protected:
    /// @brief Параметры потока
    const fluid_t* fluid;
    /// @brief Константы равновесия, предподсчитанные по начальным термобарическим-условиям
    Eigen::VectorXd K_values;
    /// @brief Давление (NaN, если задан внешний вектор K_values)
    double pressure;
    /// @brief Температура (NaN, если задан внешний вектор K_values)
    double temperature;
public:
    /// @brief Запоминает флюид, термобарические условия. Предподсчитывает K_values
    rachford_rice_base_t(const fluid_t* fluid, double pressure, double temperature);
    /// @brief Запоминает флюид и заданный вектор K_i. Не вызывает get_K_values.
    rachford_rice_base_t(const fluid_t* fluid, const Eigen::VectorXd& K_values);

    /// @brief Невязка уравнения Речфорда-Райса для заданной доли отгона
    double residuals(double split) const;
    /// @brief Пара [минимальная К, максимальная К] по компонентам с z_i != 0
    std::pair<double, double> get_k_boundaries() const;
    /// @brief Границы omega между ближайшими полюсами; (NaN, NaN) если K_i по одну сторону от 1
    std::pair<double, double> get_omega_boundaries() const;
    /// @brief Вырожденное решение V=0/V=1 без итераций; NaN, если возможен двухфазный корень
    double try_nonphysical_solve() const;
    /// @brief Результат расчёта для заданной доли отгона
    rachford_rice_result_t build_result(double vapor_split) const;
};

/// @brief Солвер Речфорда-Райса: метод Ньютона-Рафсона
class rachford_rice_newton_t : public rachford_rice_base_t, public fixed_system_t<1> {
public:
    // ... как rachford_rice2_t: solve(), solve_physical_constrained(),
    //     residuals()/jacobian_dense() — адаптеры fixed_system_t
};

/// @brief Солвер Речфорда-Райса: метод бисекции/секущих
/// Наследует fixed_system_t<1>, так как fixed_bisectional::solve()
/// принимает систему уравнений; jacobian_dense не реализует —
/// бисекции якобиан не нужен
class rachford_rice_bisection_t : public rachford_rice_base_t, public fixed_system_t<1> {
public:
    // ... solve() на fixed_bisectional<1>; residuals() — из rachford_rice_base_t
};
```

**Плюсы:**
* состояние задачи и вся аналитика (`get_k_boundaries`, `get_omega_boundaries`, `try_nonphysical_solve`, `build_result`) — в одном месте, единственная реализация;
* `rachford_rice_newton_t` дополнительно наследуется от `fixed_system_t<1>` — контракт солвера остаётся у Ньютона, бисекция его не «тянет»;
* клиентский код меняется минимально (см. §6).

**Минусы/риски:**
* множественное наследование (`rachford_rice_base_t` + `fixed_system_t<1>`) у ньютоновского солвера — допустимо, так как `fixed_system_t` не имеет общего предка с базой;
* переименование `rachford_rice2_t` → `rachford_rice_newton_t` затрагивает клиентский код (см. §6.2, вариант с alias).

### Вариант B: композиция — общий объект `rachford_rice_context_t`

Общее оформляется как отдельный объект-контекст, солверы хранят его по ссылке/значению:

```cpp
class rachford_rice_bisection_t {
    const rachford_rice_context_t& context;   // состояние + аналитика
public:
    fixed_solver_result_t<1> solve() const;
};
```

**Плюсы:** явное разделение «данные/аналитика» и «стратегия решения», без множественного наследования.
**Минусы:** клиентскому коду приходится создавать и контекст, и солвер — два объекта вместо одного; больше шума в вызывающем коде.

### Вариант C: free-функции + доработка `rachford_rice2_t` флагом метода

Оставить один класс, добавить метод `solve_bisection()`.

**Отвергается:** нарушает требование «бисекция — отдельный класс» и смешивает две бизнес-сущности в одном типе (нарушение SRP и принцип раздельности методов из §5 бизнес-логики).

**Выбор: вариант A** — он даёт единый источник общего кода при минимальных изменениях клиентского кода.

## 4. Сигнатура `rachford_rice_bisection_t` (предлагаемая)

```cpp
/// @brief Солвер Речфорда-Райса: метод бисекции/секущих
/// Гарантирует корень на отрезке локализации; якобиан не используется
class rachford_rice_bisection_t : public rachford_rice_base_t {
private:
    /// @brief Начальное значение доли отгона (для Combined-стратегии)
    double vapor_fraction_initial;
public:
    /// @brief Запоминает флюид, термобарические условия. Предподсчитывает K_values
    rachford_rice_bisection_t(const fluid_t* fluid, double pressure, double temperature,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Запоминает флюид и заданный вектор K_i. Не вызывает get_K_values.
    rachford_rice_bisection_t(const fluid_t* fluid,
        const Eigen::VectorXd& K_values,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());

    /// @brief Решение уравнения Речфорда-Райса бисекцией/секущими
    /// @return Результат fixed_bisectional: argument, result_code, reached_precision
    fixed_bisection_result_t<1> solve(
        fixed_bisection_result_analysis_t<1>* analysis = nullptr);

    /// @brief Решение с быстрым возвратом вырожденных V=0/V=1
    /// @return 0.0, 1.0 или NaN, если двухфазный корень возможен.
    double try_nonphysical_solve() const;
};
```

Особенности реализации (соответствуют §5.2 бизнес-логики):

* `solve()` **не настраивается под RR вручную** — отрезок локализации строится из `get_omega_boundaries()` (сжатие до полюсов с эпсилоном), в `fixed_bisectional_parameters_t` заполняются `argument_limit_min/max`;
* `solution_type` — настраиваемый параметр (`Bisection` / `Secant` / `Combined`); для RR рекомендуется `Combined` с `use_Illinois = true`;
* **наследует `fixed_system_t<1>`** — не из-за якобиана (он не нужен), а потому что `fixed_bisectional<1>::solve()` принимает `fixed_system_t<Dimension>&`; `residuals()` делегирует `rachford_rice_base_t::residuals()`, `jacobian_dense()` не вызывается бисекцией; отдельный адаптер-обёртка не нужен;
* критерии сходимости — свои (`argument_precision`, `residual_precision`), не общие с Ньютоном.

## 5. Сценарий «Ньютон не сошёлся → бисекция»

### 5.1 Где живёт сценарий

Сценарий — это **бизнес-решение о порядке применения методов**, а не часть каждого солвера. Два варианта размещения:

**Вариант 1 (рекомендуемый): оркестратор `rachford_rice_solver_t`**

```cpp
/// @brief Оркестратор выбора численного метода решения Речфорда-Райса.
/// Инкапсулирует правило: сначала Ньютон, при расхождении — бисекция.
class rachford_rice_solver_t {
private:
    /// @brief Основной метод — Ньютон-Рафсон
    rachford_rice_newton_t newton;
    /// @brief Резервный метод — бисекция/секущие; создаётся лениво
    /// только при расхождении Ньютона, в типовом сценарии не тратит память
    std::unique_ptr<rachford_rice_bisection_t> bisection;
public:
    rachford_rice_solver_t(const fluid_t* fluid, double pressure, double temperature,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());

    /// @brief Решение RR: Ньютон, при Unconverged — бисекция на отрезке локализации
    /// @return Результат сошёлся ли; result_code и argument последнего успешного метода
    fixed_solver_result_t<1> solve(fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);

    /// @brief Результат для заданной доли отгона (общая постобработка)
    rachford_rice_result_t build_result(double vapor_split) const;
};
```

Логика `solve()` оркестратора:

```
1. try_nonphysical_solve()          ← общий быстрый путь (база)
      ├─ ω = 0 / ω = 1 → Converged, итерации не нужны
      └─ NaN → двухфаза
2. newton.solve()
      ├─ Converged → clipping в [0, 1] → результат
      └─ не сошёлся → bisection->solve()
                          ├─ Converged → результат (отрезок локализации)
                          └─ не сошёлся → исходный код неудачи
3. build_result(argument) — без изменений
```

### Вариант 1-альтернатива: оркестратор без `unique_ptr` — владение контекстом, солверы с `const rachford_rice_context_t&`

Развитие **варианта B (§3)**: оркестратор владеет единственным объектом `rachford_rice_context_t` (всё состояние и аналитика — невязка, границы, вырожденные случаи, постобработка), а оба солвера хранят его **константную ссылку** и всегда конструируются как members. Отличие от варианта 1:

* нет `unique_ptr` и ленивого создания бисекции — оба солвера создаются в конструкторе оркестратора, ветвление «создать ли резерв» отсутствует;
* **минимум дополнительных аллокаций**: единственная аллокация в оркестраторе — вектор `K_values` внутри контекста (она есть в любом варианте); солверы — тривиальные объекты, хранящие ссылку и скаляр `vapor_fraction_initial`;
* нет проверок на `nullptr` и нет кода владения — оркестратор меньше варианта 1.

**Требование к времени жизни:** солверы хранят `const rachford_rice_context_t&`, поэтому оркестратор нельзя перемещать и копировать (иначе ссылки «повиснут» или будут перепривязаны к чужому контексту) — копирование и присваивание явно удаляются. Порядок объявления членов важен: `context` объявляется **раньше** солверов, чтобы к моменту инициализации ссылок контекст уже был сконструирован.

**Контекст (общий слой, вариант B из §3):**

```cpp
/// @brief Общее состояние и аналитика задачи Речфорда-Райса:
/// невязка, границы, вырожденные случаи, постобработка.
/// Единственный владелец K_values; солверы ссылаются на него.
class rachford_rice_context_t {
private:
    /// @brief Указатель на флюид (без владения)
    const fluid_t* fluid;
    /// @brief Константы равновесия, предподсчитанные по начальным термобарическим-условиям
    Eigen::VectorXd K_values;
    /// @brief Давление (NaN, если задан внешний вектор K_values)
    double pressure;
    /// @brief Температура (NaN, если задан внешний вектор K_values)
    double temperature;
public:
    /// @brief Запоминает флюид, термобарические условия. Предподсчитывает K_values
    rachford_rice_context_t(const fluid_t* fluid, double pressure, double temperature);
    /// @brief Запоминает флюид и заданный вектор K_i. Не вызывает get_K_values
    rachford_rice_context_t(const fluid_t* fluid, const Eigen::VectorXd& K_values);

    /// @brief Невязка уравнения Речфорда-Райса для заданной доли отгона
    double residuals(double split) const;
    /// @brief Пара [минимальная К, максимальная К] по компонентам с z_i != 0
    std::pair<double, double> get_k_boundaries() const;
    /// @brief Границы omega между ближайшими полюсами; (NaN, NaN) если K_i по одну сторону от 1
    std::pair<double, double> get_omega_boundaries() const;
    /// @brief Вырожденное решение V=0/V=1 без итераций; NaN, если возможен двухфазный корень
    double try_nonphysical_solve() const;
    /// @brief Результат расчёта для заданной доли отгона
    rachford_rice_result_t build_result(double vapor_split) const;
};
```

**Солвер Ньютона–Рафсона (контракт «сошёлся или нет»):**

```cpp
/// @brief Солвер Речфорда-Райса: метод Ньютона-Рафсона.
/// Хранит константную ссылку на контекст; якобиан — его исключительная прерогатива.
class rachford_rice_newton_t : public fixed_system_t<1> {
private:
    /// @brief Константная ссылка на общее состояние задачи (без владения)
    const rachford_rice_context_t& context;
    /// @brief Начальное значение доли отгона (NaN → 0.5 по умолчанию)
    double vapor_fraction_initial;
public:
    /// @brief Привязывается к константному контексту; не копирует флюид и K_i
    explicit rachford_rice_newton_t(const rachford_rice_context_t& context,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());

    /// @brief Решение уравнения Речфорда-Райса методом Ньютона-Рафсона
    /// @return Результат fixed_solver_result_t<1>: Converged/NotConverged + argument
    fixed_solver_result_t<1> solve(fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
    /// @brief Решение с быстрым возвратом вырожденных V=0/V=1 и срезкой argument в [0, 1]
    fixed_solver_result_t<1> solve_physical_constrained(
        fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);

    /// @brief Невязка для контракта fixed_system_t — делегирует контексту
    double residuals(const double& split) override;
    /// @brief Аналитический якобиан (только Ньютон; защита от полюса, §4.2 бизнес-логики)
    double jacobian_dense(const double& split) override;
};
```

**Солвер бисекции/секущих (контракт «корень на отрезке локализации»):**

```cpp
/// @brief Солвер Речфорда-Райса: метод бисекции/секущих.
/// Хранит константную ссылку на контекст; якобиан не используется.
class rachford_rice_bisection_t : public fixed_system_t<1> {
private:
    /// @brief Константная ссылка на общее состояние задачи (без владения)
    const rachford_rice_context_t& context;
    /// @brief Начальное значение доли отгона (для Combined-стратегии)
    double vapor_fraction_initial;
public:
    /// @brief Привязывается к константному контексту; не копирует флюид и K_i
    explicit rachford_rice_bisection_t(const rachford_rice_context_t& context,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());

    /// @brief Решение уравнения Речфорда-Райса бисекцией/секущими
    /// @return Результат fixed_bisectional: argument, result_code, reached_precision
    fixed_bisection_result_t<1> solve(
        fixed_bisection_result_analysis_t<1>* analysis = nullptr);

    /// @brief Невязка для контракта fixed_system_t — делегирует контексту
    double residuals(const double& split) override;
    /// @brief Бисекция якобиан не вызывает; реализация бросает std::logic_error
    double jacobian_dense(const double& split) override;
};
```

**Оркестратор без `unique_ptr`:**

```cpp
/// @brief Оркестратор выбора численного метода решения Речфорда-Райса.
/// Владеет контекстом и обоими солверами; правило: сначала Ньютон,
/// при расхождении — бисекция. Не аллоцирует ничего сверх K_values контекста.
class rachford_rice_solver_t {
private:
    /// @brief Общее состояние задачи — объявлен раньше солверов (инициализация ссылок)
    rachford_rice_context_t context;
    /// @brief Основной метод — Ньютон-Рафсон, привязан к context по ссылке
    rachford_rice_newton_t newton;
    /// @brief Резервный метод — бисекция/секущие, привязан к context по ссылке;
    /// создаётся всегда, дополнительной памяти не потребляет
    rachford_rice_bisection_t bisection;
public:
    rachford_rice_solver_t(const rachford_rice_solver_t&) = delete;
    rachford_rice_solver_t& operator=(const rachford_rice_solver_t&) = delete;

    /// @brief Создаёт контекст (полный PT-flash) и привязывает к нему оба солвера
    rachford_rice_solver_t(const fluid_t* fluid, double pressure, double temperature,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());
    /// @brief Создаёт контекст с внешним вектором K_i и привязывает оба солвера
    rachford_rice_solver_t(const fluid_t* fluid,
        const Eigen::VectorXd& K_values,
        double vapor_fraction_initial = std::numeric_limits<double>::quiet_NaN());

    /// @brief Решение RR: Ньютон, при Unconverged — бисекция на отрезке локализации
    /// @return Результат сошёлся ли; result_code и argument последнего успешного метода
    fixed_solver_result_t<1> solve(fixed_solver_result_analysis_t<1>* solver_analysis = nullptr);
    /// @brief Результат для заданной доли отгона (общая постобработка через контекст)
    rachford_rice_result_t build_result(double vapor_split) const;
};
```

Логика `solve()` оркестратора — та же, что и в варианте 1 (§5.1): `try_nonphysical_solve()` → Ньютон → при неудаче бисекция → нормализация результата в `fixed_solver_result_t<1>`.

**Сравнение с вариантом 1 (`unique_ptr` + ленивая бисекция):**

| Критерий | Вариант 1 (`unique_ptr`) | Вариант 1-альтернатива (ссылки на контекст) |
| :--- | :--- | :--- |
| Аллокации | контекст + бисекция в куче (при расхождении) | только `K_values` в контексте |
| Ветвление «создать ли резерв» | есть, с проверкой `nullptr` | нет |
| Стоимость «спящего» бисекции | нулевая | размер объекта (ссылка + double) — пренебрежимо |
| Подвижность оркестратора | movable (уникальный владелец) | **нельзя перемещать/копировать** (ссылки-члены) |
| Простота кода | больше (владение, ленивая инициализация) | меньше (плоская композиция) |

Выбор между вариантами — за командой; для PT-flash/UV-flash (оркестратор создаётся на вызов и сразу используется) вариант 1-альтернатива предпочтительнее: лишняя аллокация и ветвление не дают выигрыша, а плоская композиция проще в сопровождении.

**Вариант 2: правило в клиентском коде.** Клиент сам проверяет `result_code != Converged` и вызывает бисекцию. Отвергается: правило выбора задублируется во всех клиентах (PT-flash, UV-flash), а выбор метода — единая бизнес-логика (§5.4 бизнес-логики: Ньютон по умолчанию, бисекция как резерв — значит централизация особенно важна).

### 5.2 Соотношение с `solve_physical_constrained`

Существующий `solve_physical_constrained()` (Ньютон + try_nonphysical + clipping) остаётся **внутренностью** ньютоновского солвера/оркестратора. Оркестратор не смешивает методы внутри одного солвера: каждый класс реализует только свой контракт («сошёлся или нет» / «корень на отрезке»), а порядок их применения — ответственность оркестратора.

### 5.3 Аргументы в пользу оркестратора

* правило выбора метода меняется в одном месте (бизнес-логика §5.4 уже зафиксировала: Ньютон по умолчанию, бисекция как резерв — оркестратор позволяет менять стратегию без правки клиентов);
* клиентский код получает один объект вместо двух;
* тестируемость: правило «Ньютон → бисекция» проверяется отдельными тестами на оркестраторе; **каждый солвер проверяется отдельно** — у `rachford_rice_newton_t` и у `rachford_rice_bisection_t` собственные наборы тестов на их контракт («сошёлся или нет» / «корень на отрезке»), оркестраторные тесты проверяют только порядок применения и не дублируют проверки солверов.

## 6. Изменения в клиентском коде

### 6.1 Текущие клиенты (инвентаризация)

| Клиент | Текущий код | Что нужно |
| :--- | :--- | :--- |
| `fluid_rault_dalton_t::flash()` (PT-flash) | `rachford_rice2_t rr(this, P, T); rr.solve();` + проверка `Converged`, иначе crashdump | Замена на `rachford_rice_solver_t` (оркестратор) или явный выбор солвера |
| `uv_flash.cpp` (`calc_omega_extrapolation`, `uv_flash_over_RR::residuals`) | `rachford_rice2_t rr(fluid, P, T); rr.solve();` и `rr.build_result(omega)` | Замена на оркестратор (экстраполяция чувствительна к сходимости — выигрывает от деградации к бисекции) |
| `testing/test_rachford_physical_constrained.h` | `rachford_rice2_t rr(fluid.get(), K_values); rr.try_nonphysical_solve()` | Замена типа на `rachford_rice_newton_t` (или alias) |
| `testing/debug_rr_trajectory.cpp` | `rachford_rice2_t rr(fluid.get(), P, T)` | Замена типа |

### 6.2 Совместимость: alias на переходный период

Чтобы не ломать клиентов сразу, в `rachford_rice.h` на переходный период:

```cpp
/// @brief Устаревшее имя: переехало в rachford_rice_newton_t
using rachford_rice2_t = rachford_rice_newton_t;
```

Клиенты мигруют постепенно; после миграции alias удаляется.

### 6.3 Целевой клиентский код (PT-flash)

```cpp
// было:
rachford_rice2_t rr(this, pressure, temperature);
fixed_solver_result_t<1> solver_result = rr.solve();
if (solver_result.result_code != numerical_result_code_t::Converged) {
    crashdump_and_throw(...);
}
auto rr_result = rr.build_result(solver_result.argument);

// станет (оркестратор — правило «Ньютон → бисекция» инкапсулировано):
rachford_rice_solver_t rr(this, pressure, temperature);
fixed_solver_result_t<1> solver_result = rr.solve();
if (solver_result.result_code != numerical_result_code_t::Converged) {
    crashdump_and_throw(...);
}
auto rr_result = rr.build_result(solver_result.argument);
```

Форма вызова не меняется — меняется только тип. Это принципиальное свойство плана: клиенту всё равно, какой метод сошёлся; ему нужен физический результат и код сходимости.

### 6.4 Явный выбор солвера (для экспериментов и тестов)

Если клиенту нужен именно бисекционный метод (например, при экстремальных $K_i$, см. бизнес-логику §5.5):

```cpp
rachford_rice_bisection_t rr(this, pressure, temperature);
auto result = rr.solve();   // fixed_bisection_result_t<1>
auto rr_result = rr.build_result(result.argument);
```

## 7. Открытые вопросы

### 7.1 Итест сходимости: три случая (Ньютон, бисекция, оркестратор)

В бизнес-логике (§6 `3-RR-busines-logic.md`) зафиксирован постоянный итест сходимости `RachfordRiceDev.AnalyzesNewtonRaphsonConvergence` (`testing/RachfordRiceConvergence.cpp`): проблемный состав из `fluid_rault_dalton_t_flash_failed.xml` (10 компонентов, следовые на 14 порядков; $P = 5.95236297532545752\text{e}{+}05$, $T = 1.39001595291202648\text{e}{+}02$), единственная проверка — `result_code == Converged`, дамп истории шагов в `rr_convergence_research/` до Assert. После внедрения новых типов тест тиражируется на **три случая** — каждый проверяет только свой контракт (принцип из §5.3: солверы не знают друг о друге):

| Случай | Тестируемый тип | Что фиксирует тест |
| :--- | :--- | :--- |
| 1. Ньютон–Рафсон | `rachford_rice_newton_t::solve()` | Ньютон сходится на проблемном составе (регрессионная защита существующего кейса) |
| 2. Бисекция/секущие | `rachford_rice_bisection_t::solve()` | Бисекция на отрезке локализации находит корень на тех же данных (гарантия сходимости интервального метода) |
| 3. Оркестратор | `rachford_rice_solver_t::solve()` | На тех же данных оркестратор возвращает `Converged` (какой бы метод ни сработал — клиенту всё равно, см. §6.3) |

Требования к реализации трёх случаев:

* **общие входные данные** (состав, ТУ) выносятся в helper-фикстуру (по правилам AGENTS.md — повторяющиеся длинные тестовые данные в helper), три теста используют её;
* каждый тест — отдельный `TEST(Suite, Case)` со своим SUT-суитом (`RachfordRiceNewton` / `RachfordRiceBisection` / `RachfordRiceSolver`) и секциями `Arrange / Act / Assert`;
* диагностика сходимости (дамп истории шагов) сохраняется для всех трёх случаев — при регрессии сходимости отчёт по шагам нужен для каждого метода отдельно;
* оркестраторный тест **не проверяет**, какой метод сработал (это не его контракт по §5.3) — только итоговый `Converged`; проверка порядка применения «Ньютон → бисекция» — отдельный тест с конфигурацией, гарантирующей расхождение Ньютона (см. открытый вопрос 5).

### 7.2 Открытые вопросы

1. **Правило переключения Ньютон → бисекция уточнено только частично** (§5.4 бизнес-логики): зафиксировано «Ньютон по умолчанию, бисекция как резерв при неудаче». Детальный признак срабатывания резерва (код расхождения, число итераций, размах $K_{max}/K_{min}$) остаётся открытым; оркестратор реализует простейшее правило «только при `NotConverged`».
2. **Интерфейс `fixed_bisectional`:** снят — `fixed_bisectional<1>::solve()` принимает `fixed_system_t<1>&`, поэтому `rachford_rice_bisection_t` наследуется от `fixed_system_t<1>` (как и ньютоновский солвер) и передаётся в `solve()` напрямую; адаптер-обёртка и расширение `fixed_solvers` не нужны.
3. **Имя нового ньютоновского класса:** `rachford_rice_newton_t` или сохранить `rachford_rice2_t` базой-наследником? Решение за командой; в документе использован нейтральный вариант с alias.
4. **`calc_omega_extrapolation`** (помечен TODO на удаление) использует `rachford_rice2_t::solve()` — при внедрении оркестратора переносится на него же.
5. **Тестирование:** каждый солвер проверяется отдельными тестами — `rachford_rice_newton_t` (сходимость Ньютона, clipping, вырожденные случаи) и `rachford_rice_bisection_t` (сходимость бисекции на отрезке локализации, поведение при отсутствии смены знака). Дополнительно — тесты оркестратора вида `TEST(RachfordRiceSolver, FallsBackToBisection_WhenNewtonDiverges)` с конфигурацией Ньютона, гарантирующей расхождение (экстремальные $K_i$); оркестраторные тесты проверяют только порядок применения методов.
6. **Единицы результата:** `solve()` Ньютона возвращает `fixed_solver_result_t<1>`, бисекции — `fixed_bisection_result_t<1>`. Оркестратор нормализует наружу в `fixed_solver_result_t<1>` (или в общий код результата), чтобы клиент не зависел от типа солвера.
7. **CMake:** новые файлы (`rachford_rice_base.*`, `rachford_rice_bisection.*`, `rachford_rice_solver.*`) добавляются в `CMakeLists.txt` согласно правилам проекта.
8. **Выбор варианта оркестратора:** зафиксированы два варианта — с `unique_ptr` и ленивой бисекцией (вариант 1, §5.1) и без него, на владении `rachford_rice_context_t` с солверами-ссылками (вариант 1-альтернатива, §5.1). Решение за командой; клиентский код (§6.3) в обоих случаях не меняется.

## 8. Итоговая схема

```
                rachford_rice_base_t
        (состояние, невязка, границы,
         try_nonphysical_solve, build_result)
                ▲           ▲
                │           │
   rachford_rice_newton_t   rachford_rice_bisection_t
   (+ fixed_system_t<1>,    (+ fixed_system_t<1>,
    Ньютон, якобиан,         fixed_bisectional<1>,
    clipping)                отрезок локализации,
                             без якобиана)
                ▲           ▲
                └─────┬─────┘
                      │
             rachford_rice_solver_t (оркестратор)
        правило: try_nonphysical → Ньютон → (при неудаче) бисекция
                      ▲
                      │
        клиенты: fluid_rault_dalton_t::flash(), uv_flash, тесты
```

Ключевые принципы:
* **DRY:** всё общее — в `rachford_rice_base_t`, ни одной продублированной строки аналитики;
* **SRP:** каждый солвер отвечает только за свою численную стратегию; порядок применения — за оркестратором;
* **раздельность методов** (бизнес-логика §5): Ньютон и бисекция не знают друг о друге; связь возникает только на уровне оркестратора;
* **совместимость:** alias `rachford_rice2_t` и неизменяемая форма клиентского вызова.