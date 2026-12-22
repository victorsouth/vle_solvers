#pragma once

/// @brief Жидкость CH4/O2/N2 для тестов поиска индексов компонентов
static std::unique_ptr<vlelib::fluid_rault_dalton_t> create_ch4_o2_n2_fluid()
{
    std::vector<std::wstring> components{ L"CH4", L"O2", L"N2" };
    std::unique_ptr<vlelib::fluid_rault_dalton_t> result =
        components_database.create_fluid<vlelib::fluid_rault_dalton_t>(
            components, std::vector<double>{ 0.5, 0.3, 0.2 });
    return result;
}

/// @brief Индекс существующего компонента совпадает с позицией в списке
TEST(FluidGetComponentIndex, ReturnsIndex_WhenNameExists)
{
    // Arrange: смесь CH4/O2/N2
    std::unique_ptr<vlelib::fluid_rault_dalton_t> fluid = create_ch4_o2_n2_fluid();

    // Act: индекс кислорода
    size_t oxygen_index = fluid->get_component_index(L"O2");

    // Assert: O2 — второй компонент (индекс 1)
    EXPECT_EQ(oxygen_index, 1u);
}

/// @brief Отсутствующее имя компонента — исключение
TEST(FluidGetComponentIndex, Throws_WhenNameIsMissing)
{
    // Arrange: смесь CH4/O2/N2
    std::unique_ptr<vlelib::fluid_rault_dalton_t> fluid = create_ch4_o2_n2_fluid();

    // Act: поиск отсутствующего CO2
    auto find_missing = [&]() {
        fluid->get_component_index(L"CO2");
    };

    // Assert: формируется исключение
    EXPECT_THROW(find_missing(), std::logic_error);
}

/// @brief Имя первого компонента даёт нулевой индекс
TEST(FluidGetComponentIndex, ReturnsZero_WhenFirstComponent)
{
    // Arrange: смесь CH4/O2/N2
    std::unique_ptr<vlelib::fluid_rault_dalton_t> fluid = create_ch4_o2_n2_fluid();

    // Act: индекс метана
    size_t first_index = fluid->get_component_index(L"CH4");

    // Assert: CH4 — первый компонент (индекс 0)
    EXPECT_EQ(first_index, 0u);
}

/// @brief Суммирует атомы элемента при нескольких вхождениях в формуле
TEST(ChemicalFormulaCountAtoms, ReturnsSum_WhenElementOccursSeveralTimes)
{
    // Arrange: метанол, элемент H
    std::wstring formula = L"CH3OH";
    std::wstring element = L"H";

    // Act: подсчёт атомов водорода
    long hydrogen_count = vle_solvers::count_atoms(formula, element);

    // Assert: в CH3OH четыре атома H
    EXPECT_EQ(hydrogen_count, 4);
}

/// @brief Отсутствующий элемент даёт ноль
TEST(ChemicalFormulaCountAtoms, ReturnsZero_WhenElementAbsent)
{
    // Arrange: азот, элемент C
    std::wstring formula = L"N2";
    std::wstring element = L"C";

    // Act: подсчёт атомов углерода
    long carbon_count = vle_solvers::count_atoms(formula, element);

    // Assert: углерода в N2 нет
    EXPECT_EQ(carbon_count, 0);
}

/// @brief Элемент без индекса считается одним атомом
TEST(ChemicalFormulaCountAtoms, ReturnsOne_WhenNoDigit)
{
    // Arrange: CO, элемент C
    std::wstring formula = L"CO";
    std::wstring element = L"C";

    // Act: подсчёт атомов углерода
    long carbon_count = vle_solvers::count_atoms(formula, element);

    // Assert: один атом C без явного индекса
    EXPECT_EQ(carbon_count, 1);
}

/// @brief Цифровой индекс после символа задаёт число атомов
TEST(ChemicalFormulaCountAtoms, ReturnsDigitCount_WhenIndexPresent)
{
    // Arrange: метан, элемент H
    std::wstring formula = L"CH4";
    std::wstring element = L"H";

    // Act: подсчёт атомов водорода
    long hydrogen_count = vle_solvers::count_atoms(formula, element);

    // Assert: индекс 4 даёт четыре атома H
    EXPECT_EQ(hydrogen_count, 4);
}

/// @brief Двухбуквенные элементы в сложном соединении не учитываются при подсчете атомов
/// другого элемента даже при совпадении буквы
TEST(ChemicalFormulaCountAtoms, DoesNotMatchPrefix_WhenTwoLetterElement)
{
    // Arrange: гелий
    std::wstring formula = L"He";

    // Act: подсчёт H и He в одной формуле
    long hydrogen_count = vle_solvers::count_atoms(formula, L"H");
    long helium_count = vle_solvers::count_atoms(formula, L"He");

    // Assert: H не совпадает с префиксом He; He даёт один атом
    EXPECT_EQ(hydrogen_count, 0);
    EXPECT_EQ(helium_count, 1);
}
