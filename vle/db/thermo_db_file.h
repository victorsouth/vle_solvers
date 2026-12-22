#pragma once

/// @brief Содержимое внешней базы термодинамических свойств и BIP
struct thermo_db_file_data_t {
    /// @brief Свойства индивидуальных компонентов, загруженные из файла
    components_database_t components;
    /// @brief Коэффициенты бинарного взаимодействия, загруженные из файла или math-БД
    bip_records_t bip;
};

/// @brief Загружает базу из math JSON с секциями components/bip или Amber components-2026-1.json
/// @param source_path Путь к JSON-файлу
/// @details Если секция bip отсутствует, используются BIP из встроенной math-БД
thermo_db_file_data_t load_thermo_db_file(const std::filesystem::path& source_path);
