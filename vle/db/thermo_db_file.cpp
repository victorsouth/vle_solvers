#include "../vle_solvers.h"

#include "tdb_serialize_2026_02_02.h"

namespace {

using boost::property_tree::ptree;

std::string to_json_string(const ptree& tree)
{
    std::stringstream stream;
    boost::property_tree::write_json(stream, tree);
    return stream.str();
}

const ptree& required_child(const ptree& root, const std::string& key)
{
    auto child = root.get_child_optional(key);
    if (!child) {
        throw std::runtime_error("Missing required JSON section: " + key);
    }
    return child.get();
}

/// @brief Преобразует компонент из формата дефолтной ТД-базы Amber components-2026-1.json
/// @details Этот формат задаёт базу Amber по умолчанию и отличается от пользовательского math-формата,
/// поддерживаемого serializer_2026_02_02: это массив объектов Amber без общих секций components и bip
component_properties_t read_amber_component(const ptree& node)
{
    auto get_wstring = [](const ptree& node, const std::string& key) {
        return fixed_solvers::string2wide(node.get<std::string>(key));
    };
    auto get_double = [](const ptree& node, const std::string& key) {
        return node.get<double>(key);
    };

    component_properties_t result;
    result.name = get_wstring(node, "formula");
    result.component_name = get_wstring(node, "name");
    result.CASno = get_wstring(node, "cas");
    result.molar_mass = get_double(node, "molecular_mass") / 1000.0;
    result.antoine_model.formula = antoine_formula::LnMmHgKelvin;
    result.elastic_modulus = 1.4e9;
    result.normal_boiling_temperature = get_double(node, "boiling_temperature");
    result.critical_temperature = get_double(node, "critical_temperature");
    result.critical_pressure = get_double(node, "critical_pressure") * ATMOSPHERIC_PRESSURE;
    result.acentric_factor = get_double(node, "pitzer_acentric_factor");
    result.critical_molarvolume = 1e-6 * get_double(node, "critical_molar_volume");

    const auto& antoine = required_child(node, "antoine_coefficients");
    result.antoine_model.min_bound = get_double(antoine, "Tmin");
    result.antoine_model.max_bound = get_double(antoine, "Tmax");
    result.antoine_model.extrapolation_coefficient = get_double(antoine, "extrapolation_factor");
    result.antoine_model.antoine_coefficients[0] = get_double(antoine, "A");
    result.antoine_model.antoine_coefficients[1] = get_double(antoine, "B");
    result.antoine_model.antoine_coefficients[2] = get_double(antoine, "C");

    result.heat_capacity_liquid = fixed_solvers::ranged_polynom_t<heat_capacity_coefficients_t>({
        { -std::numeric_limits<double>::infinity(),
          std::numeric_limits<double>::infinity(),
          { get_double(node, "liquid_heat_capacity") } }
    });
    result.density_liquid_20 = get_double(node, "liquid_density") * 1000.0;
    result.condensation_heat_molar = get_double(node, "condensation_heat");
    result.gas_kinetic_diameter = get_double(node, "gas_kinetic_diameter");
    result.equilibrium_energy = get_double(node, "equilibrium_energy");

    const auto& viscosity = required_child(node, "van_welzen_viscosity");
    result.viscosity_correlation.B = get_double(viscosity, "B");
    result.viscosity_correlation.T0 = get_double(viscosity, "T0");

    const auto& ideal_gas = required_child(node, "ideal gas thermodynamic properties");
    const auto& low_coefficients = required_child(ideal_gas, "lcoeff");
    const auto& high_coefficients = required_child(ideal_gas, "hcoeff");
    if (low_coefficients.size() < 7 || high_coefficients.size() < 7) {
        throw std::runtime_error("Amber thermodynamic coefficients must contain at least seven values");
    }

    thermodynamic_functions_coefficients_t low;
    thermodynamic_functions_coefficients_t high;
    low.heat_capacity = high.heat_capacity = vector<double>(5);
    auto low_it = low_coefficients.begin();
    auto high_it = high_coefficients.begin();
    for (size_t index = 0; index < 5; ++index, ++low_it, ++high_it) {
        low.heat_capacity[index] = low_it->second.get_value<double>();
        high.heat_capacity[index] = high_it->second.get_value<double>();
    }
    low.enthalpy = low_it->second.get_value<double>();
    low.entropy = std::next(low_it)->second.get_value<double>();
    high.enthalpy = high_it->second.get_value<double>();
    high.entropy = std::next(high_it)->second.get_value<double>();
    result.functions = thermodynamic_functions_t({
        { 200.0, 1000.0, low },
        { 1000.0, 6000.0, high }
    });
    return result;
}

/// @brief Загружает массив компонентов дефолтной ТД-базы Amber
/// @details BIP берутся из math-БД, поскольку формат components-2026-1.json их не содержит
thermo_db_file_data_t load_amber_components(const ptree& root)
{
    thermo_db_file_data_t result;
    result.bip = get_bip_records_global();
    for (const auto& item : root) {
        auto component = read_amber_component(item.second);
        result.components[component.name] = std::move(component);
    }
    if (result.components.empty()) {
        throw std::runtime_error("Amber component database is empty");
    }
    return result;
}

thermo_db_file_data_t load_math_components(const ptree& root)
{
    thermo_db_file_data_t result;
    result.components = serializer_2026_02_02::deserialize_from_string<components_database_t>(
        to_json_string(required_child(root, "components")));
    auto bip = root.get_child_optional("bip");
    result.bip = bip
        ? serializer_2026_02_02::deserialize_BIP_from_string(to_json_string(*bip))
        : get_bip_records_global();
    return result;
}

std::string remove_trailing_commas(const std::string& json)
{
    std::string result;
    result.reserve(json.size());
    bool in_string = false;
    bool escaped = false;
    for (size_t index = 0; index < json.size(); ++index) {
        char current = json[index];
        if (in_string) {
            result.push_back(current);
            if (escaped) {
                escaped = false;
            }
            else if (current == '\\') {
                escaped = true;
            }
            else if (current == '"') {
                in_string = false;
            }
            continue;
        }
        if (current == '"') {
            in_string = true;
            result.push_back(current);
            continue;
        }
        if (current == ',') {
            size_t next = index + 1;
            while (next < json.size() &&
                (json[next] == ' ' || json[next] == '\t' || json[next] == '\r' || json[next] == '\n'))
            {
                ++next;
            }
            if (next < json.size() && (json[next] == ']' || json[next] == '}')) {
                continue;
            }
        }
        result.push_back(current);
    }
    return result;
}

} // namespace

thermo_db_file_data_t load_thermo_db_file(const std::filesystem::path& source_path)
{
    std::ifstream input(source_path, std::ios::binary);
    if (!input) {
        throw std::runtime_error("Thermo database file does not exist: " + source_path.string());
    }

    ptree root;
    try {
        std::stringstream buffer;
        buffer << input.rdbuf();
        std::string json = remove_trailing_commas(buffer.str());
        std::stringstream stream(json);
        boost::property_tree::read_json(stream, root);
    }
    catch (const std::exception& exception) {
        throw std::runtime_error(
            "Failed to read thermo database file: " + source_path.string() + ": " + exception.what());
    }

    try {
        if (root.get_child_optional("components")) {
            return load_math_components(root);
        }
        return load_amber_components(root);
    }
    catch (const std::exception& exception) {
        throw std::runtime_error(
            "Failed to parse thermo database file: " + source_path.string() + ": " + exception.what());
    }
}
