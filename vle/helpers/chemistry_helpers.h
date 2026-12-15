#pragma once

#include <cwctype>
#include <stdexcept>
#include <string>

namespace vle_solvers {
;

/// @brief Число атомов элемента в химической формуле (все вхождения)
inline long count_atoms(const std::wstring& formula, const std::wstring& element)
{
    if (element.empty()) {
        throw std::logic_error("chemical element name is empty");
    }
    long total = 0;
    size_t position = 0;
    while (position < formula.size()) {
        // Префиксы вроде n_ / i_ в именах компонентов БД пропускают до символа элемента
        if (!iswupper(formula[position])) {
            if (iswdigit(formula[position])) {
                throw std::logic_error("invalid chemical formula tokenization");
            }
            ++position;
            continue;
        }
        std::wstring token(1, formula[position]);
        ++position;
        if (position < formula.size() && iswlower(formula[position])) {
            token.push_back(formula[position]);
            ++position;
        }
        long count = 1;
        if (position < formula.size() && iswdigit(formula[position])) {
            wchar_t* end_pointer = nullptr;
            count = wcstol(formula.c_str() + position, &end_pointer, 10);
            if (end_pointer == formula.c_str() + position || count <= 0) {
                throw std::logic_error("invalid atom count in chemical formula");
            }
            position = static_cast<size_t>(end_pointer - formula.c_str());
        }
        if (token == element) {
            total += count;
        }
    }
    long result = total;
    return result;
}

}
