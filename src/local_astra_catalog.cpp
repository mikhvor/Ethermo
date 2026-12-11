#include "local_astra_catalog.hpp"

#include "astra_bas.hpp"
#include "astra_thermo.hpp"
#include "dos_report.hpp"
#include "species_catalog.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#endif

namespace ethermo {
namespace fs = std::filesystem;

fs::path local_astra_catalog_path() {
    fs::path executable;
#ifdef _WIN32
    std::wstring name(32768, L'\0');
    const auto length = GetModuleFileNameW(nullptr, name.data(), static_cast<DWORD>(name.size()));
    if (length == 0 || length == name.size())
        throw std::runtime_error("data/astra-incomp.txt: cannot locate the executable");
    name.resize(length);
    executable = name;
#elif defined(__linux__)
    executable = fs::read_symlink("/proc/self/exe");
#else
    return {};
#endif
    if (!executable.is_absolute())
        throw std::runtime_error("data/astra-incomp.txt: cannot locate the executable directory");
    return executable.parent_path() / "data" / "astra-incomp.txt";
}

namespace {
bool catalog_exists(const fs::path& path) {
    std::error_code error;
    const auto status = fs::symlink_status(path, error);
    if (error == std::errc::no_such_file_or_directory || (!error && !fs::exists(status))) return false;
    if (error || !fs::is_regular_file(path)) throw std::runtime_error("cannot access a regular catalog file");
    return true;
}

std::string read_catalog(const fs::path& path) {
    std::ifstream input(path, std::ios::binary);
    if (!input) throw std::runtime_error("cannot open catalog file");
    constexpr std::size_t limit = 1024 * 1024;
    std::string bytes(limit + 1, '\0');
    input.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    if (input.bad() || (input.fail() && !input.eof())) throw std::runtime_error("cannot read catalog file");
    bytes.resize(static_cast<std::size_t>(input.gcount()));
    if (bytes.size() > limit) throw std::runtime_error("catalog exceeds 1 MiB");
    return bytes;
}

// Each N mixture must qualify on its own. Maxima select all elements needed by the immutable snapshot.
bool include_bas_composition(ElementVector& combined, const ElementVector& amounts) {
    const double hydrogen = amounts[*element_index("H")], oxygen = amounts[*element_index("O")];
    const bool water = hydrogen != 0 || oxygen != 0;
    if (water) {
        if (!(hydrogen > 0 && oxygen > 0)) return false;
        if (std::abs(hydrogen / oxygen - 2.0) > 16 * std::numeric_limits<double>::epsilon()) return false;
    }
    bool present = false;
    for (std::size_t i = 0; i < amounts.size(); ++i) {
        if (!std::isfinite(amounts[i]) || amounts[i] < 0) return false;
        if (amounts[i] == 0) continue;
        const auto symbol = element_symbols[i];
        if (symbol != "H" && symbol != "O" && symbol != "He" &&
            (water || (symbol != "Ne" && symbol != "Ar" && symbol != "Kr" && symbol != "Xe"))) return false;
        present = true;
        combined[i] = (std::max)(combined[i], amounts[i]);
    }
    return present;
}

bool bas_compositions(const DosJob& job, ElementVector& inventory) {
    if (job.composition_points.empty()) return include_bas_composition(inventory, job.elements);
    return std::all_of(job.composition_points.begin(), job.composition_points.end(), [&](const DosCompositionPoint& point) {
        return point.error.empty() && point.elements && include_bas_composition(inventory, *point.elements);
    });
}

std::vector<Species> bas_rows(const std::string& bytes, ElementVector inventory) {
    const auto h = *element_index("H"), o = *element_index("O");
    // A series may contain water and a heavier noble gas in disjoint N mixtures.
    // No point contains both, so combining their inventories must not request oxides of these gases.
    const bool separate = inventory[h] > 0 && (inventory[*element_index("Ne")] > 0 ||
        inventory[*element_index("Ar")] > 0 || inventory[*element_index("Kr")] > 0 || inventory[*element_index("Xe")] > 0);
    if (!separate) return read_astra_bas_gases(bytes, inventory);
    ElementVector water{};
    water[h] = inventory[h];
    water[o] = inventory[o];
    inventory[h] = 0;
    inventory[o] = 0;
    auto rows = read_astra_bas_gases(bytes, water);
    auto noble = read_astra_bas_gases(bytes, inventory);
    rows.insert(rows.end(), std::make_move_iterator(noble.begin()), std::make_move_iterator(noble.end()));
    return rows;
}

std::vector<Species> read_text_overlay(const std::string& bytes, const DosJob& job) {
    auto block = parse_astra_thermo_block(decode_dos_file(bytes).text, AstraRecordTerminator::end);
    if (block.terminator != AstraRecordTerminator::end)
        throw std::runtime_error("local supplement requires END, found ENDEND");
    auto& rows = block.species;
    validate_astra_overlay(rows);
    rows.erase(std::remove_if(rows.begin(), rows.end(), [&](const Species& row) {
        if (job.composition_points.empty()) return !dos_species_compatible(row.atoms,job.elements);
        return std::none_of(job.composition_points.begin(),job.composition_points.end(),[&](const DosCompositionPoint& point) {
            return point.error.empty() && point.elements && dos_species_compatible(row.atoms,*point.elements);
        });
    }), rows.end());
    if (rows.empty()) return {};

    if (job.values.empty() && job.composition_points.empty()) (void)select_astra_records(rows, job.temperature_K, true);
    return std::move(rows);
}
}


bool ionized_noble_bas_inventory(const DosJob& job, ElementVector& inventory) {
    return job.ionized && ordinary_dos_pt(job) && bas_compositions(job, inventory) &&
           inventory[*element_index("H")] == 0 && inventory[*element_index("O")] == 0;
}

void apply_local_astra_catalog(DosJob& job, const fs::path& file) {
    if (file.empty() || job.astra_user_database || job.astra_overlay_database ||
        job.astra_user_species || job.ionized_noble_bas_species || !ordinary_dos_temperature_state(job)) return;

    std::string source = job.ionized ? "ASTRA.BAS" : "data/astra-incomp.txt";
    try {
        if (job.ionized) {
            ElementVector inventory{};
            if (!ionized_noble_bas_inventory(job, inventory)) return;
            const auto path = dos_io_path(file.parent_path().parent_path() / source);
            if (!catalog_exists(path)) return;
            const auto bytes = read_catalog(path);
            auto snapshot = std::make_shared<const std::vector<Species>>(read_astra_bas_ionized_noble_gases(bytes, inventory));
#ifdef _WIN32
            job.local_astra_catalog_sha256 = catalog_sha256(bytes);
#endif
            job.local_astra_catalog_source = source;
            job.ionized_noble_bas_species = std::move(snapshot);
            return;
        }
        std::string bytes;
        std::vector<Species> rows;
        const auto text_path = dos_io_path(file);
        if (catalog_exists(text_path)) {
            bytes = read_catalog(text_path);
            rows = read_text_overlay(bytes, job);
        }
        const bool overlay = !rows.empty();
        if (!overlay) {
            source = "ASTRA.BAS";
            const auto bas_path = dos_io_path(file.parent_path().parent_path() / source);
            if (!catalog_exists(bas_path)) return;
            ElementVector inventory{};
            if (!bas_compositions(job, inventory)) {
                job.warnings.push_back("Для этого набора составов используется встроенная база NASA. Локальная ASTRA.BAS поддерживает смеси He, Ne, Ar, Kr и Xe, а также водяной пар с необязательной примесью He.");
                return;
            }
            bytes = read_catalog(bas_path);
            rows = bas_rows(bytes, inventory);
            validate_astra_user_species(rows);
            if (inventory[*element_index("H")] > 0)
                job.warnings.push_back("Для водяного пара учтены девять нейтральных газов. Конденсированные вещества из ASTRA.BAS не читались.");
        } else {
            job.warnings.push_back("Загружено дополнение data/astra-incomp.txt. В отчёте указано, какие записи применились при температуре расчёта. Значения пользователя не проверены.");
        }
        auto snapshot = std::make_shared<const std::vector<Species>>(std::move(rows));
#ifdef _WIN32
        job.local_astra_catalog_sha256 = catalog_sha256(bytes);
#endif
        job.local_astra_catalog_source = source;
        job.astra_user_species = std::move(snapshot);
        job.astra_user_database = !overlay;
        job.astra_overlay_database = overlay;
        job.installed_astra_overlay = overlay;
    } catch (const std::runtime_error& e) {
        const std::string prefix = source + ": ";
        if (std::string_view(e.what()).substr(0, prefix.size()) == prefix) throw;
        throw std::runtime_error(prefix + e.what());
    }
}
}
