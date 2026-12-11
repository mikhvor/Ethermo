#include "local_astra_catalog.hpp"

#include "astra_thermo.hpp"
#include "dos_report.hpp"
#include "species_catalog.hpp"
#include <algorithm>
#include <fstream>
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

void apply_local_astra_catalog(DosJob& job, const fs::path& file) {
    if (file.empty() || job.astra_user_database || job.astra_overlay_database ||
        job.astra_user_species || !supports_astra_thermo_state(job)) return;

    try {
        const auto catalog_path = dos_io_path(file);
        std::error_code error;
        const auto status = fs::symlink_status(catalog_path, error);
        if (error == std::errc::no_such_file_or_directory || (!error && !fs::exists(status))) return;
        if (error || !fs::is_regular_file(catalog_path))
            throw std::runtime_error("cannot access a regular catalog file");

        std::ifstream input(catalog_path, std::ios::binary);
        if (!input) throw std::runtime_error("cannot open catalog file");
        constexpr std::size_t limit = 1024 * 1024;
        std::string bytes(limit + 1, '\0');
        input.read(bytes.data(), static_cast<std::streamsize>(bytes.size()));
        if (input.bad() || (input.fail() && !input.eof())) throw std::runtime_error("cannot read catalog file");
        bytes.resize(static_cast<std::size_t>(input.gcount()));
        if (bytes.size() > limit) throw std::runtime_error("catalog exceeds 1 MiB");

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
        if (rows.empty()) return;

        if (job.values.empty() && job.composition_points.empty()) (void)select_astra_records(rows, job.temperature_K, true);
        auto snapshot = std::make_shared<const std::vector<Species>>(std::move(rows));
#ifdef _WIN32
        job.local_astra_catalog_sha256 = catalog_sha256(bytes);
#endif
        job.warnings.push_back("Загружено дополнение data/astra-incomp.txt. В отчёте указано, какие записи применились при температуре расчёта. Значения пользователя не проверены.");
        job.astra_user_species = std::move(snapshot);
        job.astra_overlay_database = true;
        job.installed_astra_overlay = true;
    } catch (const std::runtime_error& e) {
        throw std::runtime_error(std::string("data/astra-incomp.txt: ") + e.what());
    }
}
}
