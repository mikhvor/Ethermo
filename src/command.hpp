#pragma once
#include "thermo.hpp"
#include "phase_grid.hpp"
#include "transport.hpp"
#include "relaxation.hpp"
#include "species_catalog.hpp"
#include "material.hpp"
#include <optional>
#include <string>
#include <vector>
#include <variant>
#include <functional>

namespace ethermo {
inline constexpr const char* condensed_volume_warning = "Газовая фаза отсутствует; собственный объём конденсата неизвестен. Нулевой объём относится только к газу, а U без объёма конденсата является приближением.";
struct ParsedCommand { bool hp{}; Request tp; HPRequest hp_request; bool has_mass{}; MassResult mass; std::optional<TransportPairPolicy> transport; };
ParsedCommand parse_command(const std::vector<std::string>& args, const std::vector<Species>& data);
Request parse_arguments(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string command_result(const ParsedCommand& request, const std::vector<Species>& data);
// All snapshots own their data; no references survive a local imported catalog.
struct SingleSnapshot {
    ParsedCommand request;
    std::optional<Result> tp_result;
    std::optional<HPResult> hp_result;
    std::optional<TransportResult> transport;
};
struct AnalysisSnapshot {
    ParsedCommand request;
    std::optional<SeriesRequest> series_request;
    std::optional<BinaryMapRequest> map_request;
    AnalysisResult result;
};
struct CatalogUnits {
    std::string temperature{"K"}, pressure{"Pa"}, heat_capacity{"J/(mol K)"};
    std::string enthalpy{"J/mol"}, entropy{"J/(mol K)"}, gibbs_energy{"J/mol"};
    std::string nasa9_basis{"Cp/R,H/(RT),S/R"};
};
struct SpeciesCatalogEntry {
    std::string id, phase;
    ElementVector atoms{};
    int charge{};
    std::vector<std::array<double, 2>> intervals_K;
    std::string source;
    std::optional<std::string> source_url, revision;
    double p0_Pa{standard_pressure};
    CatalogUnits units;
    std::string license, reference_state, origin;
};
struct SpeciesCatalogResult {
    std::vector<Species> species;
    std::vector<SpeciesCatalogEntry> entries;
};
struct MaterialsCatalogResult { std::vector<MaterialCatalogEntry> materials; };
using CommandResult = std::variant<SingleSnapshot, AnalysisSnapshot, GridResult,
                                   RelaxResult, SpeciesCatalogResult, MaterialsCatalogResult>;
struct CommandSnapshot {
    std::string kind;
    std::string status;
    std::vector<std::string> input_args; // exact CLI inputs, when available
    std::optional<double> basis_kg;
    std::vector<std::string> warnings;
    std::vector<Species> thermodynamic_data;
    std::optional<CatalogSnapshot> imported_catalog;
    CommandResult result;
};
struct CommandOutput {
    std::string text;
    int exit_code{};
    std::optional<GridResult> grid; // existing grid UI API
    std::optional<CommandSnapshot> snapshot;
};
// Mass of an elemental CHON balance, using the same atomic weights as mass_input.
// A non-finite, negative or zero mass has no representable mass basis.
std::optional<double> element_basis_kg(const ElementVector& element_moles);
struct CommandSolvers {
    std::function<Result(const Request&, const std::vector<Species>&)> tp;
    std::function<HPResult(const HPRequest&, const std::vector<Species>&)> hp;
};
// The injection seam counts top-level calls; HP's internal TP iterations are separate.
CommandOutput execute_single_with_solvers(const ParsedCommand& request, const std::vector<Species>& data,
                                          const CommandSolvers& solvers);
CommandOutput execute_single(const ParsedCommand& request, const std::vector<Species>& data);
CommandOutput execute_command(const std::vector<std::string>& args, const std::vector<Species>& data);
std::string usage();
}
