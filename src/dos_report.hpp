#pragma once
#include "dos_parser.hpp"
#include "phase_grid.hpp"
#include "segment_search.hpp"
#include "segment_execute.hpp"
#include "ps.hpp"
#include "vs.hpp"
#include "nozzle.hpp"
#include "nozzle_throat.hpp"
#include "nozzle_area.hpp"
#include "nozzle_frozen.hpp"
#include "shock.hpp"
#include "shock_velocity.hpp"
#include "shock_segment_search.hpp"
#include "nosol_data.hpp"
#include "empirical_mx.hpp"
#include "empirical_mx_inverse.hpp"
#include <filesystem>
#include <iosfwd>
#include <optional>
#include <map>
namespace ethermo {
struct DosNozzleSection {
    NozzleResult state;
    std::optional<double> sound_speed_m_s;
    std::optional<std::array<double,2>> throat_pressure_bracket_Pa;
    std::vector<std::string> warnings;
    std::optional<NozzleAreaResult> area_result;
    std::optional<FrozenNozzleResult> frozen_result;
    std::optional<FrozenThroatSection> frozen_throat_detail;
    bool frozen_at_temperature{};
    bool tfr_critical{};
    std::optional<double> reference_enthalpy_J;
    std::optional<FrozenTfrCriticalSection> tfr_critical_detail;
    std::optional<ThroatSoundLimits> sound_limits;
};
struct DosFreezeTemperatureInfo {
    std::optional<double> pressure_Pa, temperature_K, entropy_residual_J_per_K;
    std::optional<std::array<double,2>> pressure_bracket_Pa;
    std::vector<std::string> warnings;
};
struct AstraIntervalInfo {
    std::string species;
    double minimum_K{},maximum_K{};
    bool active{};
    std::optional<double> extrapolated_to_K;
};
struct AstraOverlayEntry { std::string species, canonical_species; double minimum_K{},maximum_K{}; bool active{}; std::string kind; };
struct DosSpeciesDataSource {
    std::string species, source;
    double minimum_K{}, maximum_K{};
    std::optional<double> extrapolated_to_K{};
};
// A single pure phase fixes the composition, but without a gas the
// requested volume cannot determine pressure in the ASTRA model.
struct DosCondensateTV {
    std::string name;
    std::string element;
    double temperature_K{}, requested_volume_m3_kg{}, moles{};
    MixtureProperties properties;
};
struct DosPoint {
    using Catalog=DosPointCatalog;
    std::size_t index{};
    std::size_t composition_index{};
    std::size_t fuel_index{};
    std::optional<double> value;
    std::optional<double> value2;
    std::optional<double> value3; // ALPHA followed by two thermodynamic coordinates.
    std::optional<double> shock_third,shock_target; // Only for varying coordinates.
    bool shock_input_error{}; // Changing the catalog cannot repair an invalid combination.
    std::optional<ElementVector> input_elements;
    std::optional<double> oxidizer_fuel_ratio;
    std::optional<CommandOutput> output;
    std::optional<DosCondensateTV> condensate_tv;
    std::optional<UVResult> uv_result;
    std::optional<PSResult> ps_result;
    std::optional<VSResult> vs_result;
    std::optional<ShockResult> shock_result;
    bool partial_shock{};
    bool partial_entropy{};
    bool partial_nozzle{};
    bool partial_mx{};
    bool partial_output() const { return partial_nozzle || partial_mx; }
    std::optional<ShockVelocityResult> shock_velocity_result;
    std::shared_ptr<ShockPressureTrace> shock_pressure_trace;
    std::optional<EmpiricalMXResult> empirical_mx_result;
    std::optional<EmpiricalMXInverseResult> empirical_mx_inverse;
    std::shared_ptr<EmpiricalMXInverseTrace> empirical_mx_inverse_trace;
    std::optional<ShockSegmentSearch> shock_segment_search;
    std::optional<DosFreezeTemperatureInfo> freeze_temperature_info;
    std::vector<DosNozzleSection> nozzle_sections;
    // Retains the original exception, including any nested inverse failure.
    std::exception_ptr nozzle_local_ps_failure;
    std::shared_ptr<ThroatTrace> nozzle_throat_trace;
    std::optional<std::size_t> nozzle_throat_trace_condition;
    bool nozzle_throat_trace_omitted{};
    // Sequential PA and mixed lists preserve input order. With filtered
    // conditions, each remaining request points into the compact output.
    std::vector<std::optional<double>> nozzle_condition_requests;
    std::vector<std::optional<std::size_t>> nozzle_section_indices;
    std::vector<std::string> nozzle_condition_errors;
    std::vector<std::string> candidates;
    std::string error;
    std::vector<AstraIntervalInfo> astra_intervals;
    std::vector<AstraOverlayEntry> astra_overlays;
    bool skipped{};
    std::vector<std::string> warnings;
    std::string ion_catalog_kind;
    bool inventory_valid{}; // Source selection follows the composition and FIX balance checks.
    bool incomp_bas{}; // Explicit or installed supplement over the local binary catalog.
    bool has_segment_solution{}; // Local composition in the supplemental report, not a primary result.
    Catalog catalog{Catalog::common};
    std::vector<DosSpeciesDataSource> ion_species_sources;
    // Actual FIX identities for a point whose DOS name spans NASA phases.
    std::vector<std::pair<std::string,double>> fixed_species;
    // Alternative local states for an ambiguous ASTRA inverse point, never a selected result.
    std::vector<Result> temperature_candidates;
    // PS needs the velocity/expansion diagnostics of each alternative.
    std::vector<ShockResult> shock_candidates;
    std::size_t alternative_count() const {
        return shock_candidates.empty() ? temperature_candidates.size() : shock_candidates.size();
    }
    const Result& alternative(std::size_t i) const {
        return shock_candidates.empty() ? temperature_candidates.at(i) : shock_candidates.at(i).tp_result;
    }
    struct TemperatureHint {
        double lower_K, upper_K, temperature_K;
        bool nasa_fallback;
        std::vector<NoSolExtrapolation> extrapolations;
    };
    std::optional<TemperatureHint> temperature_hint;

    // The catalog can limit the report even when every point succeeded.
    bool has_full_result() const {
        return !skipped && error.empty() && !empirical_mx_result && !condensate_tv && !partial_shock && !partial_entropy && !partial_output() &&
               (output || uv_result || ps_result || vs_result || shock_result);
    }
};
struct DosResult {
    DosJob job;
    DosOptions options;
    std::string encoding{"utf8"};
    std::size_t report_input_index = 0;
    std::size_t report_input_count = 0;
    std::string status;
    ThermodynamicDataProvenance thermodynamic_data;
    bool implicit_astra_electron{};
    using AstraIntervalInfo = ethermo::AstraIntervalInfo;
    using AstraOverlayInfo = AstraIntervalInfo;
    std::optional<AstraOverlayInfo> astra_overlay;
    std::vector<AstraIntervalInfo> astra_intervals;
    using AstraOverlayEntry = ethermo::AstraOverlayEntry;
    std::vector<AstraOverlayEntry> astra_overlays;
    std::vector<std::string> warnings;
    std::vector<std::string> excluded_species;
    // Effective BAS exclusions with no gas in the alternate NASA catalog.
    std::vector<std::string> missing_nasa_exclusions;
    std::vector<std::pair<std::string,double>> fixed_species;
    // One entry per DOS constraint. The first phase represents an inventory
    // only, the physical phase used by a solver depends on temperature.
    std::map<std::string,std::vector<std::string>> condensed_phases;
    std::vector<DosPoint> points;
    std::shared_ptr<const SegmentExecution> segment_analysis;
    // Long searches retain rendered results instead of all intermediate plans.
    std::string segment_analysis_text;
    std::string segment_analysis_json;
    bool segment_analysis_automatic_range{};
    struct NoSolInfo {
        std::string model;
        double minimum_K{};
        std::vector<NoSolPhaseMapping> mappings;
        std::vector<NoSolExtrapolation> extrapolations;
        std::optional<NoSolCarbonModel> carbon_model;
    };
    std::optional<NoSolInfo> no_sol;
    // Molar masses for condensed products, captured from the actual catalog.
    std::map<std::string, std::optional<double>> condensed_molar_mass_kg;
};
// A null result means the constraints did not change.
std::unique_ptr<DosJob> skip_missing_gases(const DosJob&,const std::vector<Species>&,
                                           const CalculationBudget*,const std::vector<Species>& identities={});
DosResult execute_dos(const DosJob&, const DosOptions&, const std::vector<Species>&,
                      const CommandSolvers& = {solve, solve_hp},
                      std::shared_ptr<CancellationState> cancellation = {});
// Builds one resolved input per DOS point. Coordinate units match normalized
// DOS values: P MPa, V m3/kg, I/U kJ/kg, T K, N percentages, ALPHA dimensionless.
// TP/TV and invalid points are retained with input_error; this does not solve.
std::vector<SegmentPointInput> prepare_dos_segment_inputs(const DosJob&,const std::vector<Species>&, const CalculationBudget* budget = nullptr);
std::string dos_json(const DosResult&);
std::string dos_report(const DosResult&);
std::string command_report(const CommandOutput&);
struct DosDecodedText {
    std::string text;
    std::string encoding; // Resolved file encoding: utf8 or cp866.
    bool from_report = false;
    bool ignored_after_eof = false;
    std::string error;
    std::size_t report_input_index = 0;
    std::size_t report_input_count = 0;
};
inline constexpr char dos_eof_tail_warning[] = "После DOS-маркера конца файла Ctrl+Z остались данные. Для расчёта прочитано задание до этого маркера.";
// Path for filesystem access, including the Win32 extended namespace when required.
std::filesystem::path dos_io_path(const std::filesystem::path& path);
// Both frontends accept large result tables, but the extracted job must
// still meet the ordinary DOS source size limit.
std::string read_dos_document_bytes(std::istream& input);
// Returns one ordinary input or the individually extracted report inputs.
// Report indices are one-based. A damaged block retains its error for selection.
std::vector<DosDecodedText> decode_dos_documents(const std::string& bytes,
    const std::string& encoding = "auto", bool require_report = false);
// Decodes either a DOS input or the source block of a recognized ASTRA report.
DosDecodedText decode_dos_document(const std::string& bytes, const std::string& encoding = "auto");
DosDecodedText decode_dos_file(const std::string& bytes, const std::string& encoding = "auto");
// Decodes an ASTRA report and returns only its original input block.
DosDecodedText decode_dos_report_file(const std::string& bytes, const std::string& encoding = "auto");
std::string decode_dos(const std::string& bytes, const std::string& encoding);
// Extracts one initial ASTRA input block.
std::string extract_dos_report_input(const std::string& decoded);
}
