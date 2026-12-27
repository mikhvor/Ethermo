#pragma once
#include "command.hpp"
#include <array>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace ethermo {
inline constexpr std::size_t dos_source_limit=1024*1024;
struct AstraBasIndex;
// Only the auto-selection case where a compatible species has data for
// part, but not all, of a requested temperature range.
struct PartialCoverageError : std::runtime_error {
    using std::runtime_error::runtime_error;
    // Sorted, distinct fit boundaries from the actual candidate selection.
    std::vector<double> interior_K;
};
// A caller that knows the mass basis can add the unassigned amounts.
struct EmptyCandidateSet : std::runtime_error { using std::runtime_error::runtime_error; };
// A required carrier is absent in this part of an ionized catalog.
struct IonCoverageError : std::runtime_error { using std::runtime_error::runtime_error; };
inline constexpr const char* automatic_hp_warning = "Automatic HP selection excludes gas species and condensed phases with no thermodynamic data in the temperature bracket; results depend on the available data.";
struct DosComponent {
    std::string formula;
    double original_percent{}, normalized_percent{};
    std::optional<double> enthalpy_kJ_kg;
    std::optional<double> density;
    std::optional<unsigned> variable;
};
double dos_component_energy(const std::vector<DosComponent>& components,double percent_sum);
struct DosExclusion {
    std::string source_name;
    ElementVector atoms{};
    bool condensed{};
    int charge{};
    bool electron{};
    std::size_t source_offset{};
};
struct DosFixed { std::string source_name; ElementVector atoms{}; bool condensed{}; double moles_per_kg{}; int charge{}; bool electron{}; };
struct DosMixtureComponent {
    std::string source_name;
    ElementVector atoms{};
    // Values are in the selected input system; no interpretation is implied.
    std::optional<std::array<double,4>> coefficients;
};
struct DosMixture { unsigned id{}; bool technical_units{}; std::vector<DosMixtureComponent> components; };
struct DosFuelComponent {
    std::string formula;
    ElementVector atoms{};
    std::optional<double> energy_kJ_kg;
    std::optional<double> density;
};
struct DosFuelPoint { double alpha{}, oxidizer_fuel_ratio{}; ElementVector elements{}; std::optional<double> energy_kJ_kg; };
DosFuelPoint calculate_dos_fuel_point(const DosFuelComponent&,const DosFuelComponent&,double alpha);
struct DosCompositionPoint {
    std::array<std::optional<double>,10> variables{};
    std::vector<DosComponent> components;
    double percentage_sum{};
    bool percentage_sum_available{};
    std::optional<ElementVector> elements;
    std::optional<double> energy_kJ_kg;
    std::string error;
    std::optional<double> mixed_input_mass_kg; // Before rescaling the combined inventory to one kg.
};
struct DosEnergySeriesOverride {
    std::string axis;
    std::vector<double> requested_values_kJ_kg;
    std::optional<double> effective_value_kJ_kg; // N series store the energy on each composition.
};
struct DosStep;
enum class DosPointCatalog { common, supplement, bas, nasa };
// Keep a second snapshot only when the series uses both installed files.
struct DosOverlayFallback {
    std::vector<Species> rows;
    std::shared_ptr<const AstraBasIndex> index;
    std::optional<std::string> sha256;
    std::vector<bool> supported_compositions;
};
// Keep the original MX, NoSol or Shock rows separate until the requested
// temperatures are known. A fallback must not retain BAS provenance.
struct DosPhaseCatalog {
    std::vector<Species> species, inactive_exclusions;
    std::shared_ptr<const AstraBasIndex> index;
    std::optional<std::string> sha256;
    std::vector<std::string> warnings;
};
using DosMxCatalog = DosPhaseCatalog;
enum class DosPrintMode { molar, volume_fraction, partial_pressure, number_density };
enum class DosNozzleRatioKind { area, diameter };
struct DosJob {
    std::string source;
    // Immutable ASTRA records selected from an input document or a local catalog.
    std::shared_ptr<const std::vector<Species>> astra_user_species;
    bool astra_user_database{};
    bool astra_overlay_database{};
    bool astra_overlay_filtered_out{}; // Explicit Incomp END contained only disabled carriers.
    ElementVector elements{};
    bool hp{};
    bool shock{};
    bool shock_third_i{}; // Explicit initial enthalpy after P,V or V,P.
    bool no_sol{}; // Experimental liquid continuation for ASTRA NoSol.
    bool nosol_gas_overlay{}; // Incomp END also requires a gas-only base for each feed.
    bool frozen_nozzle{}; // Frex: chamber for numeric PA; throat for KP/FOTH/DOTH.
    std::optional<double> freeze_temperature_K; // Tfr; 0 follows the default Frex behavior.
    std::optional<double> shock_final_pressure_MPa;
    std::optional<double> shock_velocity_m_s;
    // Varying third initial coordinate and innermost PS (MPa) or WS (m/s).
    // For a list the corresponding scalar above is its first value.
    std::string shock_third_axis;
    std::vector<double> shock_third_values;
    std::vector<double> shock_targets;
    std::vector<double> nozzle_exit_pressures_MPa;
    std::vector<std::optional<double>> nozzle_conditions_MPa; // nullopt = KP, preserves input order.
    std::optional<DosNozzleRatioKind> nozzle_ratio_kind;
    std::vector<std::optional<double>> nozzle_ratio_conditions; // Dimensionless; nullopt = KP.
    bool ionized{true};
    bool tv{}, uv{}, ps{}, vs{};
    DosPrintMode print_mode{DosPrintMode::molar};
    bool print_full_composition{}; // ASTRA defaults to dominant species only.
    bool input_technical_units{}; // InTE and PrTE can be selected independently.
    bool print_technical_units{};
    double pressure_MPa{}, temperature_K{}, enthalpy_kJ_kg{};
    double volume_m3_kg{}, internal_energy_kJ_kg{}, entropy_kJ_kg_K{};
    std::string axis;
    std::vector<double> values;
    std::string axis2; // Second axis exists when both parameters vary.
    std::vector<double> values2;
    std::shared_ptr<const DosStep> step; // Original progression for validating long series.
    // For FUEL/OX, axis holds ALPHA. The first nested thermodynamic
    // series is stored here and the second, if present, in axis2/values2.
    std::string fuel_thermal_axis;
    std::vector<double> fuel_thermal_values;
    std::vector<std::string> warnings;
    std::vector<DosComponent> components;
    std::vector<DosCompositionPoint> composition_points;
    std::optional<DosEnergySeriesOverride> energy_series_override;
    std::vector<DosExclusion> exclusions;
    // Removed before building the active catalog (installed supplement or
    // explicitly disabled table ions). Keep verified names for DEL reports.
    std::vector<std::pair<DosExclusion,std::string>> supplement_exclusions;
    // Directory identities for DEL only, including phases outside the
    // selected model. They never supply thermodynamic data.
    std::vector<Species> inactive_bas_exclusions;
    std::vector<DosFixed> fixed_species;
    std::vector<DosMixture> mixtures;
    double percentage_sum{};
    std::shared_ptr<DosFuelComponent> fuel, oxidizer;
    std::vector<DosFuelPoint> fuel_points;
    std::optional<std::string> local_astra_catalog_sha256;
    bool installed_astra_overlay{};
    std::vector<DosPointCatalog> composition_catalogs;
    std::shared_ptr<const DosOverlayFallback> overlay_fallback;
    // Grouped fits underneath Incomp END. The supplement keeps its own
    // source name, checksum, ordering and precedence over this catalog.
    std::shared_ptr<const DosOverlayFallback> incomp_base;
    std::optional<ElementVector> mixed_element_moles; // Raw bracketed quantities in a mixed input.
    std::optional<double> mixed_input_mass_kg;
    std::string local_astra_catalog_source;
    std::shared_ptr<const std::vector<Species>> ionized_bas_species;
    // For inverse jobs the same complete catalog is used at every trial T.
    std::shared_ptr<const std::vector<Species>> inverse_bas_species;
    std::shared_ptr<const AstraBasIndex> local_astra_index;
    std::shared_ptr<const DosMxCatalog> mx_catalog;
    std::shared_ptr<const DosPhaseCatalog> nosol_catalog;
    std::shared_ptr<const DosPhaseCatalog> shock_catalog;
};
bool supports_dos_job_tail(const DosJob&);
bool ordinary_dos_mode(const DosJob&);
bool ordinary_or_fuel_equilibrium(const DosJob&);
const std::vector<Species>& dos_nasa_species(const DosJob&);
bool has_nonideal_mx(const DosJob&);
bool direct_fuel_state(const DosJob&);
bool direct_noion_fuel(const DosJob&);
bool ordinary_dos_conditions(const DosJob&);
bool supports_constrained_bas(const DosJob&);
bool ordinary_dos_temperature_state(const DosJob&);
bool astra_table_nozzle(const DosJob&);
bool supports_astra_thermo_state(const DosJob&);
void verify_dos_nosol_table(const DosJob& job,const std::vector<Species>& data,const std::string& source);
struct DosFixedInventory {
    ElementVector total,free;
    bool specified() const {
        return std::none_of(free.begin(),free.end(),[](double n){return n!=0;}) &&
               std::any_of(total.begin(),total.end(),[](double n){return n>0;});
    }
};
DosFixedInventory dos_fixed_inventory(const ElementVector& input,const std::vector<std::pair<std::string,double>>& fixed_species,const std::vector<Species>& data);
DosFixedInventory dos_fixed_inventory(const ElementVector& input,const std::vector<DosFixed>& fixed_species);
bool dos_species_compatible(const ElementVector& species_atoms, const ElementVector& input_elements);
bool supports_dos_composition_grid(const DosJob&);
bool supports_nozzle_grid(const DosJob&);
bool neutral_gas_fixes(const DosJob&);
bool supports_shock_grid(const DosJob&);
bool valid_shock_target(const DosJob&,double initial_MPa,double target);
double minimum_chamber_pressure(const DosJob&);
double maximum_chamber_pressure(const DosJob&);
double nozzle_pressure_bound_Pa(const DosJob&);
// Compare in the solver's units. Distinct inputs in MPa may round to
// exactly the same pressure in Pa.
inline bool valid_exit_pressure(double exit_MPa,double chamber_Pa) {
    return exit_MPa>0 && exit_MPa*1e6<chamber_Pa;
}
// Includes both state axes, with or without a series of N compositions.
std::size_t dos_composition_point_limit(const DosJob&);
std::vector<std::string> dos_default_candidates();
struct DosOptions {
    std::vector<std::string> candidates{}; // Empty selects candidates automatically.
    double t_min{1000}, t_max{4000};
    bool shock_temperature_auto{}; // WS diagnostics only; explicit range otherwise.
    bool uv_temperature_auto{}; // V,U diagnostics only; explicit range otherwise.
    bool temperature_bounds_explicit{}; // A user may deliberately enter the defaults.
};
std::vector<std::string> automatic_candidates(const ElementVector& atoms, double min_K, double max_K, bool gas_only, const std::vector<Species>& data, const CalculationBudget* budget=nullptr);
std::vector<std::string> automatic_ws_gas_candidates(const ElementVector&,double,double,bool,const std::vector<Species>&,const std::vector<std::string>&,const CalculationBudget*,const std::vector<Species>&,const std::vector<std::pair<std::string,double>>& fixed_species={});
std::vector<std::string> automatic_ion_candidates(const ElementVector& atoms, double min_K, double max_K, const std::vector<Species>& data, const std::vector<std::string>& explicitly_excluded={}, const CalculationBudget* budget=nullptr, const std::vector<Species>* complete_catalog=nullptr, const std::vector<std::pair<std::string,double>>& fixed_species={});
// Union for planning only. Check actual availability and charge carriers
// again for each continuous MX interval before evaluating a state.
std::vector<std::string> mx_interval_union(const ElementVector&,double,double,bool,const std::vector<Species>&,
                                           const std::vector<std::string>&,const CalculationBudget*);
void validate_automatic_neutral_coverage(const ElementVector&,const std::vector<std::string>&,const std::vector<Species>&,const std::vector<std::string>&,const std::vector<std::pair<std::string,double>>&,const CalculationBudget* = nullptr,bool gas_only = false);
void validate_ion_candidates(const ElementVector& atoms, double temperature_K, const std::vector<std::string>& names, const std::vector<Species>& data, bool require_atomic_ions=true, const std::vector<std::string>& explicitly_excluded={}, const CalculationBudget* budget=nullptr, const std::vector<std::pair<std::string,double>>& fixed_species={});
ElementVector formula_atoms(const std::string& formula);
ElementVector astra_formula_atoms(const std::string& formula);
// Compare an ASTRA formula without a phase or charge prefix to a row
// already selected by phase, charge and elemental inventory.
bool dos_product_name_matches(const Species& row,const std::string& formula);
// Diagnostic only. Do not use element counts to resolve a catalog identity.
std::string grouped_astra_formula(const std::string& formula);
// Preserve a conventional formula when unambiguous in ASTRA, otherwise emit
// explicit atom counts whose ASTRA interpretation has exactly the same atoms.
std::string astra_formula_from_conventional(const std::string& formula);
enum class DosFormulaSyntax { astra, conventional };
enum class AstraRecordTerminator;
// User thermodata marker required by the directives before the main semicolon.
std::optional<AstraRecordTerminator> dos_record_terminator(const std::string& header);
// Validate a possible report input through its first semicolon, without
// requiring the thermodynamic rows that follow Inbibl or Incomp.
bool valid_dos_report_conditions(std::string_view text);
// Optional LF offsets at risk of lost digits in a printed report, including
// the edges of formula coefficients and ALPHA values.
DosJob parse_dos(const std::string& text, DosFormulaSyntax syntax=DosFormulaSyntax::astra,
                 std::vector<std::size_t>* number_breaks=nullptr);
// A continuation after a T-list comma can be checked against the printed grid.
DosJob parse_dos(const std::string& text, DosFormulaSyntax syntax,
                 std::vector<std::size_t>* number_breaks, std::vector<std::size_t>* temperature_breaks);
ParsedCommand fuel_request(const std::string& fuel, double fuel_kg, double fuel_h_kJ_kg,
                           const std::string& oxidizer, double oxidizer_kg, double oxidizer_h_kJ_kg,
                           double pressure_MPa, double t_min, double t_max,
                           const std::vector<std::string>& candidates);
}
