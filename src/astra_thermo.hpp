#pragma once
#include "thermo.hpp"
#include <cstddef>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace ethermo {
struct AstraBasIndex;
inline constexpr char astra_text_reference[] = "user_supplied_astra_unverified";
inline constexpr char astra_electron_reference[] = "ASTRA.4/pc";
const Species& astra_default_electron();
enum class AstraElectronSpelling { other, constraint, record, mistyped_record };
AstraElectronSpelling astra_electron_spelling(std::string_view name);
inline constexpr std::size_t max_astra_thermo_records = 128;
// INSTR.DOC uses U+F0DD (UTF-8 below) for '*' in product prefixes.
inline constexpr std::string_view astra_printed_star="\xEF\x83\x9D";
void normalize_astra_product_prefix(std::string& name);
struct AstraFormulaTypo {
    std::size_t offset; // UTF-8 byte offset within the original field.
    std::string message;
};
// Call only on formula fields, after recognizing the ASTRA electron name.
std::optional<AstraFormulaTypo> astra_formula_typo(std::string_view field);
// Length of a K* or unsigned numeric phase marker in a DOS species name.
std::size_t astra_condensed_prefix(std::string_view id);
// User tables and overlays retain the text limit. A complete binary snapshot
// can contain more intervals than fit in an Inbibl table.
void validate_astra_record_count(const std::vector<Species>& rows, bool allow_binary,
                                 const AstraBasIndex* index = nullptr);
// With Incomp, END supplements the base catalog. Inbibl alone is private
// with either marker. The endend policy accepts only the long form.
enum class AstraRecordTerminator { endend, end };
std::optional<AstraRecordTerminator> read_astra_terminator(std::string_view token, AstraRecordTerminator allowed);
// True for a text annotation on the same physical line as the main semicolon.
bool is_astra_catalog_header_comment(std::string_view tail);
// Raw jobs stop at the end of the catalog marker's line. Standalone catalogs are strict.
std::size_t astra_job_catalog_extent(std::string_view records, AstraRecordTerminator allowed);
struct AstraThermoBlock {
    std::vector<Species> species;
    AstraRecordTerminator terminator;
};
enum class AstraRecordSource { text, binary_catalog, binary_condensed_carbon, binary_condensed };
Species astra_species_from_fields(const std::string& id, const std::array<double,10>& values, AstraRecordSource source,
                                 const AstraBasIndex* index = nullptr);
AstraThermoBlock parse_astra_thermo_block(const std::string& records, AstraRecordTerminator allowed,
                                         std::vector<std::string>* warnings = nullptr, bool inbibl_header = false);
bool same_astra_table_gas(const Species& first, const Species& second);
std::vector<Species> parse_astra_thermo_records(const std::string& records,AstraRecordTerminator terminator=AstraRecordTerminator::endend);
void validate_astra_user_species(const std::vector<Species>& species);
void validate_astra_overlay(const std::vector<Species>& species);
void validate_astra_overlay_with_checkpoint(const std::vector<Species>& species,const std::function<void()>& checkpoint);
struct AstraSpeciesRows {
    std::vector<std::size_t> rows;
    std::optional<std::size_t> active_row;
    const Species* original{}; // Base catalog species for an Incomp replacement.
    std::string name; // Solver identity. Keep each input spelling in its source row.
};
std::vector<AstraSpeciesRows> group_astra_records(const std::vector<Species>& records, bool overlay,
                                                  const std::function<void()>& checkpoint = {},
                                                  const AstraBasIndex* index = nullptr,
                                                  std::vector<std::string>* warnings = nullptr);
// Prepare a validated group for an inverse search. Keep the full source
// domain. Only new Incomp species extend their outer fits to the search bounds.
Species astra_inverse_species(const std::vector<Species>& records, const AstraSpeciesRows& group,
                              bool overlay, double lo, double hi, const std::function<void()>& checkpoint = {});
void locate_astra_intervals(const std::vector<Species>& records, double temperature_K,
                           std::vector<AstraSpeciesRows>& groups, const std::function<void()>& checkpoint);
void validate_astra_properties(const Species& row, double temperature_K);
std::string astra_interval_gap_message(const std::string& source, const std::vector<Species>& records,
                                       const AstraSpeciesRows& group, double temperature_K);
std::vector<AstraSpeciesRows> select_astra_records(const std::vector<Species>& records,
        double temperature_K, bool overlay, const std::function<void()>& checkpoint = {},
        const ElementVector* input_elements = nullptr);
// Resolves only an normalized ordered formula spelling with matching atoms.
const Species& resolve_astra_overlay_species(const Species& species);
const Species& resolve_astra_overlay_species_with_checkpoint(const Species& species,const std::function<void()>& checkpoint);
const Species* find_astra_overlay_species_with_checkpoint(const Species& species,const std::function<void()>& checkpoint);
}
