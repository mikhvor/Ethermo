#pragma once

#include <array>
#include <string>
#include <vector>

namespace ethermo {
inline constexpr char transport_source_url[] = "https://raw.githubusercontent.com/nasa/cea/2f79a647e85737742fb08a127da00d1ea1d069da/data/trans.inp";
inline constexpr char transport_revision[] = "2f79a647e85737742fb08a127da00d1ea1d069da";
inline constexpr char transport_sha256[] = "379c514a7f7638371d8d9254a1d653cd078084a9371061aa0b45c5a5c3334d41";
inline constexpr char transport_license[] = "NASA CEA Apache-2.0; see data/LICENSE-NASA.txt and data/NOTICE-NASA.txt";

struct TransportInterval {
    double minimum_K;
    double maximum_K;
    std::array<double, 4> coefficients;
};
struct TransportRecord {
    std::vector<std::string> species; // Pair names in lexicographic order.
    std::string property; // V, C or V_pair.
    std::string reference;
    std::string input_unit; // microP or microW/(cm K).
    std::vector<TransportInterval> intervals;
};
struct TransportSpecies {
    std::string name;
    double molar_mass_g_mol;
};
struct TransportDataset {
    std::vector<TransportSpecies> species;
    std::vector<TransportRecord> records;
};

// The built-in dataset is immutable. Synthetic datasets can be injected by const reference.
const TransportDataset& nasa_transport_data();
const TransportRecord* find_transport_record(const TransportDataset& data,
                                              const std::vector<std::string>& species,
                                              const std::string& property);
// At a shared boundary selects the upper interval; includes the last upper endpoint.
const TransportInterval* find_transport_interval(const TransportRecord& record, double temperature_K);
}
