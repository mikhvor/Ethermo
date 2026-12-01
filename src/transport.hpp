#pragma once

#include "thermo.hpp"
#include "transport_data.hpp"
#include <array>
#include <optional>
#include <string>
#include <vector>

namespace ethermo {
enum class TransportPairPolicy { strict, estimate };

struct TransportProperty {
    std::string status{"unavailable"};
    std::optional<double> value;
    std::string reason;
};
struct TransportSource {
    std::vector<std::string> species;
    std::string property, reference, source_url, license, revision, sha256;
    std::array<double, 2> temperature_range_K{};
    std::string input_unit;
};
struct TransportEstimate {
    std::array<std::string, 2> species; // Directed i, j.
    std::string method{"Wilke"}, reason{"missing_pair"};
};
struct TransportResult {
    std::string model{"NASA-RP-1311-dilute-gas"};
    double temperature_K{}, gas_total_mol{};
    TransportPairPolicy pair_policy{TransportPairPolicy::strict};
    TransportProperty viscosity, frozen_thermal_conductivity;
    std::vector<TransportSource> sources;
    std::vector<TransportEstimate> estimated_pairs;
    std::vector<std::string> warnings;
};
struct TransportInteraction { double phi{}, psi{}; };

// Testable interaction formulas. Inputs are positive and in mutually consistent units.
TransportInteraction transport_pair_interaction(double mu_i, double pair_mu,
                                                double mass_i, double mass_j);
TransportInteraction transport_wilke_interaction(double mu_i, double mu_j,
                                                 double mass_i, double mass_j);
// Throws for invalid input, inconsistent phase, malformed data or numerical failure.
// Expected missing/out-of-range coefficients are reported per property instead.
TransportResult calculate_transport(double temperature_K, const std::vector<Amount>& amounts,
                                    TransportPairPolicy policy,
                                    const TransportDataset& data = nasa_transport_data(),
                                    const std::vector<Species>& species = nasa_species());
} // namespace ethermo
