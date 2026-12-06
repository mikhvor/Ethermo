#include "transport.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>

namespace ethermo {
namespace {
void positive(double value, const char* message) {
    if (!std::isfinite(value) || value <= 0.0) throw std::runtime_error(message);
}
double checked_product(double a, double b) {
    const double product = a * b;
    positive(product, "Transport positive contribution underflow or overflow");
    return product;
}
TransportInteraction corrected(double phi, double mi, double mj) {
    positive(phi, "Invalid transport interaction coefficient");
    const double ratio = mi / mj;
    positive(ratio, "Invalid transport molar mass ratio");
    // Ratios avoid overflow in the quadratic mass terms.
    const double f = (ratio - 1.0) / (ratio + 1.0);
    const double g = (ratio - 0.142) / (ratio + 1.0);
    const double psi = phi * (1.0 + 2.41 * f * g);
    positive(psi, "Invalid transport thermal interaction coefficient");
    return {phi, psi};
}
void validate_record(const TransportRecord& record) {
    if (record.intervals.empty() || record.reference.empty())
        throw std::runtime_error("Malformed transport record: missing intervals or reference");
    double previous = 0;
    for (const auto& range : record.intervals) {
        if (!std::isfinite(range.minimum_K) || !std::isfinite(range.maximum_K) ||
            range.minimum_K <= 0 || range.maximum_K <= range.minimum_K || range.minimum_K < previous)
            throw std::runtime_error("Malformed transport record: invalid intervals");
        for (double coefficient : range.coefficients)
            if (!std::isfinite(coefficient)) throw std::runtime_error("Malformed transport coefficients");
        previous = range.maximum_K;
    }
    const auto expected = record.property == "C" ? "microW/(cm K)" : "microP";
    if (record.input_unit != expected) throw std::runtime_error("Malformed transport record: invalid unit");
}
struct Value { std::optional<double> number; std::string reason; };
Value evaluate(const TransportDataset& data, const std::vector<std::string>& names,
               const std::string& property, double temperature, TransportResult& result) {
    const auto* record = find_transport_record(data, names, property);
    const std::string label = property + " " + names.front() + (names.size() == 2 ? "/" + names.back() : "");
    if (!record) return {std::nullopt, "missing " + label};
    validate_record(*record);
    const auto* interval = find_transport_interval(*record, temperature);
    if (!interval) return {std::nullopt, "out_of_range " + label};
    const auto& a = interval->coefficients;
    const double inverse = 1.0 / temperature;
    const double raw = std::exp(a[0] * std::log(temperature) + a[1] * inverse +
                                a[2] * inverse * inverse + a[3]);
    const double value = raw * (property == "C" ? 1e-4 : 1e-7);
    positive(value, "Nonfinite or nonpositive transport value from data");
    result.sources.push_back({record->species, property, record->reference, transport_source_url,
                              transport_license, transport_revision, transport_sha256,
                              {interval->minimum_K, interval->maximum_K}, record->input_unit});
    return {value, {}};
}
void unavailable(TransportProperty& property, const std::string& reason) {
    if (property.reason.empty()) property.reason = reason;
}
void success(TransportProperty& property, double value) {
    positive(value, "Nonfinite or nonpositive mixture transport result");
    property.status = "ok";
    property.value = value;
    property.reason.clear();
}
} // namespace

TransportInteraction transport_pair_interaction(double mu_i, double pair_mu, double mi, double mj) {
    positive(mu_i, "Invalid species viscosity"); positive(pair_mu, "Invalid pair viscosity");
    positive(mi, "Invalid molar mass"); positive(mj, "Invalid molar mass");
    return corrected((mu_i / pair_mu) * (2.0 / (mi / mj + 1.0)), mi, mj);
}
TransportInteraction transport_wilke_interaction(double mu_i, double mu_j, double mi, double mj) {
    positive(mu_i, "Invalid species viscosity"); positive(mu_j, "Invalid species viscosity");
    positive(mi, "Invalid molar mass"); positive(mj, "Invalid molar mass");
    const double a = 1.0 + std::sqrt(mu_i / mu_j) * std::pow(mj / mi, 0.25);
    return corrected(a * a / std::sqrt(8.0 * (1.0 + mi / mj)), mi, mj);
}

TransportResult calculate_transport(double temperature, const std::vector<Amount>& amounts,
                                    TransportPairPolicy policy, const TransportDataset& data,
                                    const std::vector<Species>& species) {
    positive(temperature, "Transport temperature must be finite and positive");
    if (policy != TransportPairPolicy::strict && policy != TransportPairPolicy::estimate)
        throw std::runtime_error("Invalid transport pair policy");
    TransportResult result;
    result.temperature_K = temperature;
    result.pair_policy = policy;
    std::map<std::string, double> gas;
    bool condensed = false;
    for (const auto& amount : amounts) {
        if (!std::isfinite(amount.moles) || amount.moles < 0)
            throw std::runtime_error("Transport amount must be finite and nonnegative");
        const auto& info = find_species(species, amount.name);
        if (info.condensed != amount.condensed) throw std::runtime_error("Transport species phase mismatch: " + amount.name);
        if (amount.moles == 0) continue;
        if (info.charge != 0) throw std::runtime_error("Transport for charged species is not supported: " + amount.name);
        if (amount.condensed) { condensed = true; continue; }
        double& sum = gas[amount.name];
        sum += amount.moles;
        if (!std::isfinite(sum)) throw std::runtime_error("Transport duplicate amount overflow: " + amount.name);
    }
    if (condensed) result.warnings.push_back("Condensed phases are excluded; transport describes only the dilute gas phase.");
    if (gas.empty()) throw std::runtime_error("Transport requires a positive gas amount");
    double scale = 0;
    for (const auto& item : gas) scale = std::max(scale, item.second);
    double scaled_total = 0;
    for (const auto& item : gas) {
        double scaled = item.second / scale;
        positive(scaled, "Transport positive species lost during normalization");
        scaled_total += scaled;
    }
    positive(scaled_total, "Transport gas normalization overflow");
    result.gas_total_mol = scale * scaled_total;
    positive(result.gas_total_mol, "Transport gas total overflow");
    const std::size_t n = gas.size();
    std::vector<std::string> names;
    std::vector<double> x, mass;
    std::vector<Value> v, c;
    for (const auto& item : gas) {
        names.push_back(item.first);
        const double fraction = (item.second / scale) / scaled_total;
        positive(fraction, "Transport positive species lost during normalization");
        x.push_back(fraction);
        const auto found = std::find_if(data.species.begin(), data.species.end(),
            [&](const TransportSpecies& s) { return s.name == item.first; });
        // A species without any transport records is still a valid equilibrium species.
        if (found == data.species.end()) mass.push_back(0.0);
        else { positive(found->molar_mass_g_mol, "Invalid transport species molar mass"); mass.push_back(found->molar_mass_g_mol); }
        v.push_back(evaluate(data, {item.first}, "V", temperature, result));
        c.push_back(evaluate(data, {item.first}, "C", temperature, result));
        if (!v.back().number) {
            unavailable(result.viscosity, v.back().reason);
            if (n > 1) unavailable(result.frozen_thermal_conductivity, v.back().reason);
        }
        if (!c.back().number) unavailable(result.frozen_thermal_conductivity, c.back().reason);
    }
    std::vector<std::vector<double>> phi(n, std::vector<double>(n, 1.0));
    std::vector<std::vector<double>> psi(n, std::vector<double>(n, 1.0));
    if (n > 1 && result.viscosity.reason.empty()) {
        for (std::size_t i = 0; i < n; ++i) {
            if (mass[i] == 0.0) throw std::runtime_error("Missing molar mass in transport data: " + names[i]);
            for (std::size_t j = i + 1; j < n; ++j) {
                if (mass[j] == 0.0) throw std::runtime_error("Missing molar mass in transport data: " + names[j]);
                const std::vector<std::string> pair{names[i], names[j]};
                const auto* record = find_transport_record(data, pair, "V_pair");
                if (!record && policy == TransportPairPolicy::estimate) {
                    const auto ij = transport_wilke_interaction(*v[i].number, *v[j].number, mass[i], mass[j]);
                    const auto ji = transport_wilke_interaction(*v[j].number, *v[i].number, mass[j], mass[i]);
                    phi[i][j] = ij.phi; psi[i][j] = ij.psi; phi[j][i] = ji.phi; psi[j][i] = ji.psi;
                    result.estimated_pairs.push_back({{names[i], names[j]}});
                    result.estimated_pairs.push_back({{names[j], names[i]}});
                } else {
                    const Value value = evaluate(data, pair, "V_pair", temperature, result);
                    if (!value.number) {
                        unavailable(result.viscosity, value.reason);
                        unavailable(result.frozen_thermal_conductivity, value.reason);
                        continue;
                    }
                    const auto ij = transport_pair_interaction(*v[i].number, *value.number, mass[i], mass[j]);
                    const auto ji = transport_pair_interaction(*v[j].number, *value.number, mass[j], mass[i]);
                    phi[i][j] = ij.phi; psi[i][j] = ij.psi; phi[j][i] = ji.phi; psi[j][i] = ji.psi;
                }
            }
        }
    }
    if (result.viscosity.reason.empty()) {
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double denominator = 0;
            for (std::size_t j = 0; j < n; ++j) denominator += checked_product(x[j], phi[i][j]);
            positive(denominator, "Invalid viscosity denominator");
            const double weight = x[i] / denominator;
            positive(weight, "Transport positive viscosity weight underflow");
            sum += checked_product(weight, *v[i].number);
        }
        success(result.viscosity, sum);
    }
    if (result.frozen_thermal_conductivity.reason.empty()) {
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            double denominator = 0;
            for (std::size_t j = 0; j < n; ++j) denominator += checked_product(x[j], psi[i][j]);
            positive(denominator, "Invalid thermal conductivity denominator");
            const double weight = x[i] / denominator;
            positive(weight, "Transport positive conductivity weight underflow");
            sum += checked_product(weight, *c[i].number);
        }
        success(result.frozen_thermal_conductivity, sum);
    }
    // Evaluation also visits data for properties that may ultimately be unavailable.
    // Report only the union required by successfully returned properties.
    const bool viscosity_ok = result.viscosity.value.has_value();
    const bool conductivity_ok = result.frozen_thermal_conductivity.value.has_value();
    std::vector<TransportSource> used_sources;
    for (const auto& source : result.sources) {
        const bool needed = source.property == "C" ? conductivity_ok :
            (viscosity_ok || (conductivity_ok && n > 1));
        if (!needed) continue;
        const auto duplicate = std::find_if(used_sources.begin(), used_sources.end(),
            [&](const TransportSource& existing) {
                return existing.species == source.species && existing.property == source.property &&
                       existing.temperature_range_K == source.temperature_range_K;
            });
        if (duplicate == used_sources.end()) used_sources.push_back(source);
    }
    result.sources = std::move(used_sources);
    return result;
}
} // namespace ethermo
