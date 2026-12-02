#include "transport_data.hpp"
#include <algorithm>
#include <cmath>

namespace ethermo {
namespace {
#include "transport_data.inc"
}
const TransportDataset& nasa_transport_data() {
    static const TransportDataset data = make_nasa_transport_data();
    return data;
}
const TransportRecord* find_transport_record(const TransportDataset& data,
                                              const std::vector<std::string>& species,
                                              const std::string& property) {
    auto names = species;
    if (names.size() == 2) std::sort(names.begin(), names.end());
    for (const auto& record : data.records)
        if (record.species == names && record.property == property) return &record;
    return nullptr;
}
const TransportInterval* find_transport_interval(const TransportRecord& record, double temperature_K) {
    if (!std::isfinite(temperature_K)) return nullptr;
    for (std::size_t i = 0; i < record.intervals.size(); ++i) {
        const auto& interval = record.intervals[i];
        if (temperature_K >= interval.minimum_K &&
            (temperature_K < interval.maximum_K ||
             (i + 1 == record.intervals.size() && temperature_K == interval.maximum_K))) return &interval;
    }
    return nullptr;
}
}
