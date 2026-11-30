#include "regression/bootstrap.hpp"

#include "core/trace.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <stdexcept>

namespace epcsaft::regression {

Multiplicities bootstrap_multiplicities(std::size_t groups, std::size_t draws, std::uint64_t seed) {
    core::Scope scope("bootstrap_multiplicities");
    if (!groups || !draws) throw std::invalid_argument("bootstrap needs positive group and draw counts");
    std::mt19937_64 random(seed);
    const auto bound = static_cast<std::uint64_t>(groups);
    const std::uint64_t reject_below = (std::uint64_t{0} - bound) % bound;
    Multiplicities table(draws, std::vector<std::size_t>(groups));
    for (auto& row : table) for (std::size_t g = 0; g < groups; ++g) {
        auto r = random();
        while (r < reject_below) r = random();
        ++row[r % bound];
    }
    return table;
}

void classify_refit(BootstrapRecord& record, std::size_t dimension) {
    record.outcome = RefitClass::NoCandidate;
    record.selected_start.reset();
    for (std::size_t j = 0; j < record.starts.size(); ++j) {
        const auto& start = record.starts[j];
        const auto outcome = start.status == "limit_reached" ? RefitClass::Limit
            : start.status != "converged" ? RefitClass::NoCandidate
            : !start.usable ? RefitClass::Unusable
            : start.rank < dimension ? RefitClass::RankDeficient : RefitClass::Estimate;
        record.outcome = std::max(record.outcome, outcome);
        if (outcome == RefitClass::Estimate &&
            (!record.selected_start || start.cost < record.starts[*record.selected_start].cost)) record.selected_start = j;
    }
}

RefitStatistics refit_statistics(std::vector<double> x, std::size_t total, std::optional<double> reference,
    const std::vector<double>& levels) {
    if (x.size() > total) throw std::invalid_argument("refit estimates exceed draw count");
    RefitStatistics out{total - x.size(), {}, {}, {}, {}};
    if (!x.empty()) {
        out.mean = std::accumulate(x.begin(), x.end(), 0.0) / x.size();
        if (reference) out.bias = *out.mean - *reference;
        if (x.size() > 1) {
            double ss = 0.0;
            for (const auto value : x) { const auto d = value - *out.mean; ss += d * d; }
            out.standard_deviation = std::sqrt(ss / (x.size() - 1));
        }
        std::sort(x.begin(), x.end());
    }
    const auto quantile = [&](double at, bool reverse) {
        const auto index = static_cast<std::size_t>(at);
        const auto get = [&](std::size_t j) { return reverse ? x[x.size() - 1 - j] : x[j]; };
        const double fraction = at - index;
        return (1.0 - fraction) * get(index) + fraction * get(std::min(index + 1, x.size() - 1));
    };
    for (const double level : levels) {
        if (!(level > 0.0 && level < 1.0)) throw std::invalid_argument("refit range level must be between 0 and 1");
        const double p = (1.0 - level) / 2;
        auto& interval = out.ranges.emplace_back(RefitRange{level, total ? (total - 1) * p : 0.0, {}, {}});
        if (x.empty()) continue;
        const double at = (x.size() - 1) * p;
        interval.refit = std::pair{quantile(at, false), quantile(at, true)};
        if (out.missing <= interval.missing_cutoff) {
            const double outer = interval.missing_cutoff - out.missing;
            interval.outer = std::pair{quantile(outer, false), quantile(outer, true)};
        }
    }
    return out;
}

namespace {
std::vector<double> sample_covariance(const std::vector<std::vector<double>>& columns) {
    if (columns.empty() || columns.front().size() < 2) return {};
    const auto n = columns.front().size(), width = columns.size();
    std::vector<double> means, result(width * width);
    for (const auto& x : columns) means.push_back(std::accumulate(x.begin(), x.end(), 0.0) / n);
    for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j <= i; ++j) {
        double sum = 0.0;
        for (std::size_t k = 0; k < n; ++k) sum += (columns[i][k] - means[i]) * (columns[j][k] - means[j]);
        result[i * width + j] = result[j * width + i] = sum / (n - 1);
    }
    return result;
}
}

BootstrapResult summarize_bootstrap(BootstrapResult result, const FitResult& base, const std::vector<double>& levels) {
    const auto n = result.records.size(), u = base.optimizer.size(), r = base.physical.size(), q = result.base_predictions.size();
    std::vector<std::vector<double>> physical(r), predictions(q), complete(q);
    result.missing = result.complete_predictions = 0;
    std::fill(result.selected_counts.begin(), result.selected_counts.end(), 0);
    result.lower_mass.assign(u, 0.0);
    result.upper_mass.assign(u, 0.0);
    for (const auto& draw : result.records) {
        if (!draw.selected_start) { ++result.missing; continue; }
        ++result.selected_counts.at(*draw.selected_start);
        const auto& start = draw.starts.at(*draw.selected_start);
        for (std::size_t i = 0; i < r; ++i) physical[i].push_back(start.physical.at(i));
        for (const auto i : start.active_lower) ++result.lower_mass.at(i);
        for (const auto i : start.active_upper) ++result.upper_mass.at(i);
        const bool full = q && std::all_of(draw.predictions.begin(), draw.predictions.end(),
            [](const auto& value) { return value.observation_status == ObservationStatus::Available && value.value.has_value(); });
        if (full) ++result.complete_predictions;
        for (std::size_t i = 0; i < q; ++i) {
            const auto& row = draw.predictions.at(i);
            if (row.observation_status != ObservationStatus::Available || !row.value) continue;
            predictions[i].push_back(*row.value);
            if (full) complete[i].push_back(*row.value);
        }
    }
    for (std::size_t i = 0; i < u && n; ++i) {
        result.lower_mass[i] /= n;
        result.upper_mass[i] /= n;
    }
    result.physical_covariance = sample_covariance(physical);
    result.prediction_covariance = sample_covariance(complete);
    result.physical.clear(); result.predictions.clear();
    for (std::size_t i = 0; i < r; ++i) result.physical.push_back(refit_statistics(std::move(physical[i]), n, base.physical[i], levels));
    for (std::size_t i = 0; i < q; ++i) {
        const auto& row = result.base_predictions[i];
        result.predictions.push_back(refit_statistics(std::move(predictions[i]), n,
            row.observation_status == ObservationStatus::Available ? row.value : std::nullopt, levels));
    }
    return result;
}

}  // namespace epcsaft::regression
