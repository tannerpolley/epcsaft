#include "regression_checks_shared.hpp"
#include "regression/pareto.hpp"

namespace regression_checks {
namespace {

constexpr double tolerance = 1e-7;  // Declared scaled tolerance for these sweeps (#475).
const ObjectiveGroups groups{{0}, {1}};

FitRequest law() {
    auto request = intercept_request({300.0, 350.0}, {0.0, 1.0}, {});
    request.uncertainty.reset();
    for (auto& row : request.observations) row.problem.reactions.front().correlation->d = 0.0;
    request.coordinates.coordinates.front().upper = 2.0;
    request.controls.workers = 1;
    return request;
}

void check_front() {
    const auto request = law();
    const auto check = [&](const ParetoMethod& method, const std::vector<double>& expected, const std::string& name) {
        const auto result = pareto(request, groups, method, tolerance, 300, 30);
        CHECK(result.stop == ParetoStop::None && result.points.size() == expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i) {
            const auto& p = result.points[i];
            CHECK(p.nondominated() && p.feasible && p.stationary && !p.ideal_improved);
            CHECK(agree("pareto/" + name + "/" + std::to_string(i), "a", "1", p.physical.at(0), expected[i],
                tolerance, 0.0, fields({field("f1", p.f.at(0)), field("f2", p.f.at(1)),
                    field("primal", *p.primal), field("stationarity", *p.stationarity),
                    field("complementarity", *p.complementarity)})));
            if (i) CHECK(p.start == result.points[i - 1].optimizer);
        }
        CHECK(result.points.back().duplicate_of == 0);
    };
    // f2 <= 0.5 e and the equality of the two weighted normalized costs, respectively.
    check(EpsilonConstraint{0, {0.25, 0.5625, 0.25}}, {0.5, 0.25, 0.5}, "epsilon");
    check(AugmentedChebyshev{{{1, 4}, {9, 1}, {1, 4}}, 0.0}, {2.0 / 3.0, 0.25, 2.0 / 3.0}, "chebyshev");
}

void check_actions() {
    auto request = law();
    request.weights = {4.0, 9.0};
    request.coordinates.coordinates.front().scale = 2.0;
    const std::vector<double> ideal{0.125, 0.25}, scales{3.0, 2.0};
    const auto check = [&](const ParetoMethod& method, std::vector<double> x, const std::string& name) {
        ParetoScalarization scalar{groups, method, ideal, scales, 0};
        MinimaxResult out;
        const auto evaluate = [&](const auto& point) {
            const auto rows = evaluated_columns(request, {point.front()});
            CHECK(scalar.assemble(request, rows, point.data(), true, out));
            return scalar.objective;
        };
        const double center = evaluate(x);
        const auto gradient = scalar.gradient;
        CHECK(gradient.size() == x.size());
        for (std::size_t c = 0; c < x.size(); ++c) {
            const double h = std::cbrt(EPS);
            const auto d = ladder([&](double step) {
                auto trial = x;
                trial[c] += step;
                return evaluate(trial);
            }, h);
            const double roundoff = 3.0 * EPS * std::abs(center) / h;
            CHECK(agree("pareto/gradient/" + name + "/" + std::to_string(c), "objective action", "1",
                gradient[c], (4.0 * d.fine - d.coarse) / 3.0, 1e-7 * std::abs(gradient[c]) + 16.0 * roundoff, 0.0,
                fields({field("coarse", d.coarse), field("fine", d.fine), field("roundoff", roundoff)})));
        }
    };
    check(EpsilonConstraint{1, {0.4}}, {0.2}, "epsilon");
    check(AugmentedChebyshev{{{2.0, 3.0}}, 0.3}, {0.2, 1.3}, "augmented");
}

void check_flags() {
    std::vector<ParetoPoint> points;
    for (const auto& f : std::vector<std::vector<double>>{{1, 3}, {2, 2}, {3, 1}, {2, 3}, {2, 2}, {2, 3},
            {2, 2 + tolerance / 2}, {0.5, 5}, {0, 0}}) {
        auto& p = points.emplace_back();
        p.f = f;
        p.normalized = {f[0] - (0.5 + 2 * tolerance), f[1]};
        p.usable = true;
    }
    points.back().usable = false;
    const auto original = points[7].normalized;
    classify_pareto(points, tolerance);
    CHECK(points[0].nondominated() && points[1].nondominated() && points[2].nondominated());
    CHECK(points[3].dominated && !points[3].duplicate_of);
    CHECK(points[4].nondominated() && points[4].duplicate_of == 1);
    CHECK(points[5].dominated && points[5].duplicate_of == 3);
    CHECK(points[6].dominated && points[6].duplicate_of == 1);
    CHECK(points[7].ideal_improved && points[7].normalized == original);
    CHECK(!points.back().nondominated() && !points.back().dominated);
}

}  // namespace
}  // namespace regression_checks

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.pareto-front", "front"}, check_front},
        {{"native.regression.pareto-gradient", "gradient"}, check_actions},
        {{"native.regression.pareto-flags", "flags"}, check_flags},
    });
}
