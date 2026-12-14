#include "regression/fit.hpp"
#include "regression/bootstrap.hpp"

#include "core/bitwise_equal.hpp"
#include "core/decimal_parse.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "properties/helmholtz_model.hpp"

#include <set>
#include <ceres/cost_function.h>
#include <ceres/iteration_callback.h>
#include <ceres/loss_function.h>
#include <ceres/manifold.h>
#include <ceres/problem.h>
#include <ceres/solver.h>
#include <Eigen/Eigenvalues>
#include <Eigen/SVD>
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#else
#include <unistd.h>
#endif

#include <algorithm>
#include <atomic>
#include <cmath>
#include <chrono>
#include <cstring>
#include <cstdlib>
#include <ctime>
#include <fstream>
#include <functional>
#include <future>
#include <iomanip>
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <variant>

// Instantiated once in equilibrium/singular_value_decompositions.cpp.
extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;

namespace epcsaft::regression {
namespace {

const char* compute_cpu_directory = std::getenv("EPCSAFT_FIT_CPU_PROFILE");

void require(bool condition, const char* what) {
    if (!condition) throw std::invalid_argument(std::string("fit ") + what);
}

// The same point-local D maps raw observation columns and covariance.
void chain(const FitRequest& request, const std::vector<double>& map, double slope, const double* gradient, double* out) {
    const auto columns = request.coordinates.coordinates.size();
    if (columns == 0) return;
    std::fill(out, out + columns, 0.0);
    for (std::size_t r = 0; r < map.size() / columns; ++r)
        for (std::size_t c = 0; c < columns; ++c) out[c] += slope * gradient[r] * map[r * columns + c];
}

using RowIndices = std::vector<std::size_t>;
using RowLists = std::vector<RowIndices>;

// A refused row can retain the shared state or references needed by another projection.
bool has_projection_center(const Observation& row, const Prediction& center) {
    return center.reference_center || (center.state && pressure_closed(row.kind) && batchable(row.kind));
}

// A declaration fixes which rows may share a solved state. Parameter changes leave
// this partition intact; reconciled inputs get their own partition or measurement group.
struct PreparedRows {
    RowIndices anchor, action_index;
    RowLists members;

    explicit PreparedRows(const std::vector<Observation>& rows, const RowIndices* membership = nullptr,
                          const std::vector<double>* weights = nullptr, const std::vector<bool>* selected = nullptr)
        : anchor(rows.size()), action_index(rows.size()), members(rows.size()) {
        RowIndices candidates, action_count(rows.size());
        for (std::size_t i = 0; i < rows.size(); ++i) {
            auto group = i;
            if ((!selected || (*selected)[i]) && batchable(rows[i].kind)) {
                const auto prior = std::find_if(candidates.begin(), candidates.end(), [&](std::size_t j) {
                    return (!membership || (*membership)[i] == (*membership)[j]) && same_state(rows[i], rows[j]);
                });
                if (prior == candidates.end()) candidates.push_back(i);
                else group = *prior;
            }
            anchor[i] = group;
            members[group].push_back(i);
            if (!weights || (*weights)[i] > 0.0) action_index[i] = action_count[group]++;
        }
    }

    std::vector<const Observation*> select(std::size_t g, const std::vector<Observation>& rows,
                                           const std::vector<double>* weights = nullptr) const {
        std::vector<const Observation*> result;
        for (auto i : members[g])
            if (!weights || (*weights)[i] > 0.0) result.push_back(&rows[i]);
        return result;
    }
};

RowLists indexed_rows(const RowIndices& assignments, std::size_t count) {
    RowLists rows(count);
    for (std::size_t i = 0; i < assignments.size(); ++i) rows.at(assignments[i]).push_back(i);
    return rows;
}

using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

RowIndices objective_rows(const FitRequest& request, std::size_t inputs, bool include_stability) {
    RowIndices rows;
    for (std::size_t i = 0; i < request.observations.size(); ++i)
        if ((request.weights.empty() || request.weights[i] > 0.0) &&
            (request.multiplicities.empty() || request.multiplicities[i] > 0) &&
            (include_stability || request.observations[i].kind != ObservationKind::Stability)) rows.push_back(i);
    for (std::size_t c = 0; c < inputs; ++c) rows.push_back(request.observations.size() + c);
    return rows;
}

bool robust_loss(const FitRequest& request) { return request.controls.loss.kind != LossKind::None; }

std::optional<double> model_variance_scale(const FitRequest& request, const FitResult& result) {
    // Reconciliation, including zero latent inputs, declares absolute measurement uncertainty.
    const bool absolute = result.reconciliation || result.target_kind == "posterior"
        || (robust_loss(request) && result.target_kind == "likelihood");
    return absolute ? std::optional{1.0} : result.covariance.variance_factor;
}

void validate_objective(const FitRequest& request) {
    const auto loss = request.controls.loss;
    require(!robust_loss(request) || (std::isfinite(loss.scale) && loss.scale > 0), "robust loss needs a positive finite scale");
    require(!robust_loss(request) || !request.uncertainty, "robust loss with measurement uncertainty is unsupported");
    require((!robust_loss(request) && request.priors.empty()) || !request.minimax, "robust loss or priors with minimax are unsupported");
}

std::string target_kind(const FitRequest& request) {
    const auto loss = request.controls.loss;
    const bool score = loss.kind == LossKind::Arctan || (loss.kind == LossKind::Cauchy && loss.scale <= 1.0);
    if (request.priors.empty()) return score ? "robust_score" : "likelihood";
    return score ? "generalized_posterior" : "posterior";
}

// Ceres 2.2 loses the small-s cost in sqrt(1+x)-1 and log(1+x).
// Preserve its loss derivatives and evaluate those same values without cancellation.
template<class CeresLoss> class StableLoss final : public ceres::LossFunction {
public:
    explicit StableLoss(double scale) : loss_(scale), scale_(scale) {}
    void Evaluate(double s, double rho[3]) const override {
        loss_.Evaluate(s, rho);
        if constexpr (std::is_same_v<CeresLoss, ceres::SoftLOneLoss>) {
            rho[0] = s * (2.0 * rho[1] / (1.0 + rho[1]));
        } else {
            const double ratio = (s / scale_) / scale_;
            if (std::isfinite(ratio)) rho[0] = ratio == 0.0 ? s : s * (std::log1p(ratio) / ratio);
        }
    }
private:
    CeresLoss loss_;
    double scale_;
};

std::unique_ptr<ceres::LossFunction> make_loss(FitLoss loss) {
    switch (loss.kind) {
        case LossKind::None: return {};
        case LossKind::Huber: return std::make_unique<ceres::HuberLoss>(loss.scale);
        case LossKind::SoftLOne: return std::make_unique<StableLoss<ceres::SoftLOneLoss>>(loss.scale);
        case LossKind::Cauchy: return std::make_unique<StableLoss<ceres::CauchyLoss>>(loss.scale);
        case LossKind::Arctan: return std::make_unique<ceres::ArctanLoss>(loss.scale);
    }
    throw std::invalid_argument("fit unknown loss kind");
}

double loss_curvature(FitLoss loss, double s, const double* rho) {
    // Avoid cancellation of the identically zero Huber tail and the positive SoftLOne curvature.
    if (loss.kind == LossKind::Huber) return s > loss.scale * loss.scale ? 0.0 : 1.0;
    if (loss.kind == LossKind::SoftLOne) return rho[1] * rho[1] * rho[1];
    return rho[1] + 2.0 * (s * rho[2]);
}

struct PriorRows final {
    std::vector<Eigen::MatrixXd> whitening;
    std::vector<std::vector<double>> contrast_variances;
    RowMatrix jacobian;

    PriorRows(const FitRequest& request, std::size_t width) {
        if (request.priors.empty()) return;
        RowIndices used;
        for (const auto& block : request.priors) {
            const auto count = block.coordinates.size();
            require(count > 0 && count <= request.coordinates.coordinates.size()
                && block.mean.size() == count && block.covariance.size() == count * count, "prior block dimensions");
            require(all_finite(block.mean) && all_finite(block.covariance), "prior mean and covariance must be finite");
            const Eigen::Map<const RowMatrix> covariance(block.covariance.data(), count, count);
            require(covariance == covariance.transpose(), "prior covariance must be symmetric");
            const Eigen::LLT<Eigen::MatrixXd> llt(covariance);
            require(llt.info() == Eigen::Success, "prior covariance must be positive definite");
            auto& variances = contrast_variances.emplace_back();
            for (const auto& contrast : block.contrasts) {
                require(contrast.size() == count && all_finite(contrast), "prior contrast width and finiteness");
                const Eigen::Map<const Eigen::VectorXd> c(contrast.data(), count);
                const double variance = (llt.matrixU() * c).squaredNorm();
                require(std::isfinite(variance) && variance > 0.0, "prior contrast must have positive finite variance");
                variances.push_back(variance);
            }
            for (auto column : block.coordinates) {
                require(column < request.coordinates.coordinates.size(), "prior coordinate must be a declared base coordinate");
                require(std::find(used.begin(), used.end(), column) == used.end(), "prior coordinate listed twice");
                used.push_back(column);
            }
            whitening.emplace_back(llt.matrixL().solve(Eigen::MatrixXd::Identity(count, count)));
        }
        jacobian = RowMatrix::Zero(used.size(), width);
        Eigen::Index offset = 0;
        for (const auto& factor : whitening) {
            for (Eigen::Index i = 0; i < factor.cols(); ++i) {
                const auto column = used[offset + i];
                jacobian.col(column).segment(offset, factor.rows()) = factor.col(i) * request.coordinates.coordinates[column].scale;
            }
            offset += factor.rows();
        }
        require(jacobian.allFinite(), "prior Jacobian must be finite");
    }

    void append(const FitRequest& request, const std::vector<double>& point, ObservationEvaluation& out, bool columns) const {
        for (std::size_t k = 0; k < whitening.size(); ++k) {
            const auto& block = request.priors[k];
            const auto& factor = whitening[k];
            Eigen::VectorXd delta(factor.cols());
            for (Eigen::Index i = 0; i < delta.size(); ++i) {
                const auto column = block.coordinates[i];
                delta[i] = request.coordinates.coordinates[column].affine().decode(point[column]) - block.mean[i];
            }
            const Eigen::VectorXd residual = factor * delta;
            out.prior_cost += 0.5 * residual.squaredNorm();
            out.weighted.insert(out.weighted.end(), residual.data(), residual.data() + residual.size());
        }
        out.cost += out.prior_cost;
        if (columns) out.optimizer_gradient.insert(out.optimizer_gradient.end(), jacobian.data(), jacobian.data() + jacobian.size());
    }
};

bool empty_uncertainty(const FitRequest& request) {
    const auto& u = request.uncertainty;
    return u && u->groups.empty() && u->output_sigma.empty() && !u->covariance && !u->correlation;
}

bool has_reaction_coordinates(const CoordinateSet& set) {
    return std::any_of(set.coordinates.begin(), set.coordinates.end(), [](const auto& c) { return bool(c.reaction); });
}

#include "fit_measurement.hpp"

// The model outlives all compiled centers and output that depends on it.
struct Trial {
    std::shared_ptr<const HelmholtzModel> model;
    std::shared_ptr<const std::vector<Observation>> observations;
    struct Center {
        Prediction prediction;
        std::size_t row = 0;
    };
    struct Partition {
        std::map<std::size_t, Center> centers;
        ReferenceCache references;
    };
    std::vector<Partition> partitions;
    ObservationEvaluation rows;
    std::vector<double> point;
    double data_and_input_cost = 0.0;
    bool columns = false;
};

// The first index orders worker failures; the second is the public observation index.
struct Failure {
    std::size_t row, observation;
    ObservationStatus status;
    bool jacobian;
    std::string message;
    std::vector<ResidualEnergyAction> parameter_actions{};
    std::optional<core::Convergence> convergence{};
    std::vector<VirialParameterColumn> virial_columns{};
};

void record_failure(FitResult& result, TrialFailure failure) {
    core::retain_failure(failure.first_numerical_failure, failure.message, "fit evaluation");
    core::retain_first(result.first_numerical_failure, failure.first_numerical_failure);
    result.failures.push_back(std::move(failure));
    ++result.trial_failures;
}

// Columns of one partition's row block.
struct RowLayout {
    std::size_t raw = 0, latent = 0;
    bool measured = false, stability = false, saturation = false;
    template<class F> void visit(F column) const {
        using E = ObservationEvaluation;
        column(&E::predictions, 1);
        column(&E::residuals, 1);
        column(&E::statuses, 1);
        column(&E::gradient, raw);
        column(&E::input_gradient, latent);
        column(&E::state_densities, measured);
        column(&E::reference_values, measured);
        column(&E::stability_predictions, stability);
        column(&E::saturation_predictions, saturation);
    }
};

struct CandidateContext {
    CandidateProbe probe;
    FitBatch batch;
    std::size_t index;
};
thread_local const CandidateContext* current_candidate = nullptr;

thread_local FitInterruptPoll fit_interrupt_poll = nullptr;
thread_local const std::atomic<bool>* fit_cancellation = nullptr;

std::size_t fit_workers(int requested) {
    if (core::current_trace() || core::CalculationWork::current() || core::AssociationObservations::current()) return 1;
    return requested > 0 ? static_cast<std::size_t>(requested) : std::max(1u, std::thread::hardware_concurrency());
}

template<class Body>
void run_fit_partitions(std::size_t count, std::size_t workers, const Body& body) {
    if (count < 2 || workers < 2) {
        for (std::size_t i = 0; i < count; ++i) body(i);
        return;
    }
    const auto threads = 1 + epcsaft::detail::available_cppad_helper_slots(std::min(count, workers) - 1);
    const auto run = [&](std::size_t chunk) {
        const auto first = chunk * (count / threads) + std::min(chunk, count % threads);
        const auto last = first + count / threads + (chunk < count % threads);
        for (auto i = first; i < last; ++i) {
            check_fit_interrupt();
            body(i);
        }
    };
    std::atomic<bool> cancelled{false};
    std::vector<std::future<bool>> helpers;
    helpers.reserve(threads - 1);
    // Dedicated threads release their CppAD slots and OS resources at partition exit.
    struct JoinWorkers {
        std::atomic<bool>& cancelled;
        std::vector<std::thread> threads;
        ~JoinWorkers() {
            cancelled.store(true, std::memory_order_relaxed);
            for (auto& thread : threads)
                if (thread.joinable()) thread.join();
        }
    } workers_guard{cancelled, {}};
    workers_guard.threads.reserve(threads - 1);
    for (std::size_t chunk = 1; chunk < threads; ++chunk) {
        std::packaged_task<bool()> task([&, chunk] {
            // An unrelated property caller can take a slot after the capacity check.
            if (!epcsaft::detail::try_acquire_cppad_thread_slot()) return false;
            fit_cancellation = &cancelled;
            run(chunk);
            return true;
        });
        helpers.emplace_back(task.get_future());
        workers_guard.threads.emplace_back(std::move(task));
    }
    run(0);
    // Only the caller polls the host, including while waiting for a helper's last row.
    for (std::size_t i = 0; i < helpers.size(); ++i) {
        auto& helper = helpers[i];
        while (helper.wait_for(std::chrono::milliseconds(10)) != std::future_status::ready)
            check_fit_interrupt();
        check_fit_interrupt();
        if (!helper.get()) run(i + 1);
    }
    check_fit_interrupt();
}

unsigned long process_id() {
#ifdef _WIN32
    return GetCurrentProcessId();
#else
    return static_cast<unsigned long>(getpid());
#endif
}

}  // namespace

std::chrono::steady_clock::time_point fit_deadline_after(double seconds) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    const auto duration = std::chrono::duration<double>(seconds);
    return duration >= Clock::time_point::max() - start ? Clock::time_point::max()
        : start + std::chrono::duration_cast<Clock::duration>(duration);
}

thread_local CandidateProbe candidate_probe = nullptr;

std::size_t run_fit_candidates(FitBatch batch, std::size_t count, int requested,
    std::chrono::steady_clock::time_point deadline, const std::function<void(std::size_t)>& body) {
    const auto workers = std::min(count, fit_workers(requested));
    const auto probe = candidate_probe;
    std::mutex admission;
    std::size_t next = 0;
    run_fit_partitions(workers, workers, [&](std::size_t) {
        for (;;) {
            check_fit_interrupt();
            std::size_t index;
            {
                // Check and reserve together so a deadline cannot leave holes in objective order.
                std::lock_guard lock(admission);
                if (next == count || std::chrono::steady_clock::now() >= deadline) return;
                index = next++;
            }
            const CandidateContext candidate{probe, batch, index};
            struct Restore {
                const CandidateContext* previous;
                ~Restore() { current_candidate = previous; }
            } restore{std::exchange(current_candidate, &candidate)};
            body(index);
        }
    });
    return next;
}

StabilityTransition stability_transition(std::size_t row, const std::vector<double>& previous_point, const Prediction& previous,
    const std::vector<double>& point, const Prediction& current) {
    StabilityTransition out; out.observation = row; out.previous_optimizer = previous_point; out.optimizer = point;
    const auto classify = [](const Prediction& p) { return !p.stability || !p.stability->available ? "unavailable"
        : p.stability->report.no_descent_in_trial_set ? "no_witness" : "resolved_descent"; };
    out.previous_classification = classify(previous); out.classification = classify(current);
    const auto minimum = [](const Prediction& p) -> std::optional<equilibrium::StabilityTrial> {
        if (!p.stability || !p.stability->minimizing_trial) return {};
        return p.stability->report.trials.at(*p.stability->minimizing_trial);
    };
    out.previous_trial = minimum(previous); out.trial = minimum(current);
    const auto seeds = [](const equilibrium::StabilityMeasure& m) {
        std::set<std::string> out;
        for (auto i : m.minima) out.insert(m.report.trials.at(i).seed);
        return out;
    };
    const auto add = [&](const std::string& kind) { if (!out.kind.empty()) out.kind += "; "; out.kind += kind; };
    if (out.previous_classification != out.classification) add("classification");
    if (previous.stability && current.stability) {
        const auto& a = *previous.stability; const auto& b = *current.stability;
        if (a.report.completed && b.report.completed && a.report.no_descent_in_trial_set != b.report.no_descent_in_trial_set) add("resolution");
        if (a.available && b.available) {
            if (out.previous_trial && out.trial) {
                const auto& x = *out.previous_trial; const auto& y = *out.trial;
                if (x.phase.support != y.phase.support || x.phase.kind != y.phase.kind
                    || x.quantities.at("density_side") != y.quantities.at("density_side") || seeds(a) != seeds(b)) add("minimizer");
            }
            const auto& x = a.report.present_phases;
            const auto& y = b.report.present_phases;
            bool parent_changed = !std::equal(x.begin(), x.end(), y.begin(), y.end(),
                [](const auto& l, const auto& r) { return l.at("density_side") == r.at("density_side"); });
            const auto declaration = [](const Prediction& p) {
                return p.compiled ? &p.compiled->problem : p.solved_request.get();
            };
            const auto* p = declaration(previous);
            const auto* q = declaration(current);
            if (p && q) {
                parent_changed |= !std::equal(p->phases.begin(), p->phases.end(), q->phases.begin(), q->phases.end(),
                    [](const auto& l, const auto& r) { return l.support == r.support && l.kind == r.kind; });
            }
            if (parent_changed) add("parent branch");
        }
        if (!b.event.empty()) add("current point: " + b.event);
    }
    return out;
}

void check_fit_interrupt() {
    if (fit_cancellation ? fit_cancellation->load(std::memory_order_relaxed)
        : fit_interrupt_poll && fit_interrupt_poll()) throw FitInterrupted{};
}

FitInterruptPoll set_fit_interrupt_poll(FitInterruptPoll poll) { return std::exchange(fit_interrupt_poll, poll); }

// A successful trial shares one immutable model and chart. Each partition owns its
// warm starts, centers and reference cache until the full evaluation is accepted.
struct ObservationEvaluator::Impl final {
    static FitRequest prepare(FitRequest request, bool validate_rows) {
        if (validate_rows) {
            const HelmholtzModel model(request.parameters, request.coordinates.active_parameters(), request.thermochemistry, request.controls.solver_options);
            validate_calibration_laws(request.calibration_laws, request.observations);
            for (const auto& row : request.observations) validate_declaration(row, model, request.calibration_laws);
        }
        auto& options = request.controls.solver_options;
        options = options.resolved({});
        options.nested_solve = true;
        for (auto& row : request.observations) {
            row.problem.solver_options = row.problem.solver_options.resolved(options);
            row.final_problem.solver_options = row.final_problem.solver_options.resolved(options);
            if (row.countercurrent)
                for (auto& stage : row.countercurrent->stages) stage.solver_options = stage.solver_options.resolved(options);
        }
        return request;
    }

    Impl(FitRequest input, FitResult& result, std::vector<double> weights,
         std::optional<MeasurementChart> measured = {}, bool admitted = false,
         std::optional<std::chrono::steady_clock::time_point> run_deadline = {})
        : request(prepare(std::move(input), !measured && !admitted)), result(result),
          measurement(measured ? std::move(*measured) : MeasurementChart(request)),
          graph(request.observations, request.uncertainty ? &measurement.membership : nullptr, &weights),
          weights(std::move(weights)), compiled_admission(!measured),
          deadline(run_deadline ? *run_deadline : request.controls.maximum_elapsed_time_seconds > 0
              ? Clock::now() + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(request.controls.maximum_elapsed_time_seconds))
              : Clock::time_point::max()) {
        if (request.uncertainty)
            for (std::size_t i = 0; i < request.observations.size(); ++i)
                if (this->weights[i] > 0 && request.observations[i].kind != ObservationKind::Stability)
                    this->weights[i] = request.observations[i].scale / request.uncertainty->output_sigma[i];
    }

    const FitRequest request;
    FitResult& result;
    const MeasurementChart measurement;
    const PreparedRows graph;
    std::vector<double> weights;
    const bool compiled_admission;
    const std::size_t n = request.observations.size(), parameters = request.coordinates.coordinates.size();
    const std::size_t raw = request.coordinates.physical_count() + request.holds.size(), latent = measurement.width();
    const std::unique_ptr<ceres::LossFunction> loss = make_loss(request.controls.loss);
    const PriorRows prior{request, width()};
    const bool capped = contains(ObservationKind::SaturationCappedAdditionEnthalpy), stability = contains(ObservationKind::Stability);
    const bool reactions = has_reaction_coordinates(request.coordinates);
    RowLists partitions = indexed_rows(RowIndices(n), 1);
    std::optional<Trial> accepted;
    std::vector<std::pair<std::vector<double>, Prediction>> stability_history;
    std::size_t trials = 0;
    bool terminal = false, poll_cancel = false, design_row = false;
    std::function<void(std::size_t, ObservationStatus, const std::string&, std::optional<double>)> report_refusal;
    using Clock = std::chrono::steady_clock;
    Clock::time_point deadline;

    bool contains(ObservationKind kind) const {
        return std::any_of(request.observations.begin(), request.observations.end(), [&](const auto& row) { return row.kind == kind; });
    }
    RowLayout layout(bool columns) const { return {columns ? raw : 0, columns ? latent : 0, bool(request.uncertainty), stability, capped}; }
    std::size_t width() const { return parameters + latent; }
    std::vector<double> scales() const {
        std::vector<double> values;
        for (const auto& c : request.coordinates.coordinates) values.push_back(c.scale);
        for (const auto& c : measurement.columns) values.push_back(c.affine.scale);
        return values;
    }
    bool robust_row(std::size_t i) const {
        return i < n && weights[i] > 0.0 && request.observations[i].kind != ObservationKind::Stability;
    }
    std::size_t multiplicity(std::size_t i) const {
        return request.multiplicities.empty() ? 1 : request.multiplicities[i];
    }
    auto bounds() const {
        auto box = request.coordinates.optimizer_bounds();
        measurement.bounds(box);
        return box;
    }
    void map_gradient(const ObservationEvaluation& rows, const EvaluatedCoordinates& chart, std::size_t row,
                      double slope, double* mapped) const {
        if (parameters) chain(request, chart.map, slope, rows.gradient.data() + row * raw, mapped);
        for (std::size_t c = 0; c < latent; ++c)
            mapped[parameters + c] = slope * rows.input_gradient[row * latent + c] * measurement.columns[c].affine.scale;
    }

    void start_workers(int requested) {
        if (current_candidate && current_candidate->probe)
            current_candidate->probe(current_candidate->batch, current_candidate->index, requested);
        poll_cancel = true;
        const auto count = std::min(n, fit_workers(requested));
        if (count < 2) return;
        RowIndices owner(n), load(count), heat_load(count), heat_groups;
        std::vector<std::pair<Observation, std::size_t>> pressure_groups;
        std::size_t rank = 0;
        const auto share = (n + count - 1) / count;
        for (std::size_t i = 0; i < n; ++i) {
            const auto& row = request.observations[i];
            if (graph.anchor[i] != i) {
                owner[i] = owner[graph.anchor[i]];
                continue;
            }
            if (electrolyte_observation(row.kind)) {
                ++load.front();
                continue;
            }
            if (row.kind == ObservationKind::Stability && row.pressure_reference) {
                auto reference = pressure_reference_row(row);
                const auto prior = std::find_if(pressure_groups.begin(), pressure_groups.end(),
                    [&](const auto& entry) { return same_state(reference, entry.first); });
                if (prior != pressure_groups.end()) {
                    owner[i] = prior->second;
                    ++load[owner[i]];
                    continue;
                }
                pressure_groups.emplace_back(std::move(reference), rank % count);
            }
            owner[i] = rank++ % count;
            if (row.kind == ObservationKind::AdditionEnthalpy) {
                const auto prior = std::find_if(heat_groups.begin(), heat_groups.end(), [&](std::size_t j) {
                    return heat_load[owner[j]] < share && equilibrium::same_problem_state(row.problem, request.observations[j].problem);
                });
                if (prior == heat_groups.end()) {
                    owner[i] = std::min_element(load.begin(), load.begin() + std::min(rank, count)) - load.begin();
                    heat_groups.push_back(i);
                } else owner[i] = owner[*prior];
                ++heat_load[owner[i]];
            }
            ++load[owner[i]];
        }
        partitions = indexed_rows(owner, *std::max_element(owner.begin(), owner.end()) + 1);
    }

    void prepare_model(Trial& trial, bool same_point) {
        const auto& point = trial.point;
        require(point.size() == width(), "complete optimizer width");
        auto& chart = trial.rows.chart;
        if (same_point) {
            trial.model = accepted->model;
            trial.observations = accepted->observations;
            trial.partitions = accepted->partitions;
            chart = accepted->rows.chart;
            return;
        }
        trial.partitions.resize(partitions.size());
        const std::vector<double> coordinates(point.begin(), point.begin() + parameters);
        chart = accepted && core::bitwise_equal(point.data(), parameters, accepted->point.data(), parameters)
            ? accepted->rows.chart : evaluate_coordinates(request.parameters, request.coordinates, coordinates, request.holds,
                request.thermochemistry, request.controls.solver_options);
        if (reactions || latent) {
            auto rows = std::make_shared<std::vector<Observation>>(request.observations);
            if (reactions) {
                auto calibration = request.calibration_laws;
                chart.reaction_laws = request.coordinates.apply(*rows, coordinates, true, &calibration);
            }
            measurement.apply(request, point, *rows);
            trial.observations = std::move(rows);
        }
        trial.model = accepted && core::bitwise_equal(chart.physical.data(), chart.active.size(),
            accepted->rows.chart.physical.data(), chart.active.size()) ? accepted->model
            : std::make_shared<HelmholtzModel>(chart.parameters, chart.active, request.thermochemistry, request.controls.solver_options);
    }

    const Trial* density_seed(const Trial& trial) const {
        if (accepted && std::equal(trial.rows.chart.physical.begin(), trial.rows.chart.physical.end(),
            accepted->rows.chart.physical.begin(), accepted->rows.chart.physical.end(), [](double a, double b) {
                return std::isfinite(a) && std::isfinite(b)
                    && std::abs(a - b) / std::max({1.0, std::abs(a), std::abs(b)}) <= policy::FIT_DENSITY_PARAMETER_FRACTION.value;
            })) return &*accepted;
        return nullptr;
    }

    const CalibrationLaws& calibration_laws(const Trial& trial) const {
        return reactions && !request.calibration_laws.empty() ? trial.rows.chart.reaction_laws : request.calibration_laws;
    }

    Prediction solve_row(const Trial& trial, Trial::Partition& cache, std::size_t partition,
                         const std::vector<Observation>& rows, std::size_t i, const Trial* seed) const {
        const auto& row = rows[i];
        const auto g = graph.anchor[i];
        const auto* previous = accepted ? &accepted->partitions[partition].centers.at(g).prediction : nullptr;
        const auto& prior = seed && seed->observations ? (*seed->observations)[i] : row;
        using K = ObservationKind;
        const bool unchanged = row.kind == K::Stability || !request.uncertainty
            || (row.kind == K::SaturationCappedAdditionEnthalpy && measurement.membership[i] == n)
            || (pressure_closed(row.kind) ? core::bitwise_equal(std::array{row.temperature, row.pressure}, std::array{prior.temperature, prior.pressure})
                && core::bitwise_equal(row.composition, prior.composition) && row.branch == prior.branch : same_state(row, prior));
        if (!unchanged) seed = nullptr;
        const auto admission = insertion_observation(row.kind) ? graph.select(g, rows, &weights)
            : compiled_admission ? graph.select(g, rows) : std::vector<const Observation*>{};
        static const std::optional<equilibrium::EquilibriumResult> cold;
        const auto& start = previous ? previous->solved : cold;
        set_previous_initial(cache.references, previous);
        auto value = predict(*trial.model, row, start, {}, &cache.references,
            seed ? &seed->partitions[partition].centers.at(g).prediction : nullptr, seed ? seed->model.get() : nullptr,
            seed && core::bitwise_equal(trial.rows.chart.physical, seed->rows.chart.physical), deadline, admission, false, nullptr, nullptr, calibration_laws(trial));
        if (value.status != ObservationStatus::Available && start && row.kind != K::SaturationCappedAdditionEnthalpy
            && row.kind != K::Stability && !request.expired()) {
            auto retry = predict(*trial.model, row, {}, std::move(value.compiled), &cache.references, nullptr, nullptr, false, deadline, admission, false, nullptr, nullptr, calibration_laws(trial));
            core::retain_first(retry.first_numerical_failure, value.first_numerical_failure, true);
            return retry;
        }
        // Intermediate stability solves need the minimizing trial and tied action operands.
        if (value.stability && poll_cancel) {
            auto& stability = *value.stability;
            for (std::size_t t = 0; t < stability.report.trials.size(); ++t) {
                if (t == stability.minimizing_trial) continue;
                auto& source = stability.report.trials[t];
                equilibrium::StabilityTrial kept;
                kept.seed = std::move(source.seed);
                if (stability.available && stability.coincident_supports && std::binary_search(stability.minima.begin(), stability.minima.end(), t)) {
                    kept.composition = std::move(source.composition);
                    for (const auto* key : {"volume_m3_per_mol", "numerical_plane_value_error_over_rt"})
                        kept.quantities.insert(source.quantities.extract(key));
                }
                source = std::move(kept);
            }
        }
        return value;
    }

    std::vector<PredictionGradient> differentiate_rows(const Trial& trial, Trial::Partition& cache,
        const std::vector<Observation>& rows, std::size_t i, const Prediction& value) const {
        const auto& row = rows[i];
        std::vector<ObservationInputDirection> directions;
        for (const auto& column : measurement.columns) if (measurement.membership[i] == column.group) {
            ObservationInputDirection direction;
            direction.state.feed_amounts_mol = column.feed_direction;
            direction.state.active_parameters.resize(trial.rows.chart.active.size());
            direction.state.temperature_k = column.kind == InputKind::Temperature;
            direction.state.pressure_pa = column.kind == InputKind::Pressure;
            direction.molality = column.kind == InputKind::Molality;
            directions.push_back(std::move(direction));
        }
        if (pressure_closed(row.kind) && !batchable(row.kind) && directions.empty()) return {differentiate(*trial.model, row, value)};
        return differentiate_group(*trial.model, graph.select(graph.anchor[i], rows, &weights), value, request.coordinates, directions,
            [&](const double* gradient, double* mapped) { chain(request, trial.rows.chart.map, 1, gradient, mapped); }, &cache.references, calibration_laws(trial));
    }

    void record_row(ObservationEvaluation& out, std::size_t j, std::size_t i, const Prediction& value) const {
        out.statuses[j] = value.status;
        out.predictions[j] = value.value.value_or(NAN);
        if (value.saturation) out.saturation_predictions[j] = value;
        if (request.observations[i].kind == ObservationKind::Stability) out.stability_predictions[j] = value;
        if (!request.uncertainty || value.status != ObservationStatus::Available) return;
        auto& densities = out.state_densities[j];
        if (value.activity) densities.push_back(value.activity->state.molar_density);
        if (value.state) densities.push_back(value.state->molar_density);
        if (value.solved) densities = value.solved->molar_densities;
        if (value.reference) {
            out.reference_values[j].assign(value.reference->log_fugacity.begin(), value.reference->log_fugacity.end());
            if (value.reference->pure_solvent_log_fugacity) out.reference_values[j].push_back(*value.reference->pure_solvent_log_fugacity);
            if (value.reference->solvent_state) densities.push_back(value.reference->solvent_state->molar_density);
        }
    }

    std::optional<Failure> sweep(Trial& trial, std::size_t partition, const Trial* seed,
                                 ObservationEvaluation& out) const {
        std::size_t i = 0, j = 0;
        const auto retain = [&](const auto& failure) {
            if (failure && !out.first_numerical_failure) {
                out.first_numerical_failure = failure;
                out.first_numerical_failure_observation = i;
            }
        };
        try {
            auto& cache = trial.partitions[partition];
            const auto& rows = trial.observations ? *trial.observations : request.observations;
            const auto& owned = partitions[partition];
            layout(trial.columns).visit([&](auto member, std::size_t stride) { (out.*member).resize((partition ? owned.size() : n) * stride); });
            std::map<std::size_t, std::vector<PredictionGradient>> actions;
            for (std::size_t k = 0; k < owned.size(); ++k) {
                i = owned[k];
                j = partition ? k : i;
                if (weights[i] == 0) continue;
                if (poll_cancel) check_fit_interrupt();
                if (request.expired())
                    return Failure{i, i, ObservationStatus::NotEvaluated, trial.columns, "fit evaluation time limit reached"};
                const auto g = graph.anchor[i];
                const bool single = graph.members[g].size() == 1;
                Trial::Center scratch;
                auto& center = terminal && single ? scratch : cache.centers[g];
                auto& value = center.prediction;
                if (!value.value && !has_projection_center(rows[i], value)) value = solve_row(trial, cache, partition, rows, i, seed);
                else if (center.row != i) project_prediction(*trial.model, rows[i], value, calibration_laws(trial));
                center.row = i;
                retain(value.first_numerical_failure);
                record_row(out, j, i, value);
                const auto reported = [&](const auto& refusal) {
                    if (!report_refusal || !has_projection_center(rows[i], value)) return false;
                    out.statuses[j] = refusal.status;
                    report_refusal(i, refusal.status, refusal.message, value.value);
                    return true;
                };
                if (value.status != ObservationStatus::Available) {
                    if (reported(value)) continue;
                    return Failure{i, i, value.status, trial.columns, value.message, {}, value.refusal_convergence};
                }
                out.residuals[j] = *value.residual;
                if (!trial.columns) continue;

                std::vector<PredictionGradient> scratch_columns;
                auto& columns = single ? scratch_columns : actions[g];
                if (columns.empty()) columns = differentiate_rows(trial, cache, rows, i, value);
                const auto& gradient = columns.at(graph.action_index[i]);
                retain(gradient.first_numerical_failure);
                if (gradient.status != ObservationStatus::Available) {
                    if (reported(gradient)) continue;
                    return Failure{i, i, gradient.status, true, gradient.message, gradient.parameter_actions, gradient.refusal_convergence, gradient.virial_columns};
                }
                if (value.stability && !gradient.raw_minimum.empty()) {
                    auto& mapped = out.stability_predictions[j]->stability_raw_gradient;
                    mapped.resize(width());
                    chain(request, trial.rows.chart.map, 1, gradient.raw_minimum.data(), mapped.data());
                }
                std::copy_n(gradient.value.begin(), std::min(raw, gradient.value.size()), out.gradient.begin() + j * raw);
                std::size_t local = raw;
                for (std::size_t c = 0; c < latent; ++c) if (measurement.membership[i] == measurement.columns[c].group)
                    out.input_gradient[j * latent + c] = gradient.value.at(local++);
            }
            return {};
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            return trial_failure(trial, out, error, i, j);
        }
    }

    Failure trial_failure(const Trial& trial, ObservationEvaluation& out, const std::exception& error,
                          std::size_t i, std::size_t j) const {
        if (!out.first_numerical_failure) out.first_numerical_failure_observation = i;
        retain_density_failure(out.first_numerical_failure, error, "fit trial");
        const auto* cause = dynamic_cast<const core::ConvergenceFailure*>(&error);
        return {i, j < out.statuses.size() && out.statuses[j] == ObservationStatus::Available ? i : n,
            ObservationStatus::InadmissibleTrial, trial.columns, error.what(), {}, cause ? std::optional(cause->record) : std::nullopt};
    }

    std::optional<Failure> evaluate_rows(Trial& trial, std::size_t partition, const Trial* seed,
                                         ObservationEvaluation& out) const {
        if (!compute_cpu_directory) return sweep(trial, partition, seed, out);
        // #405/#498: CPU charged to this worker, excluding profile setup and writing.
        std::ofstream file(std::string(compute_cpu_directory) + "/" + std::to_string(process_id())
            + "-" + std::to_string(partition) + ".csv", std::ios::app);
        if (!file) throw std::runtime_error("fit compute CPU output unavailable");
        const auto cpu = [] {
#ifdef _WIN32
            FILETIME created, exited, kernel, user;
            if (!GetThreadTimes(GetCurrentThread(), &created, &exited, &kernel, &user)) throw std::runtime_error("fit compute CPU clock unavailable");
            const auto ticks = [](FILETIME t) { return (static_cast<unsigned long long>(t.dwHighDateTime) << 32) | t.dwLowDateTime; };
            return double(ticks(kernel) + ticks(user)) * 1e-7;
#else
            timespec value{};
            if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &value)) throw std::runtime_error("fit compute CPU clock unavailable");
            return double(value.tv_sec) + double(value.tv_nsec) * 1e-9;
#endif
        };
        const double start = cpu();
        auto result = sweep(trial, partition, seed, out);
        const double elapsed = cpu() - start;
        file << trials << ',' << partition << ',' << trial.columns << ',' << std::setprecision(17) << elapsed << '\n';
        file.flush();
        if (!file) throw std::runtime_error("fit compute CPU output failed");
        return result;
    }

    // EqID: robust_fit_objective
    std::optional<Failure> objective(Trial& trial) const {
        auto& out = trial.rows;
        out.weighted.reserve(n);
        if (loss) {
            out.robust_weights.resize(n);
            out.loss_curvature.resize(n);
        }
        double sum = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const double w = weights[i] * out.residuals[i];
            const double s = w * w;
            double value = s;
            if (loss && robust_row(i) && std::isfinite(s)) {
                double rho[3];
                loss->Evaluate(s, rho);
                value = multiplicity(i) * rho[0];
                out.robust_weights[i] = rho[1];
                out.loss_curvature[i] = loss_curvature(request.controls.loss, s, rho);
                if (!std::isfinite(out.robust_weights[i]) || !std::isfinite(out.loss_curvature[i]))
                    return Failure{i, i, ObservationStatus::Nonfinite, trial.columns, "loss derivatives not finite"};
            } else if (loss && weights[i] > 0.0) out.robust_weights[i] = 1.0;
            sum += value;
            if (!std::isfinite(s) || !std::isfinite(sum))
                return Failure{i, i, ObservationStatus::Nonfinite, trial.columns,
                    std::isfinite(w) ? "accumulated weighted cost not finite" : "weighted residual not finite"};
            // Preserve the default path's multiplication order.
            (request.observations[i].kind == ObservationKind::Stability ? out.stability_cost : out.data_cost)
                += loss ? 0.5 * value : 0.5 * w * w;
            out.weighted.push_back(w);
        }
        out.cost = 0.5 * sum;
        if (trial.columns) out.optimizer_gradient.resize((n + latent) * width());
        for (std::size_t i = 0; trial.columns && i < n; ++i) if (weights[i] > 0) {
            auto* mapped = out.optimizer_gradient.data() + i * width();
            map_gradient(out, out.chart, i, weights[i] * residual_slope(request.observations[i], out.predictions[i]), mapped);
            if (!Eigen::Map<const Eigen::VectorXd>(mapped, width()).allFinite())
                return Failure{i, i, ObservationStatus::Nonfinite, true, "optimizer Jacobian not finite"};
        }
        if (request.uncertainty)
            if (const char* cause = measurement.reconcile(out, trial.point, parameters, trial.columns))
                return Failure{n, n, ObservationStatus::Nonfinite, trial.columns, cause};
        trial.data_and_input_cost = out.cost;
        if (!request.priors.empty()) {
            prior.append(request, trial.point, out, trial.columns);
            if (!std::isfinite(out.cost))
                return Failure{n, n, ObservationStatus::Nonfinite, trial.columns, "prior penalty not finite"};
        }
        return {};
    }

    void transitions(const Trial& trial) {
        const auto& predictions = trial.rows.stability_predictions;
        if (predictions.empty()) return;
        stability_history.resize(n);
        for (std::size_t i = 0; i < n; ++i) if (predictions[i]) {
            auto& [point, previous] = stability_history[i];
            if (!point.empty()) {
                auto event = stability_transition(i, point, previous, trial.point, *predictions[i]);
                if (!event.kind.empty()) result.stability_transitions.push_back(std::move(event));
            }
            point = trial.point;
            previous.stability = predictions[i]->stability;
            previous.solved_request = predictions[i]->solved_request;
        }
    }

    void commit(Trial trial) {
        if (trial.columns)
            for (auto& cache : trial.partitions) clear_pressures(cache.references);
        accepted = std::move(trial);
    }

    bool at_point(const std::vector<double>& point) const { return accepted && core::bitwise_equal(accepted->point, point); }

    bool fail(const std::vector<double>& point, Failure failure, const ObservationEvaluation& rows) {
        const auto i = failure.observation;
        std::optional<double> central;
        if (i < rows.statuses.size() && rows.statuses[i] != ObservationStatus::NotEvaluated && std::isfinite(rows.predictions[i]))
            central = rows.predictions[i];
        record_failure(result, {trials, i, point, failure.status, std::move(failure.message), failure.jacobian,
            std::move(failure.parameter_actions), rows.first_numerical_failure, central, std::move(failure.convergence),
            std::move(failure.virial_columns)});
        return false;
    }

    bool evaluate(const std::vector<double>& point, bool columns, ObservationEvaluation& out, bool copy = true,
                  const std::function<bool(const ObservationEvaluation&)>& accept = {}) {
        core::Scope scope("fit_evaluation");
        const bool same_point = at_point(point);
        const bool hit = same_point && (!columns || accepted->columns);
        scope.probe("reuse", hit ? (accepted->columns ? 2.0 : 1.0) : same_point ? 3.0 : 0.0);
        if (hit) {
            if (copy) out = accepted->rows;
            return true;
        }
        if (request.expired()) {
            out.statuses.assign(n, ObservationStatus::NotEvaluated);
            return fail(point, {n, n, ObservationStatus::NotEvaluated, columns, "fit evaluation time limit reached"}, out);
        }
        ++trials;
        ++(columns ? result.jacobian_evaluations : result.residual_evaluations);
        Trial trial;
        trial.point = point;
        trial.columns = columns;
        auto& rows = trial.rows;
        rows.solver_options = request.controls.solver_options;
        std::optional<Failure> failure;
        try {
            prepare_model(trial, same_point);
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            failure = trial_failure(trial, rows, error, 0, 0);
        }
        struct PartitionResult {
            ObservationEvaluation rows;
            std::optional<Failure> failure;
        };
        std::vector<PartitionResult> results(failure ? 0 : partitions.size() - 1);
        if (!failure) {
            const auto* seed = same_point ? nullptr : density_seed(trial);
            run_fit_partitions(partitions.size(), partitions.size(), [&](std::size_t k) {
                if (k == 0) failure = evaluate_rows(trial, k, seed, rows);
                else {
                    auto& part = results[k - 1];
                    part.failure = evaluate_rows(trial, k, seed, part.rows);
                }
            });
        }
        for (std::size_t k = 0; k < results.size(); ++k) {
            const auto& indices = partitions[k + 1];
            auto& remote = results[k].failure;
            auto& part = results[k].rows;
            if (!rows.statuses.empty() && !(remote && part.statuses.empty())) layout(columns).visit([&](auto member, std::size_t stride) {
                auto& source = part.*member;
                auto& target = rows.*member;
                for (std::size_t j = 0; stride && j < indices.size(); ++j)
                    std::move(source.begin() + j * stride, source.begin() + (j + 1) * stride, target.begin() + indices[j] * stride);
            });
            if (remote && (!failure || remote->row < failure->row)) failure = std::move(remote);
            if (part.first_numerical_failure && (!rows.first_numerical_failure
                || part.first_numerical_failure_observation < rows.first_numerical_failure_observation)) {
                rows.first_numerical_failure = std::move(part.first_numerical_failure);
                rows.first_numerical_failure_observation = part.first_numerical_failure_observation;
            }
        }
        if (failure && failure->row < rows.statuses.size()) layout(columns).visit([&](auto member, std::size_t stride) {
            auto& field = rows.*member;
            std::fill(field.begin() + (failure->row + 1) * stride, field.end(), typename std::decay_t<decltype(field)>::value_type{});
        });
        if (!same_point && !terminal) transitions(trial);
        if (!failure && design_row) {
            rows.optimizer_gradient.resize(width());
            map_gradient(rows, rows.chart, 0, weights.front() * residual_slope(request.observations.front(), rows.predictions.front()),
                rows.optimizer_gradient.data());
            if (!all_finite(rows.optimizer_gradient))
                failure = Failure{0, 0, ObservationStatus::Nonfinite, true, "optimizer Jacobian not finite"};
        } else if (!failure) failure = objective(trial);
        const bool keep = !failure && (!accept || accept(rows));
        if (failure) {
            if (rows.first_numerical_failure_observation > failure->row) rows.first_numerical_failure.reset();
            if (!rows.saturation_predictions.empty()) result.saturation_predictions = rows.saturation_predictions;
            if (!rows.stability_predictions.empty()) result.stability_predictions = rows.stability_predictions;
            out = std::move(rows);
            return fail(point, std::move(*failure), out);
        }
        if (!keep) return false;
        if (terminal) out = std::move(rows);
        else {
            core::retain_first(result.first_numerical_failure, rows.first_numerical_failure);
            if (copy) out = rows;
            commit(std::move(trial));
        }
        return true;
    }

    const ObservationEvaluation* evaluated_point(const std::vector<double>& point, bool columns) {
        ObservationEvaluation scratch;
        return evaluate(point, columns, scratch, false) ? &accepted->rows : nullptr;
    }
    bool objective_gradient(const ObservationEvaluation& rows, std::vector<double>& out) const {
        const auto count = rows.weighted.size();
        const Eigen::Map<const RowMatrix> j(rows.optimizer_gradient.data(), count, width());
        out.resize(width());
        const Eigen::Map<const Eigen::VectorXd> residual(rows.weighted.data(), count);
        Eigen::Map<Eigen::VectorXd> gradient(out.data(), width());
        if (loss) {
            Eigen::VectorXd score = residual;
            for (std::size_t i = 0; i < n; ++i)
                if (robust_row(i)) score[i] *= rows.robust_weights[i] * multiplicity(i);
            gradient.noalias() = j.transpose() * score;
        } else gradient.noalias() = j.transpose() * residual;
        return all_finite(out);
    }
    bool gradient_at(const std::vector<double>& point, std::vector<double>& out) {
        const auto* rows = evaluated_point(point, true);
        if (!rows) return false;
        const auto count = rows->weighted.size();
        return objective_gradient(*rows, out)
            || fail(point, {count, count, ObservationStatus::Nonfinite, true, "weighted objective gradient not finite"}, *rows);
    }
};

ObservationEvaluator::ObservationEvaluator(const FitRequest& request, FitResult& failures, const std::vector<std::size_t>& rows)
    : ObservationEvaluator(request, failures, rows, false) {}
ObservationEvaluator::ObservationEvaluator(const FitRequest& request, FitResult& failures,
    const std::vector<std::size_t>& rows, bool admitted) {
    for (const auto& coordinate : request.coordinates.coordinates)
        if (coordinate.reaction && coordinate.reaction->shift()) {
            validate(request.coordinates, request.parameters, request.observations, request.thermochemistry, request.calibration_laws);
            break;
        }
    std::vector<double> selection(request.observations.size(), 0.0);
    for (const auto row : rows) { require(row < selection.size(), "evaluator row"); selection[row] = 1.0; }
    auto canonical = request;
    if (empty_uncertainty(canonical)) canonical.uncertainty.reset();
    canonical.controls.loss = {};
    canonical.priors.clear();
    auto measurement = admitted ? std::optional{MeasurementChart(canonical)} : std::nullopt;
    impl_ = std::make_shared<Impl>(std::move(canonical), failures, std::move(selection), std::move(measurement),
        false, request.evaluation_deadline);
}
bool ObservationEvaluator::evaluate(const std::vector<double>& optimizer, bool columns, ObservationEvaluation& out) {
    if (!impl_->evaluate(optimizer, columns, out)) return false;
    if (columns) {
        out.residual_optimizer_gradient = out.optimizer_gradient;
        out.optimizer_gradient.resize(out.predictions.size() * optimizer.size());
        // Whitening mixes objective rows. The raw prediction Jacobian always uses its own physical actions.
        for (std::size_t i = 0; i < out.predictions.size(); ++i)
            if (out.statuses[i] == ObservationStatus::Available)
                impl_->map_gradient(out, out.chart, i, 1.0, out.optimizer_gradient.data() + i * optimizer.size());
    }
    return true;
}

namespace {
std::vector<int> select_held(const std::vector<double>& point, const std::vector<double>& gradient,
                            const std::vector<double>& lower, const std::vector<double>& upper) {
    std::vector<int> held;
    for (std::size_t c = 0; c < point.size(); ++c)
        if (lower[c] == upper[c] || (point[c] - lower[c] < policy::FIT_ACTIVE_BOUND_DISTANCE.value && gradient[c] > 0.0)
            || (upper[c] - point[c] < policy::FIT_ACTIVE_BOUND_DISTANCE.value && gradient[c] < 0.0))
            held.push_back(static_cast<int>(c));
    return held;
}

// The optimizer's chart of the box, in place of Ceres' bounds: held coordinates are fixed; a step leaving
// the box is shortened along its own direction to the first bound it meets (clamping one component keeps
// the rest of a step computed as if that bound could be crossed), clamping coordinates already on it. As
// the callback it ends a round on accepted new bound contact or a coordinate joining the held set, not on release.
class BoxChart final : public ceres::Manifold, public ceres::IterationCallback {
public:
    BoxChart(const std::vector<double>& u, const std::vector<double>& lower, const std::vector<double>& upper,
             const std::vector<int>& held,
             ObservationEvaluator::Impl& evaluator)
        : u_(u), lower_(lower), upper_(upper), subset_(static_cast<int>(u.size()), held), held_(held), evaluator_(evaluator) {
        for (int c = 0; c < int(lower.size()); ++c)
            if (std::find(held.begin(), held.end(), c) == held.end()) free_.push_back(c);
        for (const int c : free_) at_bound_.push_back(side(u[c], c));
    }
    int side(double value, int c) const { return value == lower_[c] ? -1 : value == upper_[c] ? 1 : 0; }  // Plus writes bounds exactly
    ceres::CallbackReturnType operator()(const ceres::IterationSummary& summary) override {
        if (summary.iteration > 0 && !summary.step_is_successful) return ceres::SOLVER_CONTINUE;
        std::vector<double> gradient;
        // Ceres evaluates the accepted Jacobian and updates u_ before user callbacks: this is a cache hit.
        if (!evaluator_.gradient_at(u_, gradient)) return ceres::SOLVER_ABORT;
        const auto next = select_held(u_, gradient, lower_, upper_);
        bool contact = false;
        for (std::size_t k = 0; summary.iteration > 0 && summary.step_is_successful && k < free_.size(); ++k) {
            contact = contact || (side(u_[free_[k]], free_[k]) != 0 && side(u_[free_[k]], free_[k]) != at_bound_[k]);
            at_bound_[k] = side(u_[free_[k]], free_[k]);
        }
        const bool join = !std::includes(held_.begin(), held_.end(), next.begin(), next.end());
        return summary.iteration > 0 && (contact || join)
            ? ceres::SOLVER_TERMINATE_SUCCESSFULLY : ceres::SOLVER_CONTINUE;
    }
    int AmbientSize() const override { return static_cast<int>(lower_.size()); }
    int TangentSize() const override { return static_cast<int>(free_.size()); }
    const std::vector<int>& free() const { return free_; }
    bool Plus(const double* x, const double* delta, double* out) const override {
        double alpha = 1.0;
        std::size_t limit = free_.size();
        for (std::size_t k = 0; k < free_.size(); ++k) {
            const int c = free_[k];
            const double bound = delta[k] < 0.0 ? lower_[c] : upper_[c];
            if (std::abs(bound - x[c]) >= policy::FIT_ACTIVE_BOUND_DISTANCE.value
                && (x[c] + delta[k] - bound) * delta[k] > 0.0 && (bound - x[c]) / delta[k] < alpha) {
                alpha = (bound - x[c]) / delta[k];
                limit = k;
            }
        }
        std::copy(x, x + lower_.size(), out);
        for (std::size_t k = 0; k < free_.size(); ++k)
            out[free_[k]] = std::clamp(x[free_[k]] + alpha * delta[k], lower_[free_[k]], upper_[free_[k]]);
        if (limit < free_.size()) out[free_[limit]] = delta[limit] < 0.0 ? lower_[free_[limit]] : upper_[free_[limit]];
        return true;
    }
    bool PlusJacobian(const double* x, double* j) const override { return subset_.PlusJacobian(x, j); }
    bool Minus(const double* y, const double* x, double* delta) const override { return subset_.Minus(y, x, delta); }
    bool MinusJacobian(const double* x, double* j) const override { return subset_.MinusJacobian(x, j); }

private:
    const std::vector<double>& u_;
    const std::vector<double>& lower_;
    const std::vector<double>& upper_;
    ceres::SubsetManifold subset_;
    std::vector<int> free_;
    std::vector<int> at_bound_;
    std::vector<int> held_;
    ObservationEvaluator::Impl& evaluator_;
};

double projected_gradient_norm(const std::vector<double>& point, const std::vector<double>& gradient,
                               const std::vector<double>& lower, const std::vector<double>& upper) {
    double norm = 0.0;
    for (std::size_t c = 0; c < point.size(); ++c)
        norm = std::max(norm, std::abs(std::clamp(gradient[c], point[c] - upper[c], point[c] - lower[c])));
    return norm;
}

bool cost_roundoff_stop(std::string_view message, double relative_roundoff) {
    // Ceres 2.2 exposes the stopping criterion and the last relative change only in its summary text.
    constexpr std::string_view prefix = "Function tolerance reached. |cost_change|/cost: ";
    if (message.substr(0, prefix.size()) != prefix) return false;
    message.remove_prefix(prefix.size());
    double change = 0.0;
    return core::parse_decimal_double(message, change) && change <= relative_roundoff;
}

Eigen::VectorXd stationarity_step(const ObservationEvaluator::Impl& evaluator, const std::vector<int>& free,
                                  const std::vector<double>& gradient) {
    const auto& rows = evaluator.accepted->rows;
    const auto count = static_cast<Eigen::Index>(rows.weighted.size());
    const Eigen::Map<const RowMatrix> full(rows.optimizer_gradient.data(), count, evaluator.width());
    const Eigen::MatrixXd jacobian = full(Eigen::all, free);
    const Eigen::VectorXd rhs = -Eigen::Map<const Eigen::VectorXd>(gradient.data(), gradient.size())(free);
    Eigen::VectorXd curvature = Eigen::VectorXd::Ones(count);
    for (std::size_t i = 0; evaluator.loss && i < evaluator.n; ++i)
        if (evaluator.robust_row(i)) curvature[i] = evaluator.multiplicity(i) * rows.loss_curvature[i];
    Eigen::LLT<Eigen::MatrixXd> factor(jacobian.transpose() * curvature.asDiagonal() * jacobian);
    if (factor.info() != Eigen::Success && evaluator.loss) {
        // The signed linearized information can be indefinite. Use the positive IRLS model for its step.
        for (std::size_t i = 0; i < evaluator.n; ++i)
            if (evaluator.robust_row(i)) curvature[i] = evaluator.multiplicity(i) * rows.robust_weights[i];
        factor.compute(jacobian.transpose() * curvature.asDiagonal() * jacobian);
    }
    if (factor.info() != Eigen::Success) return {};
    return factor.solve(rhs);
}

std::optional<FitTermination> refine_stationarity(ObservationEvaluator::Impl& evaluator,
    std::vector<double>& point, std::vector<double>& gradient, const std::vector<double>& lower,
    const std::vector<double>& upper, const ceres::Solver::Options& options, const std::string& message,
    int remaining, std::chrono::steady_clock::time_point started,
    std::optional<std::chrono::steady_clock::time_point> run_deadline) {
    using T = FitTermination;
    using Clock = std::chrono::steady_clock;
    const auto& initial = evaluator.accepted->rows;
    // A subtraction compares two rounded sums of nonnegative row costs.
    const double relative_roundoff = 2.0 * std::numeric_limits<double>::epsilon() * initial.weighted.size();
    if (initial.cost <= 0.0 || !cost_roundoff_stop(message, relative_roundoff)) return {};
    const double tolerance = options.gradient_tolerance;
    double norm = projected_gradient_norm(point, gradient, lower, upper);
    if (!(norm > tolerance)) return {};
    const auto elapsed = [started] { return std::chrono::duration<double>(Clock::now() - started).count(); };
    const double budget = run_deadline ? std::chrono::duration<double>(*run_deadline - started).count()
                                       : evaluator.request.controls.maximum_elapsed_time_seconds;
    double best_cost = initial.cost;
    bool refining = false;
    while (norm > tolerance) {
        if (remaining <= 0) return T::IterationLimit;
        if (elapsed() >= budget) return T::TimeLimit;
        const auto iteration_started = elapsed();
        BoxChart box(point, lower, upper, select_held(point, gradient, lower, upper), evaluator);
        if (box.free().empty()) break;
        const Eigen::VectorXd step = stationarity_step(evaluator, box.free(), gradient);
        if (step.size() == 0 || !step.allFinite()) break;
        const double roundoff = relative_roundoff * best_cost;
        if (!refining) {
            const Eigen::Map<const Eigen::VectorXd> g(gradient.data(), gradient.size());
            // A Ceres step can also round to zero after trust-region shrinkage far from a minimum.
            const double predicted_reduction = 0.5 * std::abs(g(box.free()).dot(step));
            if (predicted_reduction > roundoff) return {};
            refining = true;
        }
        std::vector<double> trial(point.size()), trial_gradient;
        bool improved = false;
        for (double damping = 1.0; remaining > 0; damping *= 0.5) {
            if (elapsed() >= budget) return T::TimeLimit;
            check_fit_interrupt();
            const Eigen::VectorXd delta = damping * step;
            box.Plus(point.data(), delta.data(), trial.data());
            if (trial == point) break;
            --remaining;
            const double trial_started = damping == 1.0 ? iteration_started : elapsed();
            ObservationEvaluation rejected;
            improved = evaluator.evaluate(trial, true, rejected, false, [&](const ObservationEvaluation& rows) {
                if (elapsed() >= budget || rows.cost - best_cost > roundoff) return false;
                if (!evaluator.objective_gradient(rows, trial_gradient))
                    return evaluator.fail(trial, {rows.weighted.size(), rows.weighted.size(),
                        ObservationStatus::Nonfinite, true, "weighted objective gradient not finite"}, rows);
                const double candidate = projected_gradient_norm(trial, trial_gradient, lower, upper);
                if (candidate >= norm) return false;
                norm = candidate;
                best_cost = std::min(best_cost, rows.cost);
                return true;
            });
            evaluator.result.iteration_seconds.push_back(elapsed() - trial_started);
            evaluator.result.iteration_costs.push_back(evaluator.accepted->rows.cost);
            if (improved) {
                point = std::move(trial);
                gradient = std::move(trial_gradient);
                break;
            }
        }
        if (elapsed() >= budget) return T::TimeLimit;
        if (!improved) break;
    }
    if (!refining) return {};
    if (norm <= tolerance) return T::Settled;
    return remaining <= 0 ? T::IterationLimit : T::CeresLimit;
}

class Cost final : public ceres::CostFunction {
public:
    Cost(ObservationEvaluator::Impl& evaluator, std::size_t count, RowIndices rows = {})
        : evaluator_(evaluator), rows_(std::move(rows)) {
        set_num_residuals(static_cast<int>(count));
        mutable_parameter_block_sizes()->push_back(static_cast<int>(evaluator.width()));
    }

    bool Evaluate(double const* const* parameters, double* residuals, double** jacobians) const override {
        const std::size_t width = evaluator_.width();
        const std::vector<double> optimizer(parameters[0], parameters[0] + width);
        const bool jacobian = jacobians != nullptr && jacobians[0] != nullptr;
        const auto* trial = evaluator_.evaluated_point(optimizer, jacobian);
        if (!trial) return false;
        if (rows_.empty()) {
            std::copy(trial->weighted.begin(), trial->weighted.end(), residuals);
            if (jacobian) std::copy(trial->optimizer_gradient.begin(), trial->optimizer_gradient.end(), jacobians[0]);
        } else for (std::size_t i = 0; i < rows_.size(); ++i) {
            residuals[i] = trial->weighted[rows_[i]];
            if (jacobian) std::copy_n(trial->optimizer_gradient.data() + rows_[i] * width, width, jacobians[0] + i * width);
        }
        return true;
    }

private:
    ObservationEvaluator::Impl& evaluator_;
    RowIndices rows_;
};

Eigen::Index jacobian_rank(const Eigen::VectorXd& singular) {
    return static_cast<Eigen::Index>(fit_jacobian_rank(singular.data(), singular.size()));
}

double spectral_norm(const Eigen::MatrixXd& rows) {
    return rows.cols() == 0 || rows.rows() == 0 ? 0.0 : Eigen::JacobiSVD<Eigen::MatrixXd>(rows).singularValues()[0];
}

bool has_negative_direction(Eigen::MatrixXd positive, Eigen::MatrixXd negative) {
    // Equilibrate both sets with the same column scales to remove optimizer-coordinate scaling.
    for (Eigen::Index c = 0; c < negative.cols(); ++c) {
        const double g = positive.rows() ? positive.col(c).cwiseAbs().maxCoeff() : 0.0;
        const double scale = std::max(g, negative.col(c).cwiseAbs().maxCoeff());
        if (scale == 0.0) continue;
        positive.col(c) /= scale;
        negative.col(c) /= scale;
    }
    if (!positive.allFinite() || !negative.allFinite()) return false;
    const Eigen::MatrixXd information = positive.transpose() * positive - negative.transpose() * negative;
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(information);
    if (eigen.info() != Eigen::Success) return false;
    const Eigen::VectorXd direction = eigen.eigenvectors().col(0);
    // Compare the full projection norms. Their order gives the sign of the difference of squares.
    const auto projection_scale = [&](const Eigen::MatrixXd& rows) {
        return (rows.cwiseAbs() * direction.cwiseAbs()).stableNorm();
    };
    const double rounding = std::numeric_limits<double>::epsilon()
        * (direction.size() + std::max(positive.rows(), negative.rows()))
        * (projection_scale(positive) + projection_scale(negative));
    return (negative * direction).stableNorm() - (positive * direction).stableNorm() > rounding;
}

// EqID: robust_fit_information
FitCovarianceStatus inverse_information(const Eigen::MatrixXd& jacobian, const Eigen::VectorXd& curvature,
                                      FitCovariance& cov, Eigen::MatrixXd& inverse, bool* refit_negative_curvature) {
    using C = FitCovarianceStatus;
    const auto width = jacobian.cols();
    Eigen::MatrixXd positive((curvature.array() > 0).count(), width), negative((curvature.array() < 0).count(), width);
    Eigen::Index p = 0, n = 0;
    for (Eigen::Index i = 0; i < curvature.size(); ++i) {
        if (curvature[i] > 0) positive.row(p++) = std::sqrt(curvature[i]) * jacobian.row(i);
        if (curvature[i] < 0) negative.row(n++) = std::sqrt(-curvature[i]) * jacobian.row(i);
    }
    if (!positive.allFinite() || !negative.allFinite()) return C::Unavailable;
    if (refit_negative_curvature && n) *refit_negative_curvature = has_negative_direction(positive, negative);
    if (!p) return spectral_norm(negative) > 0.0 ? C::IndefiniteInformation : C::SingularInformation;
    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(positive, Eigen::ComputeFullV);
    const auto& singular = svd.singularValues();
    const auto rank = jacobian_rank(singular);
    cov.information_singular_values.assign(singular.data(), singular.data() + singular.size());
    if (!n) {
        if (rank < width) return C::SingularInformation;
        inverse = svd.matrixV() * singular.cwiseAbs2().cwiseInverse().asDiagonal() * svd.matrixV().transpose();
        return C::Available;
    }
    const double epsilon = std::numeric_limits<double>::epsilon();
    if (rank < width && spectral_norm(negative * svd.matrixV().rightCols(width - rank)) > epsilon * spectral_norm(negative))
        return C::IndefiniteInformation;
    if (!rank) return C::SingularInformation;
    const Eigen::MatrixXd scaled = svd.matrixV().leftCols(rank) * singular.head(rank).cwiseInverse().asDiagonal();
    const Eigen::MatrixXd k = negative * scaled;
    if (!k.allFinite()) return C::Unavailable;
    const double norm = spectral_norm(k), squared = norm * norm;
    if (!std::isfinite(squared)) return C::Unavailable;
    cov.information_margin = 1.0 - squared;
    const double rounding = epsilon * (singular[0] / singular[rank - 1]) * std::max(1.0, squared);
    if (*cov.information_margin < -rounding) return C::IndefiniteInformation;
    if (rank < width || *cov.information_margin <= rounding) return C::SingularInformation;
    const Eigen::MatrixXd identity = Eigen::MatrixXd::Identity(width, width);
    const Eigen::LLT<Eigen::MatrixXd> llt(identity - k.transpose() * k);
    if (llt.info() != Eigen::Success) return C::Unavailable;
    inverse = scaled * llt.solve(identity) * scaled.transpose();
    return C::Available;
}

void prior_ratios(const FitRequest& request, const PriorRows& prior, const Eigen::MatrixXd& optimizer, FitCovariance& cov) {
    for (std::size_t k = 0; k < request.priors.size(); ++k) {
        const auto& block = request.priors[k];
        const auto count = block.coordinates.size();
        Eigen::VectorXd scale(count);
        for (std::size_t i = 0; i < count; ++i) scale[i] = request.coordinates.coordinates[block.coordinates[i]].scale;
        const Eigen::MatrixXd base = scale.asDiagonal() * optimizer(block.coordinates, block.coordinates) * scale.asDiagonal();
        auto& ratios = cov.prior_variance_ratio.emplace_back();
        for (std::size_t i = 0; i < count; ++i) ratios.push_back(base(i, i) / block.covariance[i * count + i]);
        auto& contrasts = cov.prior_contrast_variance_ratio.emplace_back();
        for (std::size_t i = 0; i < block.contrasts.size(); ++i) {
            const Eigen::Map<const Eigen::VectorXd> c(block.contrasts[i].data(), count);
            contrasts.push_back(c.dot(base * c) / prior.contrast_variances[k][i]);
        }
    }
}

FitCovarianceStatus covariance(FitResult& result, const ObservationEvaluator::Impl& evaluator,
    const std::vector<double>& loss_curvatures, const std::vector<double>& point,
    const std::vector<double>& lower, const std::vector<double>& upper, FitTermination termination) {
    auto& cov = result.covariance;
    const auto& request = evaluator.request;
    const auto n = evaluator.n;
    const auto& set = request.coordinates;
    const auto width = static_cast<Eigen::Index>(point.size());
    const bool robust = robust_loss(request), has_prior = !request.priors.empty();
    cov.assumption = "unit-variance weighted residuals, independent errors and a regular local "
                     "linearization at an interior point; multiply by variance_factor for an "
                     "unknown common variance; no claim under bounds, rank deficiency or model discrepancy";
    if (request.uncertainty) cov.assumption = std::string("known absolute ")
        + (request.uncertainty->covariance || request.uncertainty->correlation ? "joint Gaussian covariance" : "independent Gaussian sigmas")
        + "; local Gaussian linearization, with reconciled inputs eliminated; no common variance estimate";
    if (robust || has_prior) {
        const bool score = result.target_kind == "robust_score" || result.target_kind == "generalized_posterior";
        cov.assumption = score ? "linearized inverse objective curvature has no likelihood meaning"
            : has_prior ? "linearized inverse information is a local Laplace posterior covariance"
                        : "linearized inverse information for the declared proper residual likelihood";
        cov.assumption += "; assumes absolute inverse-variance weighting or declared absolute measurement uncertainties; "
                          "residual second derivatives are omitted";
        if (robust || !request.groups.empty())
            cov.assumption += "; linearized sandwich uses independent sampling groups and excludes the prior from the score";
    }
    const auto latent = result.reconciliation ? result.reconciliation->corrections.size() : 0;
    cov.objective_rows = objective_rows(request, latent, !robust && !has_prior);
    const auto& values = result.reconciliation ? result.reconciliation->jacobian : result.optimizer_jacobian;
    const auto observed_count = static_cast<Eigen::Index>(cov.objective_rows.size());
    const auto& prior_jacobian = evaluator.prior.jacobian;
    cov.column_scales = evaluator.scales();
    cov.data_rows = objective_rows(request, latent, false);
    if (has_prior) cov.prior_jacobian.assign(prior_jacobian.data(), prior_jacobian.data() + prior_jacobian.size());
    Eigen::MatrixXd jacobian(observed_count + prior_jacobian.rows(), width);
    jacobian.topRows(observed_count) = Eigen::Map<const RowMatrix>(values.data(), n + latent, width)(cov.objective_rows, Eigen::all);
    if (has_prior) {
        jacobian.bottomRows(prior_jacobian.rows()) = prior_jacobian;
        for (Eigen::Index i = 0; i < prior_jacobian.rows(); ++i) cov.objective_rows.push_back(n + latent + i);
    }
    if (cov.objective_rows.empty()) return FitCovarianceStatus::RankDeficient;
    const Eigen::JacobiSVD<Eigen::MatrixXd> svd(jacobian, Eigen::ComputeThinU | Eigen::ComputeThinV);
    const auto& singular = svd.singularValues();
    cov.singular_values.assign(singular.data(), singular.data() + singular.size());
    if (request.singular_vectors) {
        const RowMatrix right = svd.matrixV(), left = svd.matrixU();
        cov.right_vectors.assign(right.data(), right.data() + right.size());
        cov.left_vectors.assign(left.data(), left.data() + left.size());
    }
    const double floor = policy::FIT_RANK_RECIPROCAL_CONDITION.value * (singular.size() > 0 ? singular(0) : 0.0);
    cov.rank = static_cast<std::size_t>(jacobian_rank(singular));
    cov.data_rank = cov.rank;
    if (has_prior || (!robust && evaluator.stability)) {
        const auto& data = cov.data_rows;
        cov.data_rank = data.empty() ? 0 : jacobian_rank(Eigen::JacobiSVD<Eigen::MatrixXd>(
            Eigen::Map<const RowMatrix>(values.data(), n + latent, width)(data, Eigen::all)).singularValues());
    }
    result.rank_records.push_back({"weighted optimizer observation Jacobian", point.size(), cov.rank, floor});
    if (cov.rank < point.size()) core::retain_first(result.first_numerical_failure, [&] {
        core::Convergence record; record.residual = NAN; record.stop = core::Stop::singular;
        record.cause = "parameter Jacobian rank deficient; normal inverse unavailable";
        record.rank = std::make_shared<core::NumericalRank>(result.rank_records.back()); return record;
    });
    // A bound is active in optimizer space, within the fit's own active distance of the values it bounds.
    for (std::size_t c = 0; c < point.size(); ++c)
        if (std::min(point[c] - lower[c], upper[c] - point[c]) < policy::FIT_ACTIVE_BOUND_DISTANCE.value)
            cov.active_bounds.push_back(c);
    // The variance factor counts only rows that enter the objective (w > 0).
    if (!robust && !has_prior && !request.uncertainty && cov.objective_rows.size() > cov.rank)
        cov.variance_factor = 2.0 * result.data_cost / static_cast<double>(cov.objective_rows.size() - cov.rank);
    // An unfinished iterate keeps its rank, singular values and bound diagnostics but is not a
    // parameter-covariance estimate.
    if (termination != FitTermination::Settled && termination != FitTermination::AllHeld) {
        cov.variance_factor.reset();
        return FitCovarianceStatus::NotConverged;
    }
    if (!robust && cov.rank < point.size()) return FitCovarianceStatus::RankDeficient;
    if (evaluator.stability) {
        cov.variance_factor.reset();
        cov.assumption = robust || has_prior ? "requirement rows withhold statistical covariance"
                                            : "numerical rank includes requirement rows; no statistical covariance claim";
        return FitCovarianceStatus::StabilityPenalty;
    }
    if (!cov.active_bounds.empty()) return FitCovarianceStatus::ActiveBound;
    Eigen::MatrixXd complete;
    if (robust) {
        Eigen::VectorXd curvature = Eigen::VectorXd::Ones(jacobian.rows());
        for (Eigen::Index i = 0; i < observed_count; ++i) {
            const auto row = cov.objective_rows[i];
            curvature[i] = evaluator.multiplicity(row) * loss_curvatures[row];
        }
        // Fixed-temperature ln K differences and Gaussian prior rows are affine in this chart.
        const bool affine_refit = !request.multiplicities.empty()
            && std::all_of(cov.objective_rows.begin(), cov.objective_rows.begin() + observed_count, [&](std::size_t i) {
                return request.observations[i].kind == ObservationKind::LogEquilibriumConstant;
            });
        const auto status = inverse_information(jacobian, curvature, cov, complete,
            affine_refit ? &result.refit_negative_curvature : nullptr);
        if (status != FitCovarianceStatus::Available) return status;
    } else {
        cov.information_singular_values = cov.singular_values;
        complete = svd.matrixV() * singular.cwiseAbs2().cwiseInverse().asDiagonal() * svd.matrixV().transpose();
    }
    const Eigen::MatrixXd optimizer = complete.topLeftCorner(set.coordinates.size(), set.coordinates.size());
    const Eigen::Map<const RowMatrix> map(
        result.chart.map.data(), static_cast<Eigen::Index>(result.physical.size()), static_cast<Eigen::Index>(set.coordinates.size()));
    const Eigen::MatrixXd physical = map * optimizer * map.transpose();
    const Eigen::Map<const Eigen::VectorXd> scales(cov.column_scales.data(), optimizer.rows());
    const Eigen::MatrixXd base = scales.asDiagonal() * optimizer * scales.asDiagonal();
    cov.base.assign(base.data(), base.data() + base.size());
    cov.optimizer.assign(optimizer.data(), optimizer.data() + optimizer.size());
    cov.physical.assign(physical.data(), physical.data() + physical.size());
    if (!optimizer.allFinite() || !physical.allFinite() || !base.allFinite()) {
        cov.base.clear(); cov.optimizer.clear(); cov.physical.clear();
        return FitCovarianceStatus::Unavailable;
    }
    if (has_prior) prior_ratios(request, evaluator.prior, optimizer, cov);
    if ((!request.groups.empty() || robust) && request.multiplicities.empty()) {
        std::map<std::size_t, Eigen::VectorXd> scores;
        for (Eigen::Index i = 0; i < observed_count; ++i) {
            const auto row = cov.objective_rows[i];
            const auto group = request.groups.empty() ? row : request.groups[row];
            auto& score = scores.try_emplace(group, Eigen::VectorXd::Zero(width)).first->second;
            const auto weight = robust ? result.robust_weights[row] : 1.0;
            score += jacobian.row(i).transpose() * (weight * result.weighted_residuals[row]);
        }
        Eigen::MatrixXd sandwich = Eigen::MatrixXd::Zero(width, width);
        for (const auto& entry : scores) {
            const Eigen::VectorXd influence = optimizer * entry.second;
            sandwich.noalias() += influence * influence.transpose();
        }
        const Eigen::MatrixXd mapped = map * sandwich * map.transpose();
        if (sandwich.allFinite() && mapped.allFinite()) {
            cov.sandwich_optimizer.assign(sandwich.data(), sandwich.data() + sandwich.size());
            cov.sandwich_physical.assign(mapped.data(), mapped.data() + mapped.size());
            const double model_scale = model_variance_scale(request, result).value_or(0.0);
            for (Eigen::Index i = 0; i < mapped.rows(); ++i) {
                const double model = model_scale * physical(i, i);
                const double ratio = model > 0.0 ? std::sqrt(mapped(i, i) / model) : NAN;
                cov.sandwich_se_ratio.push_back(std::isfinite(ratio) ? std::optional{ratio} : std::nullopt);
            }
        }
    }
    return FitCovarianceStatus::Available;
}

void validate_checks(const FitRequest& request) {
    enum class CheckUnit { Dimensionless, Energy, MassDensity, MolarDensity };
    for (const auto& group : request.checks) {
        require(!group.rows.empty() && (group.maximum || group.mean || group.report_only), "check group rules");
        for (const auto threshold : {group.maximum, group.mean})
            require(!threshold || (std::isfinite(*threshold) && *threshold >= 0.0), "check threshold");
        require(!group.baseline || request.baseline.has_value(), "missing baseline parameters");
        std::optional<CheckUnit> unit;
        for (const auto row : group.rows) {
            require(row < request.observations.size(), "check row index");
            const auto& observation = request.observations[row];
            const auto kind = observation.kind;
            require(electrolyte_observation(kind) || kind == ObservationKind::Density,
                "check requires an electrolyte or density observation");
            if (kind == ObservationKind::Density)
                require(group.metric == CheckMetric::AbsoluteDifference, "density check requires absolute difference");
            if (group.metric != CheckMetric::AbsoluteDifference) continue;
            auto current = CheckUnit::Dimensionless;
            if (kind == ObservationKind::SolvationGibbsEnergy || kind == ObservationKind::TransferGibbsEnergy)
                current = CheckUnit::Energy;
            if (kind == ObservationKind::Density)
                current = observation.mass_basis ? CheckUnit::MassDensity : CheckUnit::MolarDensity;
            require(!unit || *unit == current, "mixed check units");
            unit = current;
        }
    }
}

}  // namespace

std::vector<CheckResult> evaluate_checks(const FitRequest& request, const Parameters& stored) {
    return evaluate_checks(request, stored, nullptr);
}

std::vector<CheckResult> evaluate_checks(const FitRequest& request, const Parameters& stored, FitResult* final,
    const std::vector<Observation>* reconciled) {
    validate_checks(request);
    validate_calibration_laws(request.calibration_laws, request.observations);
    std::vector<bool> selected(request.observations.size(), false);
    const auto refreshed = [&](std::size_t i) {
        return final && (final->statuses[i] == ObservationStatus::NotEvaluated || (!request.weights.empty() && request.weights[i] == 0.0));
    };
    for (const auto& group : request.checks) for (const auto i : group.rows) selected[i] = true;
    for (std::size_t i = 0; i < selected.size(); ++i) if (refreshed(i)) selected[i] = true;
    const bool empty = std::none_of(selected.begin(), selected.end(), [](bool row) { return row; });
    struct CheckPoint {
        double value = NAN;
        std::optional<double> residual;
        ObservationStatus status = ObservationStatus::NotEvaluated;
        std::string unit;
    };
    const PreparedRows graph(request.observations, nullptr, nullptr, &selected);
    const auto predictions = [&](const HelmholtzModel& owner, const std::vector<Observation>& observations,
                                 const PreparedRows& graph, FitResult* candidate = nullptr) {
        if (empty) return std::vector<CheckPoint>{};
        std::vector<CheckPoint> result(observations.size());
        ReferenceCache references;
        std::map<std::size_t, Prediction> centers;
        for (std::size_t i = 0; i < selected.size(); ++i) if (selected[i]) {
            if (request.expired()) break;
            const auto g = graph.anchor[i];
            auto& center = centers[g];
            std::vector<const Observation*> probes;
            if (insertion_observation(observations[i].kind)) {
                if (i == g) {
                    probes = graph.select(g, observations);
                    for (const auto* probe : probes) validate(*probe, owner, nullptr, request.calibration_laws);
                }
            } else validate(observations[i], owner, center.compiled ? &*center.compiled : nullptr, request.calibration_laws);
            if (request.expired()) break;
            if (center.status != ObservationStatus::Available && !has_projection_center(observations[i], center))
                center = predict(owner, observations[i], {}, {}, &references, nullptr, nullptr, false,
                    request.evaluation_deadline.value_or(std::chrono::steady_clock::time_point::max()), probes, false,
                    nullptr, nullptr, request.calibration_laws);
            else project_prediction(owner, observations[i], center, request.calibration_laws);
            if (candidate && !request.required_predictions.empty() && request.required_predictions.at(i) && refreshed(i)) {
                core::retain_first(candidate->first_numerical_failure, center.first_numerical_failure);
                if (center.status != ObservationStatus::Available)
                    record_failure(*candidate, {candidate->jacobian_evaluations + candidate->residual_evaluations, i,
                        candidate->optimizer, center.status, center.message, false, {}, center.first_numerical_failure,
                        center.value, center.refusal_convergence});
            }
            result[i] = {center.value.value_or(NAN), center.residual, center.status, center.unit};
            if (i == graph.members[g].back()) centers.erase(g);
        }
        return result;
    };
    const auto make_model = [&](const Parameters& p) { return HelmholtzModel(p, {}, request.thermochemistry, request.controls.solver_options); };
    const auto model = make_model(stored);
    const auto candidate = predictions(model, request.observations, graph, final);
    const auto baseline = request.baseline ? predictions(make_model(*request.baseline), request.observations, graph) : std::vector<CheckPoint>{};
    const auto reconciled_values = reconciled
        ? predictions(model, *reconciled, PreparedRows(*reconciled, nullptr, nullptr, &selected)) : std::vector<CheckPoint>{};
    // Checks use stored parameters; objective rows retain their accepted warm-start evaluation.
    for (std::size_t i = 0; i < candidate.size(); ++i) if (refreshed(i)) {
        const auto& prediction = reconciled ? reconciled_values[i] : candidate[i];
        final->predictions[i] = prediction.value;
        final->residuals[i] = prediction.residual.value_or(NAN);
        final->statuses[i] = prediction.status;
    }
    std::vector<CheckResult> reports;
    for (const auto& group : request.checks) {
        auto& report = reports.emplace_back();
        report.name = group.name;
        report.rows = group.rows;
        report.report_only = group.report_only;
        report.argmax = group.rows.front();
        double baseline_maximum = 0.0, baseline_sum = 0.0;
        for (auto i : group.rows) {
            const auto error_at = [&](const auto& point) {
                const auto pair = check_error(group.metric, request.observations[i], point.value);
                if (!point.residual || !std::isfinite(pair.first)) {
                    report.status = "unavailable";
                    report.failed_rows.push_back(i);
                }
                return pair;
            };
            const auto [error, slope] = error_at(candidate[i]);
            report.unit = group.metric == CheckMetric::AbsoluteLog10Ratio ? "decade" : candidate[i].unit;
            report.errors.push_back(error);
            report.slopes.push_back(slope);
            if (std::abs(error) > report.maximum) report.argmax = i;
            report.maximum = std::max(report.maximum, std::abs(error));
            report.mean += std::abs(error);
            if (group.baseline) {
                const double error = std::abs(error_at(baseline[i]).first);
                baseline_maximum = std::max(baseline_maximum, error);
                baseline_sum += error;
            }
        }
        report.mean /= group.rows.size();
        report.maximum_threshold = group.maximum;
        report.mean_threshold = group.mean;
        if (group.baseline) {
            report.baseline_maximum = baseline_maximum;
            report.baseline_mean = baseline_sum / group.rows.size();
            if (group.maximum) report.maximum_threshold = std::max(*group.maximum, baseline_maximum);
            if (group.mean) report.mean_threshold = std::max(*group.mean, *report.baseline_mean);
        }
        if (report.status == "unavailable") continue;
        for (std::size_t j = 0; j < report.rows.size(); ++j)
            if (report.maximum_threshold && std::abs(report.errors[j]) > *report.maximum_threshold)
                report.failed_rows.push_back(report.rows[j]);
        report.status = !report.failed_rows.empty() || (report.mean_threshold && report.mean > *report.mean_threshold)
            ? "fail" : "pass";
    }
    return reports;
}

std::vector<Observation> observations_at(const FitRequest& request, const std::vector<double>& optimizer,
    const std::vector<double>& errors) {
    require(errors.size() == request.observations.size(), "manufactured errors width");
    std::vector<std::size_t> rows(errors.size());
    std::iota(rows.begin(), rows.end(), 0);
    FitResult failures;
    ObservationEvaluator evaluator(request, failures, rows);
    ObservationEvaluation values;
    require(evaluator.evaluate(optimizer, false, values), "manufactured prediction unavailable");
    auto observations = request.observations;
    request.coordinates.apply(observations, optimizer);
    for (std::size_t i = 0; i < errors.size(); ++i) {
        auto& row = observations[i];
        const double prediction = values.predictions[i];
        if (row.form == ResidualForm::Difference) row.observed = prediction - errors[i];
        else if (row.kind == ObservationKind::LogLinear) row.observed = std::exp(prediction - errors[i] * std::log(10.0));
        else row.observed = prediction * std::pow(10.0, -errors[i]);
    }
    return observations;
}

void publish_candidate(FitResult& result, ObservationEvaluation final, const std::vector<double>& point) {
    result.optimizer = point;
    result.reconciliation = std::move(final.reconciliation);
    if (result.reconciliation) {
        const auto parameters = point.size() - result.reconciliation->corrections.size(), n = final.predictions.size();
        result.optimizer.resize(parameters);
        std::vector<double> columns(n * parameters);
        for (std::size_t i = 0; i < n; ++i) std::copy_n(final.optimizer_gradient.begin() + i * point.size(), parameters, columns.begin() + i * parameters);
        final.optimizer_gradient = std::move(columns); final.weighted.resize(n);
    }
    result.chart = std::move(final.chart);
    result.physical = result.chart.physical;
    result.parameters = result.chart.parameters;
    result.saturation_predictions = std::move(final.saturation_predictions);
    result.stability_predictions = std::move(final.stability_predictions);
    result.data_cost = final.data_cost; result.stability_cost = final.stability_cost; result.prior_cost = final.prior_cost;
    result.predictions = std::move(final.predictions);
    result.residuals = std::move(final.residuals);
    result.statuses = std::move(final.statuses);
    result.physical_jacobian = std::move(final.gradient);
    if (final.weighted.size() > result.predictions.size()) {
        final.weighted.resize(result.predictions.size());
        final.optimizer_gradient.resize(result.predictions.size() * result.optimizer.size());
    }
    result.weighted_residuals = std::move(final.weighted);
    result.robust_weights = std::move(final.robust_weights);
    result.optimizer_jacobian = std::move(final.optimizer_gradient);
    result.final_cost = final.cost;
}
FitAcceptance finish_checks(FitResult& result, const FitRequest& request, const std::vector<Observation>* reconciled) {
    if (has_reaction_coordinates(request.coordinates)) {
        auto applied = request;
        request.coordinates.apply(applied.observations, result.optimizer, true, &applied.calibration_laws);
        result.checks = evaluate_checks(applied, result.parameters, &result, reconciled);
    } else result.checks = evaluate_checks(request, result.parameters, &result, reconciled);
    auto acceptance = FitAcceptance::Pass;
    for (const auto& check : result.checks)
        if (!check.report_only && check.status != "pass" && acceptance != FitAcceptance::Unavailable)
            acceptance = check.status == "fail" ? FitAcceptance::Fail : FitAcceptance::Unavailable;
    return acceptance;
}

// The one place a fit's outcome becomes its labels. `message` keeps its owner's free text (a setup or Ipopt
// refusal, the Ceres summary, a trial failure; empty for PointOnly) unless the termination has a fixed text. A fit
// that ran Ceres and whose returned point has no committed evaluation is "failed", whatever its termination.
void reduce_stability_acceptance(FitOutcome& outcome, const Prediction& prediction) {
    const bool unavailable = !prediction.stability || !prediction.stability->available;
    if (unavailable) outcome.candidate = FitCandidate::Values;
    if (prediction.stability && prediction.stability->report.descent() == equilibrium::StabilityDescent::ResolvedDescent)
        outcome.acceptance = FitAcceptance::Fail;
    else if (unavailable && outcome.acceptance != FitAcceptance::Fail)
        outcome.acceptance = FitAcceptance::Unavailable;
}
void label(FitResult& result, const FitOutcome& outcome) {
    using T = FitTermination;
    const T t = result.termination_kind = outcome.termination;
    const bool ipopt = t == T::IpoptSuccess || t == T::IpoptStop, converged = result.settled();
    const bool ceres = !ipopt && t != T::NotRun && t != T::StartRejected && t != T::PointOnly;
    const bool absent = outcome.candidate == FitCandidate::Absent;
    result.status = t == T::NotRun ? "invalid_setup" : t == T::StartRejected ? "initial_evaluation_failed"
        : t == T::PointOnly ? "point_evaluated" : t == T::IpoptStop ? "limit_or_failure"
        : absent || t == T::Failure || t == T::CallbackFailure ? "failed"
        : ipopt || converged ? "converged" : "limit_reached";
    result.termination = ipopt ? result.minimax->solver_status : !ceres ? "not_run" : converged ? "convergence"
        : t == T::Failure ? "failure" : t == T::CallbackFailure ? "user_failure" : "no_convergence";
    if (t == T::AllHeld) result.message = "every coordinate is held at an active bound";
    if (t == T::IterationLimit) result.message = "iteration limit reached";
    if (t == T::TimeLimit) result.message = "time limit reached";
    if (ipopt) result.message = "local constrained estimate; global feasibility and optimality unresolved";
    if (ceres && absent) result.message = "the final point could not be evaluated: " + result.message;
    result.usable = outcome.candidate == FitCandidate::Usable;
    const FitAcceptance a = outcome.acceptance;
    result.acceptance = a == FitAcceptance::Pass ? "pass" : a == FitAcceptance::Fail ? "fail"
        : a == FitAcceptance::Unavailable ? "unavailable" : "not_evaluated";
}

std::size_t fit_jacobian_rank(const double* singular_values, std::size_t count) {
    if (count == 0) return 0;
    const auto floor = policy::FIT_RANK_RECIPROCAL_CONDITION.value * singular_values[0];
    return std::count_if(singular_values, singular_values + count, [floor](double value) { return value > floor; });
}

ConditionalInformation project_information(const std::vector<double>& jacobian,
    const std::vector<double>& column_scales, const RowIndices& interest, const RowIndices& nuisance,
    const std::vector<double>& scales, const RowIndices& active_bounds, const std::vector<double>& prior_jacobian) {
    core::Scope scope("project_information");
    const auto width = column_scales.size();
    require(width && jacobian.size() % width == 0 && prior_jacobian.size() % width == 0
        && !interest.empty() && scales.size() == interest.size(), "conditional information dimensions");
    const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
    require(std::all_of(column_scales.begin(), column_scales.end(), positive)
        && std::all_of(scales.begin(), scales.end(), positive), "conditional information scales");
    std::set<std::size_t> selected;
    for (const auto& columns : {interest, nuisance})
        for (auto j : columns) require(j < width && selected.insert(j).second, "conditional information columns");
    for (auto j : active_bounds) require(j < width, "conditional information active bound");
    const auto count = jacobian.size() / width, prior = prior_jacobian.size() / width;
    Eigen::MatrixXd joint(count + prior, width);
    if (count) joint.topRows(count) = Eigen::Map<const RowMatrix>(jacobian.data(), count, width);
    if (prior) joint.bottomRows(prior) = Eigen::Map<const RowMatrix>(prior_jacobian.data(), prior, width);
    for (std::size_t j = 0; j < width; ++j) joint.col(j) /= column_scales[j];
    require(joint.allFinite(), "nonfinite conditional Jacobian");
    const auto project = [&](std::size_t rows, bool tangent) {
        ProjectedInformation out;
        const auto free = [&](std::size_t j) {
            return !tangent || std::find(active_bounds.begin(), active_bounds.end(), j) == active_bounds.end();
        };
        for (std::size_t k = 0; k < interest.size(); ++k) if (free(interest[k])) {
            out.interest.push_back(interest[k]);
            out.scales.push_back(scales[k]);
        }
        for (auto j : nuisance) if (free(j)) out.nuisance.push_back(j);
        if (!rows || out.interest.empty()) {
            out.outcome = !rows ? InformationStatus::EmptyData : InformationStatus::NoFreeInterest;
            return out;
        }
        const auto data = joint.topRows(rows);
        Eigen::MatrixXd projected = data(Eigen::all, out.interest);
        for (std::size_t k = 0; k < out.scales.size(); ++k) projected.col(k) *= out.scales[k];
        require(projected.allFinite(), "nonfinite scaled conditional Jacobian");
        const Eigen::MatrixXd eta = data(Eigen::all, out.nuisance);
        double largest = 0.0;
        if (eta.cols()) {
            Eigen::MatrixXd parent(rows, projected.cols() + eta.cols());
            parent.leftCols(projected.cols()) = projected;
            parent.rightCols(eta.cols()) = eta;
            largest = spectral_norm(parent);
            const Eigen::JacobiSVD<Eigen::MatrixXd> svd(eta, Eigen::ComputeThinU);
            out.nuisance_rank = jacobian_rank(svd.singularValues());
            const auto span = svd.matrixU().leftCols(out.nuisance_rank);
            const Eigen::MatrixXd component = span.transpose() * projected;
            projected.noalias() -= span * component;
        }
        const Eigen::JacobiSVD<Eigen::MatrixXd> svd(projected, Eigen::ComputeFullV);
        const auto& singular = svd.singularValues();
        // A relative test on a roundoff-only residual would credit confounded directions.
        out.rank_floor = policy::FIT_RANK_RECIPROCAL_CONDITION.value * std::max(largest, singular[0]);
        out.rank = (singular.array() > out.rank_floor).count();
        out.singular_values.assign(singular.data(), singular.data() + singular.size());
        const RowMatrix right = svd.matrixV(), information = projected.transpose() * projected;
        require(information.allFinite() && singular.allFinite() && std::isfinite(largest), "nonfinite conditional information");
        out.right_vectors.assign(right.data(), right.data() + right.size());
        out.information.assign(information.data(), information.data() + information.size());
        out.outcome = out.rank == out.interest.size() ? InformationStatus::FullRank : InformationStatus::RankDeficient;
        return out;
    };
    ConditionalInformation out;
    out.data = project(count, false);
    out.tangent = active_bounds.empty() ? out.data : project(count, true);
    if (prior) {
        out.augmented = project(count + prior, false);
        out.augmented_tangent = active_bounds.empty() ? *out.augmented : project(count + prior, true);
    }
    return out;
}

ConditionalInformation conditional_information(const FitResult& result, const RowIndices& interest,
    RowIndices nuisance, const std::vector<double>& scales) {
    core::Scope scope("conditional_information");
    const auto& cov = result.covariance;
    const auto width = cov.column_scales.size();
    require(width && width >= result.optimizer.size(), "conditional information needs a fitted Jacobian");
    for (auto j : interest) require(j < result.optimizer.size(), "conditional interest must be a model coordinate");
    for (auto j : nuisance) require(j < result.optimizer.size(), "measured inputs are already nuisance columns");
    for (auto j = result.optimizer.size(); j < width; ++j) nuisance.push_back(j);
    const auto& values = result.reconciliation ? result.reconciliation->jacobian : result.optimizer_jacobian;
    std::vector<double> data;
    for (auto i : cov.data_rows) {
        require(i < values.size() / width, "conditional information missing data row");
        const auto first = values.begin() + i * width;
        data.insert(data.end(), first, first + width);
    }
    return project_information(data, cov.column_scales, interest, nuisance, scales, cov.active_bounds, cov.prior_jacobian);
}

static void validate_request(const FitRequest& request, bool optimizing, const std::vector<Observation>* point_sources) {
    const auto& set = request.coordinates;
    const auto n = request.observations.size();
    validate_objective(request);
    require(request.multiplicities.empty() || (robust_loss(request) && request.multiplicities.size() == n),
        "robust bootstrap multiplicity width");
    require(request.groups.empty() || request.groups.size() == n, "groups need one label per observation");
    require(request.groups.empty() || !request.uncertainty, "group sandwich with measurement uncertainty is unsupported");
    require(request.groups.empty() || !request.minimax, "group sandwich with minimax is unsupported");
    validate_checks(request);
    validate(set, request.parameters, point_sources ? *point_sources : request.observations,
        request.thermochemistry, request.calibration_laws);
    const HelmholtzModel model(request.parameters, set.active_parameters(), request.thermochemistry, request.controls.solver_options);
    require(point_sources || n > 0, "needs observations");
    for (const auto& observation : request.observations) try {
        check_fit_interrupt();
        if (point_sources) validate_declaration(observation, model, request.calibration_laws);
        else validate(observation, model, nullptr, request.calibration_laws);
        if (observation.kind == ObservationKind::Stability) require(!request.minimax, "stability penalty rows require least squares");
    } catch (const std::domain_error& error) {
        throw std::invalid_argument("observation " + std::to_string(&observation - request.observations.data())
            + ": central_solve_unavailable: " + error.what());
    } catch (const std::invalid_argument& error) {
        if (observation.kind != ObservationKind::AssociationSiteFraction && !observation.site) throw;
        throw std::invalid_argument("observation " + std::to_string(&observation - request.observations.data()) + ": " + error.what());
    }
    require(request.weights.empty() || request.weights.size() == n, "weights width");
    for (std::size_t i = 0; i < request.weights.size(); ++i) {
        require(std::isfinite(request.weights[i]) && request.weights[i] >= 0.0, "weight");
        if (request.observations[i].kind == ObservationKind::Stability) require(request.weights[i] > 0.0, "positive stability weight");
    }
    const auto& controls = request.controls;
    (void)controls.solver_options.resolved({});
    if (optimizing) {
        require(controls.maximum_iterations > 0 && std::isfinite(controls.maximum_elapsed_time_seconds)
            && controls.maximum_elapsed_time_seconds > 0.0,
            "controls: maximum_iterations and maximum_elapsed_time_seconds must be set and positive");
    }
}

void validate_fit_request(const FitRequest& request, bool optimizing) {
    validate_request(request, optimizing, nullptr);
}

static std::vector<double> objective_weights(const FitRequest& request) {
    std::vector<double> weights(request.observations.size(), 1.0);
    for (std::size_t i = 0; i < request.weights.size(); ++i) weights[i] = std::sqrt(request.weights[i]);
    for (std::size_t i = 0; i < request.multiplicities.size(); ++i)
        if (request.multiplicities[i] == 0) weights[i] = 0.0;
    return weights;
}

FitPointEvaluator::FitPointEvaluator(FitRequest request, bool design, const std::vector<Observation>* coordinate_sources)
    : FitPointEvaluator(std::move(request), design, coordinate_sources, std::nullopt) {}

FitPointEvaluator::FitPointEvaluator(FitRequest request, std::chrono::steady_clock::time_point screen_deadline)
    : FitPointEvaluator(std::move(request), false, nullptr, screen_deadline) {}

FitPointEvaluator::FitPointEvaluator(FitRequest request, bool design, const std::vector<Observation>* coordinate_sources,
    std::optional<std::chrono::steady_clock::time_point> screen_deadline) {
    require(!request.minimax, "point objective refuses minimax");
    require(screen_deadline || design || std::none_of(request.observations.begin(), request.observations.end(),
        [](const auto& row) { return row.kind == ObservationKind::Stability; }), "point objective refuses stability rows");
    if (empty_uncertainty(request)) request.uncertainty.reset();
    validate_request(request, bool(screen_deadline), screen_deadline ? nullptr
        : coordinate_sources ? coordinate_sources : &request.observations);
    auto weights = objective_weights(request);
    if (design)
        for (std::size_t i = 0; i < weights.size(); ++i)
            if (request.observations[i].kind == ObservationKind::Stability) weights[i] = 0.0;
    MeasurementChart measurement(request);
    evaluator_ = std::make_unique<ObservationEvaluator::Impl>(std::move(request), diagnostics_, std::move(weights),
        std::move(measurement), false, screen_deadline.value_or(ObservationEvaluator::Impl::Clock::time_point::max()));
    evaluator_->terminal = screen_deadline.has_value();
    evaluator_->start_workers(evaluator_->request.controls.workers);
    bounds_ = evaluator_->bounds();
}

FitPointEvaluator::~FitPointEvaluator() = default;

FitPoint FitPointEvaluator::evaluate(const std::vector<double>& point, bool gradient) {
    require(point.size() == evaluator_->width(), "complete optimizer width");
    require(!gradient || !evaluator_->terminal, "screen evaluates objective values only");
    FitPoint result;
    for (std::size_t i = 0; i < point.size(); ++i) {
        if (!std::isfinite(point[i]) || point[i] < bounds_.first[i] || point[i] > bounds_.second[i]) {
            result.outside_bounds = true;
            return result;
        }
    }
    diagnostics_.failures.clear();
    ObservationEvaluation screened;
    const auto* rows = evaluator_->terminal
        ? (evaluator_->evaluate(point, false, screened) ? &screened : nullptr)
        : evaluator_->evaluated_point(point, true);  // Design consumes the Jacobian even without an objective gradient.
    if (rows && (!gradient || evaluator_->gradient_at(point, result.gradient))) {
        result.cost = rows->cost;
        result.data_cost = evaluator_->terminal ? rows->cost - rows->prior_cost : evaluator_->accepted->data_and_input_cost;
        result.prior_cost = rows->prior_cost;
    } else {
        result.gradient.clear();
        result.failure = std::move(diagnostics_.failures.back());
    }
    return result;
}

std::string FitPointEvaluator::target_kind() const { return regression::target_kind(evaluator_->request); }

std::vector<double> FitPointEvaluator::scales() const {
    return evaluator_->scales();
}

std::pair<std::size_t, std::vector<double>> FitPointEvaluator::information_rows() const {
    const auto& accepted = evaluator_->accepted.value().rows;
    const auto& request = evaluator_->request;
    const auto width = evaluator_->width();
    auto indices = objective_rows(request, evaluator_->latent, false);
    for (Eigen::Index i = 0; i < evaluator_->prior.jacobian.rows(); ++i)
        indices.push_back(evaluator_->n + evaluator_->latent + i);
    std::vector<double> jacobian;
    jacobian.reserve(indices.size() * width);
    for (auto row : indices) {
        const auto first = accepted.optimizer_gradient.begin() + row * width;
        jacobian.insert(jacobian.end(), first, first + width);
    }
    return {width, std::move(jacobian)};
}

bool FitPointEvaluator::independent_measurement(std::size_t row) const {
    const auto& request = evaluator_->request;
    require(row < request.observations.size(), "candidate measurement row index");
    if (!request.uncertainty) return true;
    for (const auto& group : request.uncertainty->groups)
        if (!group.inputs.empty() && std::find(group.rows.begin(), group.rows.end(), row) != group.rows.end()) return false;
    const auto& uncertainty = *request.uncertainty;
    const auto& matrix = uncertainty.covariance ? uncertainty.covariance : uncertainty.correlation;
    if (!matrix) return true;
    const auto& rows = evaluator_->measurement.rows;
    const auto found = std::find(rows.begin(), rows.end(), row);
    if (found == rows.end()) return true;
    const auto i = static_cast<std::size_t>(found - rows.begin());
    for (std::size_t j = 0; j < rows.size(); ++j)
        if (i != j && ((*matrix)[i * rows.size() + j] != 0.0 || (*matrix)[j * rows.size() + i] != 0.0)) return false;
    return true;
}

FitPoint FitPointEvaluator::design_row(Observation row, double weight, const std::vector<double>& point) const {
    require(std::isfinite(weight) && weight >= 0.0, "design candidate weight");
    const auto& base = evaluator_->request;
    FitPoint result;
    // The target is irrelevant to the residual chart's slope. Supply a valid reference for prediction.
    row.observed = row.form == ResidualForm::LogRatio ? 1.0 : 0.0;
    try {
        require(row.kind != ObservationKind::Stability, "design refuses stability rows");
        FitRequest request{base.parameters, base.thermochemistry, base.coordinates, {std::move(row)}, {}, base.controls, base.holds};
        request.controls.loss = {};
        request.controls.maximum_elapsed_time_seconds = 0.0;
        request.calibration_laws = base.calibration_laws;
        FitResult diagnostics;
        ObservationEvaluator::Impl evaluator(std::move(request), diagnostics, {weight == 0.0 ? 1.0 : std::sqrt(weight)});
        evaluator.terminal = true;
        evaluator.design_row = true;
        ObservationEvaluation evaluated;
        const std::vector<double> coordinates(point.begin(), point.begin() + evaluator.parameters);
        if (evaluator.evaluate(coordinates, true, evaluated)) {
            result.gradient = std::move(evaluated.optimizer_gradient);
            if (weight == 0.0) std::fill(result.gradient.begin(), result.gradient.end(), 0.0);
        } else result.failure = std::move(diagnostics.failures.back());
    } catch (const std::logic_error& error) {
        result.failure = TrialFailure{0, 0, point, ObservationStatus::InadmissibleTrial, error.what(), true, {}, {}};
    }
    return result;
}

std::vector<double> fit_start(const FitRequest& request) {
    auto point = request.coordinates.start(request.parameters, request.observations, request.thermochemistry, request.calibration_laws);
    if (!request.start) return point;
    require(request.start->size() >= point.size(), "fit start width");
    for (std::size_t c = 0; c < point.size(); ++c) {
        const auto& reaction = request.coordinates.coordinates[c].reaction;
        if ((reaction && reaction->shift()) || (!reaction && request.coordinates.dense
            && request.coordinates.coordinates[c].targets.empty())) point[c] = (*request.start)[c];
    }
    require(request.coordinates.within_bounds(point), "start outside bounds");
    return point;
}

static std::vector<double> fit_optimizer_start(const FitRequest& request, const ObservationEvaluator::Impl& evaluator) {
    auto optimizer = fit_start(request);
    const auto width = evaluator.width();
    if (request.start && request.start->size() > optimizer.size()) {
        const auto [lower, upper] = evaluator.bounds();
        require(request.start->size() == width, "fit start width");
        for (std::size_t i = optimizer.size(); i < width; ++i) {
            const double value = (*request.start)[i];
            require(std::isfinite(value) && value >= lower[i] && value <= upper[i], "measured-input start outside bounds");
            optimizer.push_back(value);
        }
    } else optimizer.resize(width, 0.0);
    return optimizer;
}

std::vector<double> FitPointEvaluator::declared_start() const {
    return fit_optimizer_start(evaluator_->request, *evaluator_);
}

static FitResult fit_parameters(const FitRequest& request,
    std::optional<std::chrono::steady_clock::time_point> deadline = {}) {
    FitResult result(request);
    try {
        validate_objective(request);
    } catch (const std::invalid_argument& error) {
        result.message = error.what();
        return result;
    }
    if (request.minimax && !request.groups.empty()) {
        result.message = "fit group sandwich with minimax is unsupported";
        return result;
    }
    if (empty_uncertainty(request)) {
        auto canonical = request;
        canonical.uncertainty.reset();
        return fit_parameters(canonical, deadline);
    }
    if (request.minimax && !request.uncertainty) return fit_minimax(request);
    if (request.minimax) {
        result.message = "fit uncertainty with minimax is unsupported";
        return result;
    }
    result.target_kind = target_kind(request);
    const auto& set = request.coordinates;
    const std::size_t n = request.observations.size();
    std::unique_ptr<ObservationEvaluator::Impl> owned;
    try {
        validate_fit_request(request);
        owned = std::make_unique<ObservationEvaluator::Impl>(request, result, objective_weights(request),
            MeasurementChart(request), false, deadline);
    } catch (const std::invalid_argument& error) {
        core::retain_failure(result.first_numerical_failure, error, "fit setup");
        result.message = error.what();
        return result;
    }
    auto& evaluator = *owned;
    const std::size_t width = evaluator.width();
    evaluator.start_workers(request.controls.workers);
    auto optimizer = fit_optimizer_start(request, evaluator);
    FitOutcome outcome;
    ObservationEvaluation rejected;
    if (!evaluator.evaluate(optimizer, true, rejected, false)) {
        outcome.termination = FitTermination::StartRejected;
        result.message = result.failures.back().message;
        result.statuses = std::move(rejected.statuses);
        label(result, outcome);
        return result;
    }
    result.initial_cost = evaluator.accepted->rows.cost;
    const std::size_t residual_count = evaluator.accepted->rows.weighted.size();
    Cost cost(evaluator, residual_count);
    // All blocks read the same committed raw trial. Ceres evaluates them on one thread.
    std::vector<std::pair<std::unique_ptr<Cost>, ceres::LossFunction*>> blocks;
    std::vector<std::unique_ptr<ceres::ScaledLoss>> scaled;
    if (evaluator.loss) {
        RowIndices remaining_rows;
        for (std::size_t i = 0; i < residual_count; ++i) {
            if (!evaluator.robust_row(i)) {
                remaining_rows.push_back(i);
                continue;
            }
            auto* loss = evaluator.loss.get();
            if (const auto count = evaluator.multiplicity(i); count != 1) {
                scaled.push_back(std::make_unique<ceres::ScaledLoss>(loss, count, ceres::DO_NOT_TAKE_OWNERSHIP));
                loss = scaled.back().get();
            }
            blocks.emplace_back(std::make_unique<Cost>(evaluator, 1, RowIndices{i}), loss);
        }
        if (!remaining_rows.empty()) {
            const auto count = remaining_rows.size();
            blocks.emplace_back(std::make_unique<Cost>(evaluator, count, std::move(remaining_rows)), nullptr);
        }
    }
    ceres::Problem::Options problem_options;
    problem_options.cost_function_ownership = ceres::DO_NOT_TAKE_OWNERSHIP;
    problem_options.loss_function_ownership = ceres::DO_NOT_TAKE_OWNERSHIP;
    const auto [lower, upper] = evaluator.bounds();
    ceres::Solver::Options options;
    options.trust_region_strategy_type = ceres::LEVENBERG_MARQUARDT;
    options.linear_solver_type = ceres::DENSE_QR;
    options.dense_linear_algebra_library_type = ceres::EIGEN;
    options.num_threads = 1;
    options.logging_type = ceres::SILENT;
    const auto& controls = request.controls;
    options.function_tolerance = controls.solver_options.value(policy::function);
    options.gradient_tolerance = controls.solver_options.value(policy::gradient);
    options.parameter_tolerance = controls.solver_options.value(policy::parameter);
    options.update_state_every_iteration = true;
    // Bounds as an active set (a projected step alone stalls against a bound it wants to cross): a
    // coordinate on a bound (within FIT_ACTIVE_BOUND_DISTANCE) whose objective gradient points out of the
    // box is held where it is for a round. A round ends on Ceres convergence, accepted new bound contact,
    // or an accepted coordinate joining the set; the set is rebuilt from the cached objective gradient
    // through the same evaluation, checks and failure records as a Ceres trial. Joins are added; a held
    // coordinate whose gradient turns inward is released only after a Ceres convergence report or when none
    // would stay free (Nocedal & Wright 2006, Alg. 16.3): its sign is a multiplier only where free gradients vanish.
    std::vector<double> gradient;
    ceres::Solver::Summary summary;
    std::vector<int> held;
    int remaining = controls.maximum_iterations;
    double seconds = controls.maximum_elapsed_time_seconds;
    using T = FitTermination;
    const auto started = std::chrono::steady_clock::now();
    for (bool first = true;; first = false) {
        if (deadline) seconds = std::min(seconds,
            std::chrono::duration<double>(*deadline - std::chrono::steady_clock::now()).count());
        if (!evaluator.gradient_at(optimizer, gradient)) {
            outcome.termination = T::Failure;
            summary.message = result.failures.back().message;
            break;
        }
        const auto next = select_held(optimizer, gradient, lower, upper);
        // Unchanged membership retains Ceres' stopping criteria; it does not certify the free gradient. Until a
        // round stops the fit, the termination stays NotRun.
        outcome.termination = next.size() == width ? T::AllHeld
            : !first && summary.termination_type == ceres::CONVERGENCE && next == held ? T::Settled
            : remaining <= 0 ? T::IterationLimit : seconds <= 0.0 ? T::TimeLimit : T::NotRun;
        if (outcome.termination != T::NotRun) break;
        std::vector<int> kept;
        std::set_union(held.begin(), held.end(), next.begin(), next.end(), std::back_inserter(kept));
        held = summary.termination_type == ceres::CONVERGENCE || kept.size() == width ? next : kept;
        ceres::Problem problem(problem_options);
        if (blocks.empty()) problem.AddResidualBlock(&cost, nullptr, optimizer.data());
        else for (const auto& [block, loss] : blocks) problem.AddResidualBlock(block.get(), loss, optimizer.data());
        auto* box = new BoxChart(optimizer, lower, upper, held, evaluator);  // owned by the problem
        problem.SetManifold(optimizer.data(), box);
        options.callbacks = {box};
        options.max_num_iterations = remaining;
        options.max_solver_time_in_seconds = seconds;
        ceres::Solve(options, &problem, &summary);
        for (std::size_t k = first ? 0 : 1; k < summary.iterations.size(); ++k) {
            result.iteration_seconds.push_back(summary.iterations[k].iteration_time_in_seconds);
            result.iteration_costs.push_back(summary.iterations[k].cost);
        }
        remaining -= static_cast<int>(summary.iterations.size()) - 1;
        seconds -= summary.total_time_in_seconds;
        if (summary.termination_type == ceres::CONVERGENCE || summary.termination_type == ceres::USER_SUCCESS) continue;
        outcome.termination = summary.termination_type == ceres::NO_CONVERGENCE ? T::CeresLimit
            : summary.termination_type == ceres::USER_FAILURE ? T::CallbackFailure : T::Failure;
        break;
    }
    result.message = summary.message;  // label() substitutes the fixed texts
    bool refined = false;
    if (outcome.termination == T::Settled && (evaluator.loss || !request.priors.empty())) {
        if (const auto termination = refine_stationarity(evaluator, optimizer, gradient, lower, upper, options,
                                                         summary.message, remaining, started, deadline)) {
            refined = true;
            outcome.termination = *termination;
            if (*termination == T::Settled) result.message = "Projected gradient tolerance reached after cost-roundoff refinement.";
            if (*termination == T::CeresLimit) result.message = "Cost roundoff prevented further projected gradient refinement.";
        }
    }
    result.iterations = result.iteration_costs.empty() ? 0 : result.iteration_costs.size() - 1;  // entry 0 is the start

    result.optimizer = optimizer;
    if (!set.within_bounds(std::vector<double>(optimizer.begin(), optimizer.begin() + set.coordinates.size()))
        || !evaluator.evaluate(optimizer, true, rejected, false)) {
        result.statuses = std::move(rejected.statuses);
        label(result, outcome);
        return result;
    }
    const bool usable = outcome.termination != T::Failure && outcome.termination != T::CallbackFailure
        && all_finite(evaluator.accepted->rows.chart.physical);
    const bool finite_gradient = usable && evaluator.gradient_at(optimizer, gradient);
    const auto loss_curvatures = std::move(evaluator.accepted->rows.loss_curvature);
    if (!evaluator.loss) {
        auto& weights = evaluator.accepted->rows.robust_weights;
        weights.reserve(n);
        for (const auto weight : evaluator.weights) weights.push_back(weight > 0.0 ? 1.0 : 0.0);
    }
    publish_candidate(result, std::move(evaluator.accepted->rows), optimizer);
    outcome.candidate = usable ? FitCandidate::Usable : FitCandidate::Values;
    if (usable) {
        result.covariance.outcome = covariance(result, evaluator, loss_curvatures, optimizer, lower, upper, outcome.termination);
        std::vector<Observation> reconciled;
        if (request.uncertainty) {
            reconciled = request.observations;
            request.coordinates.apply(reconciled, result.optimizer);
            evaluator.measurement.apply(request, optimizer, reconciled);
        }
        outcome.acceptance = finish_checks(result, request, request.uncertainty ? &reconciled : nullptr);
        if (!finite_gradient) result.covariance.projected_gradient_norm = NAN;
        else {
            if (refined) result.covariance.projected_gradient_norm = projected_gradient_norm(optimizer, gradient, lower, upper);
            else for (std::size_t c = 0; c < width; ++c)
                result.covariance.projected_gradient_norm = std::max(result.covariance.projected_gradient_norm,
                    std::abs(optimizer[c] - std::clamp(optimizer[c] - gradient[c], lower[c], upper[c])));
            result.objective_gradient = std::move(gradient);
        }
    }
    owned.reset();
    if (!result.stability_predictions.empty()) {
        auto observations = request.observations; request.coordinates.apply(observations, result.optimizer);
        const HelmholtzModel model(result.parameters, {}, request.thermochemistry, request.controls.solver_options);
        ReferenceCache references;
        for (std::size_t i = 0; i < observations.size(); ++i) if (observations[i].kind == ObservationKind::Stability) {
            check_fit_interrupt();
            if (request.expired()) {
                // The committed penalty is still a value, but cannot certify the fresh search.
                reduce_stability_acceptance(outcome, {});
                break;
            }
            auto fresh = predict(model, observations[i], {}, {}, &references, nullptr, nullptr, false,
                request.evaluation_deadline.value_or(std::chrono::steady_clock::time_point::max()));
            auto event = stability_transition(i, optimizer, *result.stability_predictions[i], optimizer, fresh);
            if (!event.kind.empty()) result.stability_transitions.push_back(std::move(event));
            result.stability_predictions[i] = fresh;
            reduce_stability_acceptance(outcome, fresh);
        }
    }
    label(result, outcome);
    return result;
}

// Refit messages carry either an admitted row or its host-side declaration refusal.
using RefitPrediction = std::variant<Observation, PredictionUncertainty>;

static std::vector<RefitPrediction> admit_predictions(const FitRequest& request, const std::vector<Observation>& rows, bool needed = true) {
    std::vector<RefitPrediction> admitted;
    if (!needed) return std::vector<RefitPrediction>(rows.size(), PredictionUncertainty{});
    if (rows.empty()) return admitted;
    admitted.reserve(rows.size());
    const auto admit_laws = [&](const auto& declarations) {
        for (const auto& coordinate : request.coordinates.coordinates) if (coordinate.reaction)
            admit_reaction_law(*coordinate.reaction, request.parameters.component_count(), declarations, request.thermochemistry, request.calibration_laws);
    };
    std::vector<Observation> declarations;
    if (has_reaction_coordinates(request.coordinates)) {
        try {
            admit_laws(request.observations);
            declarations = prediction_reaction_basis(request.coordinates, request.observations);
        } catch (const std::logic_error&) {
            // A multistart fit may have rewritten the original training coefficients.
            // Admit the full original declaration together with each proposed row.
            declarations = request.observations;
        }
    }
    declarations.emplace_back();
    std::optional<HelmholtzModel> model;
    for (const auto& input : rows) {
        auto& row = declarations.back();
        row = input;
        row.observed = 0.0;
        row.scale = 1.0;
        row.form = ResidualForm::Difference;
        try {
            admit_laws(declarations);
            if (!model) model.emplace(request.parameters, request.coordinates.active_parameters(), request.thermochemistry, request.controls.solver_options);
            if (!request.calibration_laws.empty()) validate_calibration_laws(request.calibration_laws, {row});
            validate_declaration(row, *model, request.calibration_laws);
            admitted.emplace_back(std::move(row));
        } catch (const std::logic_error& error) {
            admitted.emplace_back(PredictionUncertainty{FitCovarianceStatus::Unavailable, error.what(), {}, {}, ObservationStatus::InadmissibleTrial});
        }
    }
    return admitted;
}

static void predict_fit(const FitRequest& request, const std::vector<RefitPrediction>& rows, FitResult& result, bool values_only = false) {
    const auto& covariance = result.covariance;
    const auto scale = model_variance_scale(request, result);
    using C = FitCovarianceStatus;
    const C outcome = values_only ? C::NotEvaluated : covariance.outcome != C::Available ? covariance.outcome
        : covariance.optimizer.empty() ? C::Unavailable : !scale ? C::MissingVarianceFactor : C::Available;
    const bool sandwich = !values_only && !covariance.sandwich_optimizer.empty();
    const C refused = outcome == C::Available ? C::Unavailable : outcome;
    auto& predictions = result.prediction_uncertainty;
    if (rows.empty()) return;
    predictions.assign(rows.size(), PredictionUncertainty{outcome});
    if (!values_only && result.predictions.empty()) return;
    RowIndices selected;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        if (const auto* failure = std::get_if<PredictionUncertainty>(&rows[i])) {
            predictions[i] = *failure;
            predictions[i].outcome = refused;
        } else selected.push_back(i);
    }
    const bool columns = outcome == C::Available || sandwich;
    // Keep projection refusals local to their rows. Split only when the evaluator cannot finish the batch.
    const auto evaluate = [&](const auto& self, std::size_t begin, std::size_t end) -> void {
        const auto count = end - begin;
        if (!count) return;
        FitRequest point{request.parameters, request.thermochemistry, request.coordinates, {}, {}, request.controls, request.holds};
        point.controls.loss = {};
        point.calibration_laws = request.calibration_laws;
        point.observations.reserve(count);
        for (auto j = begin; j < end; ++j) point.observations.push_back(std::get<Observation>(rows[selected[j]]));
        FitResult failures;
        ObservationEvaluation evaluation;
        ObservationEvaluator::Impl evaluator(std::move(point), failures, std::vector<double>(count, 1.0), {}, true);
        evaluator.terminal = true;
        evaluator.report_refusal = [&](std::size_t j, ObservationStatus status, const std::string& message, std::optional<double> value) {
            predictions[selected[begin + j]] = {refused, message, value, {}, status};
        };
        if (!evaluator.evaluate(result.optimizer, columns, evaluation)) {
            if (count == 1) {
                const auto& f = failures.failures.back();
                predictions[selected[begin]] = {refused, f.message, f.central_value, {}, f.status};
            } else {
                self(self, begin, begin + count / 2);
                self(self, begin + count / 2, end);
            }
            return;
        }
        const auto width = result.optimizer.size();
        for (std::size_t j = 0; j < count; ++j) {
            if (evaluation.statuses[j] != ObservationStatus::Available) continue;
            auto& out = predictions[selected[begin + j]];
            out = {outcome, {}, evaluation.predictions[j], {}, ObservationStatus::Available};
            if (!columns) continue;
            const Eigen::Map<const Eigen::VectorXd> gradient(evaluation.optimizer_gradient.data() + j * width, width);
            const auto variance = [&](const std::vector<double>& values, double factor) -> std::optional<double> {
                const Eigen::Map<const Eigen::MatrixXd> c(values.data(), width, width);
                const double v = factor * gradient.dot(c * gradient);
                return std::isfinite(v) && v >= 0.0 ? std::optional{v} : std::nullopt;
            };
            if (sandwich) out.sandwich_variance = variance(covariance.sandwich_optimizer, 1.0);
            if (outcome == C::Available) {
                out.variance = variance(covariance.optimizer, *scale);
                if (!out.variance) out.outcome = C::Unavailable;
            }
        }
    };
    evaluate(evaluate, 0, selected.size());
}

static auto predict_refit(const FitRequest& request, const std::vector<RefitPrediction>& rows,
                          const std::vector<double>& optimizer) {
    FitResult point;
    point.optimizer = optimizer;
    predict_fit(request, rows, point, true);
    return std::move(point.prediction_uncertainty);
}

FitResult fit(const FitRequest& request, const std::vector<Observation>& prediction_rows) {
    auto result = fit_parameters(request);
    if (!prediction_rows.empty()) predict_fit(request, admit_predictions(request, prediction_rows, !result.predictions.empty()), result);
    return result;
}

FitResult fit_from_start(FitRequest request, const std::vector<double>& start) {
    return fit_from_start(std::move(request), &start, std::nullopt);
}

FitResult fit_from_start(FitRequest request, const std::vector<double>* start,
    std::optional<std::chrono::steady_clock::time_point> deadline) {
    if (!start) return fit_parameters(request, deadline);
    try {
        const auto width = request.coordinates.coordinates.size();
        require(start->size() >= width && (start->size() == width || request.uncertainty), "fit start width");
        const std::vector<double> parameters_start(start->begin(), start->begin() + width);
        request.parameters = evaluate_coordinates(request.parameters, request.coordinates, parameters_start, request.holds,
            request.thermochemistry, request.controls.solver_options).parameters;
        request.coordinates.apply(request.observations, parameters_start, false, &request.calibration_laws);
        request.start = *start;
        return fit_parameters(request, deadline);
    } catch (const std::invalid_argument& error) {
        FitResult failed(request); failed.optimizer = *start; failed.message = error.what(); return failed;
    }
}

std::vector<FitResult> fit_sequence(FitRequest request, const std::vector<std::vector<double>>& starts,
    int iterations, double seconds, const std::vector<Observation>& prediction_rows) {
    require(iterations > 0 && std::isfinite(seconds) && seconds > 0.0, "shared fit budgets");
    const auto begin = std::chrono::steady_clock::now();
    std::vector<FitResult> results;
    for (const auto& start : starts) {
        const double remaining = seconds - std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
        if (iterations <= 0 || remaining <= 0.0) break;
        auto trial = request;
        trial.controls.maximum_iterations = std::min(request.controls.maximum_iterations, iterations);
        trial.controls.maximum_elapsed_time_seconds = std::min(request.controls.maximum_elapsed_time_seconds, remaining);
        results.push_back(fit_from_start(std::move(trial), start));
        iterations -= static_cast<int>(results.back().iterations);
    }
    if (!prediction_rows.empty() && !results.empty()) {
        const auto admitted = admit_predictions(request, prediction_rows, std::any_of(results.begin(), results.end(), [](const auto& r) { return !r.predictions.empty(); }));
        for (auto& result : results) predict_fit(request, admitted, result);
    }
    return results;
}

namespace {

BootstrapRecord run_refit(FitRequest request, BootstrapRecord draw, const std::vector<std::size_t>& groups,
    const std::vector<std::vector<double>>& starts, const std::vector<RefitPrediction>& prediction_rows) {
    draw.process_id = process_id();
    const bool robust = robust_loss(request);
    if (robust) request.multiplicities.assign(groups.size(), 1);
    for (std::size_t i = 0; i < groups.size(); ++i) if (groups[i] < draw.multiplicities.size()) {
        const auto count = draw.multiplicities[groups[i]];
        if (robust) request.multiplicities[i] = count;
        else request.weights[i] *= count;
    }
    const auto [lower, upper] = request.coordinates.optimizer_bounds();
    for (const auto& start : starts) {
        const auto begin = std::chrono::steady_clock::now();
        auto fit = fit_from_start(request, start);
        auto& row = draw.starts.emplace_back(RefitStart{fit.status, fit.termination, fit.message, fit.usable, fit.final_cost,
            std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count(),
            fit.covariance.projected_gradient_norm, fit.covariance.rank, fit.iterations, fit.residual_evaluations,
            fit.jacobian_evaluations, std::move(fit.optimizer), std::move(fit.physical), {}, {}, {}, {},
            fit.covariance.outcome, fit.covariance.information_margin, fit.refit_negative_curvature});
        for (const auto i : fit.covariance.active_bounds) {
            if (row.optimizer[i] - lower[i] < policy::FIT_ACTIVE_BOUND_DISTANCE.value) row.active_lower.push_back(i);
            if (upper[i] - row.optimizer[i] < policy::FIT_ACTIVE_BOUND_DISTANCE.value) row.active_upper.push_back(i);
        }
        if (!fit.failures.empty()) row.first_failure = std::move(fit.failures.front());
        for (std::size_t i = 0; i < fit.weighted_residuals.size(); ++i) {
            if (request.observations[i].kind != ObservationKind::Stability) continue;
            row.stability_weighted_residuals.emplace_back(i, fit.weighted_residuals[i]);
            if (row.status == "converged" && !row.usable && fit.stability_predictions[i]) {
                const auto& replay = *fit.stability_predictions[i];
                if (!replay.stability || !replay.stability->available)
                    row.message += "; stability replay, row " + std::to_string(i) + ": "
                        + (replay.stability ? replay.stability->cause : replay.message);
            }
        }
    }
    classify_refit(draw, lower.size());
    if (draw.selected_start && !prediction_rows.empty())
        draw.predictions = predict_refit(request, prediction_rows, draw.starts[*draw.selected_start].optimizer);
    return draw;
}

}  // namespace

BootstrapResult bootstrap_fit(FitRequest request, const FitResult& base, const Multiplicities& draws,
    const std::vector<double>& levels, const std::optional<std::vector<std::vector<double>>>& declared_starts,
    const std::vector<Observation>& prediction_rows) {
    require(!request.uncertainty, "bootstrap with measurement uncertainty is unsupported");
    require(!request.minimax, "bootstrap with minimax is unsupported");
    validate_fit_request(request);
    require(!request.groups.empty(), "bootstrap needs declared groups");
    require(base.usable && base.status == "converged" && request.coordinates.within_bounds(base.optimizer),
        "bootstrap needs a usable fitted base point");
    const auto independent = request.coordinates.active_parameters().size();
    require(base.physical.size() == request.coordinates.physical_count() + request.holds.size(), "bootstrap base physical coordinate count");
    auto seed = request.parameters;
    for (std::size_t i = 0; i < request.holds.size(); ++i) {
        const auto& hold = request.holds[i];
        const double diameter = base.physical[independent + i];
        require(diameter >= hold.lower && diameter <= hold.upper, "bootstrap base held diameter outside bracket");
        seed.born_diameter_angstrom.at(hold.reference.species.at(0)) = diameter;
    }
    // An admitted held diameter satisfies both original hold criteria on the first evaluation.
    const auto chart = evaluate_coordinates(seed, request.coordinates, base.optimizer, request.holds, request.thermochemistry,
        request.controls.solver_options);
    require(core::bitwise_equal(base.physical, chart.physical), "bootstrap base physical coordinates differ from the fitted chart");
    require(!levels.empty(), "bootstrap needs range levels");
    (void)refit_statistics({}, 0, {}, levels);
    auto starts = declared_starts.value_or(std::vector<std::vector<double>>{base.optimizer});
    require(!starts.empty(), "bootstrap needs at least one start");
    require(!draws.empty(), "bootstrap needs at least one draw");
    if (request.weights.empty()) request.weights.assign(request.observations.size(), 1.0);

    BootstrapResult result;
    result.start_rule = declared_starts ? "declared_starts" : "base_optimum";
    result.selected_counts.resize(starts.size());
    std::map<std::size_t, std::size_t> labels;
    const auto sampled = objective_rows(request, 0, false);
    for (auto row : sampled) labels.try_emplace(request.groups[row]);
    require(!labels.empty(), "bootstrap needs positive-weight data groups");
    for (auto& [label, index] : labels) {
        index = result.group_labels.size();
        result.group_labels.push_back(label);
    }
    std::vector<std::size_t> groups(request.groups.size(), result.group_count());
    for (auto row : sampled) groups[row] = labels.at(request.groups[row]);
    request.groups.clear();
    result.records.resize(draws.size());
    for (std::size_t i = 0; i < draws.size(); ++i) {
        require(draws[i].size() == result.group_count(), "bootstrap multiplicity width must match the positive-weight data groups");
        result.records[i].index = i;
        result.records[i].multiplicities = draws[i];
    }
    auto admission = admit_predictions(request, prediction_rows);
    result.base_predictions = predict_refit(request, admission, base.optimizer);
    const auto workers = fit_workers(request.controls.workers);
    request.controls.workers = 1;
    run_fit_partitions(result.records.size(), workers, [&](std::size_t i) {
        auto& record = result.records[i];
        try {
            record = run_refit(request, record, groups, starts, admission);
        } catch (const std::runtime_error& error) {
            record.message = error.what();
        }
    });
    return summarize_bootstrap(std::move(result), base, levels);
}

}  // namespace epcsaft::regression
