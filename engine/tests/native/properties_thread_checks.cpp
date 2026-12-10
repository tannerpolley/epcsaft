#include "properties_checks_shared.hpp"

#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <new>
#include <sstream>
#include <string_view>
#include <thread>

namespace epcsaft::detail {

struct HelmholtzWorkspaceChecks {
    static std::size_t idle_count() { return HelmholtzModel::idle_workspace_count(); }
    static std::shared_ptr<const HelmholtzDerivatives> center(const HelmholtzModel& model,
        const std::vector<double>& key) {
        return model.reference_center(key);
    }
    static std::size_t center_count(const HelmholtzModel& model) {
        std::lock_guard lock(model.cache_mutex_);
        return model.centrals_.size();
    }
};

}  // namespace epcsaft::detail

namespace {
using namespace epcsaft;
using properties_support::associating_binary;
using properties_support::aqueous_electrolyte;
using properties_support::ethane;
using Workspaces = detail::HelmholtzWorkspaceChecks;
constexpr double temperature = 320.0, pressure = 100000.0, volume = 0.005;
constexpr auto branch = DensityBranch::Liquid;
constexpr auto available = PropertyActionStatus::Available;
const std::vector<double> pure{1.0}, mixture{0.04, 0.96}, salt{0.98, 0.01, 0.01};
const std::vector<PropertyObservable> observables{
    PropertyObservable::ResidualEnthalpy, PropertyObservable::ResidualIsochoricHeatCapacity};
const PressureActionDirection reference_motion{1.0, 500.0, {}, {}};
std::vector<PressureActionDirection> pressure_motions(std::size_t components) {
    auto direction = reference_motion;
    direction.composition.resize(components);
    return {std::move(direction)};
}

auto counts(const SweepCounters& c) {
    return std::array{c.forward, c.reverse, c.hessian_calls, c.recordings, c.directional_paths, c.maximum_energy_order};
}

class Barrier {
public:
    explicit Barrier(std::size_t participants) : participants_(participants), remaining_(participants) {}

    void arrive_and_wait() {
        std::unique_lock lock(mutex_);
        const auto generation = generation_;
        if (--remaining_ == 0) {
            ++generation_;
            remaining_ = participants_;
            ready_.notify_all();
        } else ready_.wait(lock, [&] { return generation_ != generation; });
    }

private:
    const std::size_t participants_;
    std::size_t remaining_, generation_ = 0;
    std::mutex mutex_;
    std::condition_variable ready_;
};

// Record dimensions and availability explicitly, then the raw bits of every numerical field.
struct Replay {
    std::ostringstream out;
    std::size_t numbers = 0;

    template<class... Fields> void fields(const Fields&... values) { (put(values), ...); }
    void put(double value) {
        std::uint64_t bits;
        static_assert(sizeof(bits) == sizeof(value));
        std::memcpy(&bits, &value, sizeof(bits));
        ++numbers;
        out << std::hex << bits << std::dec << ' ';
    }
    void put(std::string_view value) { out << value.size() << ':' << value << ' '; }
    template<class T, std::enable_if_t<std::is_integral_v<T>, int> = 0>
    void put(T value) { out << value << ' '; }
    template<class T, std::enable_if_t<std::is_enum_v<T>, int> = 0>
    void put(T value) { put(static_cast<int>(value)); }
    template<class T> void put(const std::optional<T>& value) {
        put(value.has_value());
        if (value) put(*value);
    }
    template<class T> void put(const std::shared_ptr<T>& value) {
        put(static_cast<bool>(value));
        if (value) put(*value);
    }
    template<class T> void put(const std::vector<T>& values) {
        put(values.size());
        for (const auto& value : values) put(value);
    }
    template<class T, std::size_t N> void put(const std::array<T, N>& values) {
        for (const auto& value : values) put(value);
    }
    template<class T, class U> void put(const std::pair<T, U>& value) { fields(value.first, value.second); }

    void put(const policy::Tolerance& c) { fields(c.name, c.value); }
    void put(const core::ConditioningObservation& c) {
        fields(c.operation, c.basis, c.norm, c.method, c.cause, c.point_kind, c.criterion, c.dimension,
            c.rank, c.precision_bits, c.iteration, c.attempt, c.stage, c.phase, c.component, c.threshold,
            c.condition, c.matrix_norm, c.error, c.criterion_value, c.export_displacement,
            c.coordinates, c.row_scale, c.column_scale, c.controls, c.available);
    }
    void put(const core::NumericalRank& c) {
        fields(c.basis, c.dimension, c.rank, c.threshold, c.observation, c.first_conditioning_warning);
    }
    void put(const core::Convergence& c) {
        fields(c.residual, c.criterion, c.floor, c.amplification, c.contraction, c.iterations, c.evaluations,
            c.stop, c.cause, c.rank, c.backward_error, c.limit);
    }
    void put(const DensityPressureWitness& w) {
        fields(w.precision_bits, w.lower_density, w.upper_density, w.lower_residual_pa, w.upper_residual_pa,
            w.pressure_uncertainty_pa, w.lower_log_packing, w.upper_log_packing);
    }
    void put(const DensityPressureClosure& c) {
        fields(c.target_pressure_pa, c.achieved_pressure_pa, c.signed_residual_pa, c.relative_residual,
            c.relative_tolerance, c.requested_tolerance_met, c.witness);
    }
    void put(const HelmholtzDerivatives& d) {
        fields(d.value, d.gradient, d.hessian, d.volume_second_derivative, d.gradient_floor, d.gradient_error,
            d.site_fractions, d.site_sensitivity.rows(), d.site_sensitivity.cols());
        for (Eigen::Index j = 0; j < d.site_sensitivity.cols(); ++j)
            for (Eigen::Index i = 0; i < d.site_sensitivity.rows(); ++i) put(d.site_sensitivity(i, j));
        fields(static_cast<bool>(d.complete_hessian), d.rank_records, d.first_numerical_failure, d.association_refinement);
    }
    void put(const State& s) {
        fields(s.temperature, s.requested_pressure, s.composition, s.hard_chain, s.dispersion, s.association,
            s.debye_huckel, s.msa, s.born, s.dipolar, s.cation_mixing, s.bulk_relative_permittivity,
            s.residual_helmholtz, s.compressibility_factor, s.pressure, s.residual_chemical_potential_over_rt,
            s.log_fugacity_coefficient, s.component_property_status, s.calorics, s.thermochemistry_status,
            s.molar_density, s.pressure_density_derivative, s.log_fugacity_parameter_derivative,
            s.density_parameter_derivative, s.permittivity_parameter_derivative, s.unavailable_properties,
            s.site_fractions, s.pathway_weight, s.density_convergence, s.density_pressure_closure,
            s.density_branch, s.requested_density_branch, s.stable_root_count, s.density_loop.negative_slope_density,
            s.density_loop.first_negative_slope_density, s.density_loop.last_negative_slope_density,
            s.isothermal_compressibility, s.isobaric_expansivity, s.heat_capacity_ratio, s.isentropic_compressibility,
            s.speed_of_sound, s.joule_thomson_coefficient, s.partial_molar_volume, s.partial_molar_enthalpy,
            s.partial_molar_entropy, s.first_numerical_failure, s.rank_records);
    }
    void diagnostics(const PropertyActionDiagnostics& d, bool include_work) {
        fields(d.site_rank, d.site_pivot_ratio, d.association_residual, d.pressure_density_derivative,
            d.pressure_residual, d.stability_determinant, d.branch, d.returned_branch, d.stable_root_count,
            d.first_numerical_failure, d.site_conditioning);
        if (include_work) fields(d.site_factorizations, d.site_solves, d.pressure_factorizations, d.pressure_solves,
            d.thermal_evaluations, d.recordings, d.directional_paths, d.forward_sweeps);
    }
    void action(const PropertyActionBatch& a, bool include_work) {
        fields(a.results.size(), a.maximum_energy_order, a.molar_density, a.density_action, a.density_mixed_action,
            a.density_status, a.density_message, a.density_structure_refused, a.density_convergence, a.density_pressure_closure);
        for (const auto& r : a.results) fields(r.observable, r.component, r.value, r.action, r.status, r.energy_order);
        diagnostics(a.diagnostics, include_work);
    }
    void reference(const ReferenceTaylor& r, bool include_work) {
        fields(r.contraction, r.volume, r.status);
        diagnostics(r.diagnostics, include_work);
    }
};

void serial_replay(Replay& replay) {
    const HelmholtzModel model(aqueous_electrolyte());
    constexpr double liquid_volume = 1.0 / 55000.0;
    const auto sweep = [&](std::string_view step) {
        replay.fields(step, counts(model.counters()));
        replay.out << '\n';
    };
    replay.put(model.evaluate(temperature, liquid_volume, salt, DerivativeOrder::Hessian));
    sweep("evaluate/cold");
    replay.put(model.evaluate(temperature, liquid_volume, salt, DerivativeOrder::Hessian));
    sweep("evaluate/warm");
    const auto state = model.state_at_pressure(temperature, pressure, salt, branch, {}, true);
    CHECK(state.molar_density > 0.0);
    replay.put(state);
    sweep("state");
    replay.action(model.pressure_actions(temperature, pressure, salt, branch, observables, pressure_motions(salt.size())), true);
    sweep("actions");

    ReferenceTaylorBatch batch(model.identity());
    const std::vector<double> solvent{1.0, 0.0, 0.0}, ions{0.0, 1.0, 1.0};
    const auto reference = [&](double t, bool dilute, ReferenceTaylorBatch* cache) {
        ReferenceTaylorError error;
        const auto r = model.reference_taylor(t, liquid_volume, solvent, ions, reference_motion, 1, dilute, &error, cache);
        CHECK(r.status == (dilute ? available : PropertyActionStatus::IonicInsertion));
        replay.reference(r, true);
        replay.fields(error.fixed, error.pressure, error.pressure_floor, error.temperature_coefficient);
    };
    reference(temperature, true, &batch);
    sweep("reference/cold");
    reference(temperature, true, &batch);
    sweep("reference/warm-batch");
    reference(temperature, true, nullptr);
    sweep("reference/warm-center");
    for (int i = 1; i <= 16; ++i) {
        reference(temperature + i, true, nullptr);
        sweep("reference/fill");
    }
    reference(temperature, true, nullptr);
    sweep("reference/evicted-center");
    reference(temperature, false, nullptr);
    sweep("reference/unsupported");
    model.reset_counters();
    sweep("reset");

    struct Cancel {};
    try {
        model.pressure_actions(temperature, pressure, salt, branch, observables, {}, nullptr,
            [&](const auto& apply) {
                const auto a = apply(pressure_motions(salt.size()));
                CHECK(a.density_status == available);
                replay.action(a, true);
                throw Cancel{};
            });
        CHECK(false);
    } catch (const Cancel&) {
        CHECK(model.counters().forward > 0);
        sweep("actions/partial-exception");
    }
}

double evaluate_ethane(const HelmholtzModel& model) {
    return model.evaluate(temperature, volume, pure, DerivativeOrder::Gradient).value;
}

void evaluate_from_earlier_tls_destructor(const HelmholtzModel& model, double expected) {
    struct Cleanup {
        const HelmholtzModel& model;
        double expected;
        ~Cleanup() { CHECK(core::bitwise_equal(evaluate_ethane(model), expected)); }
    };
    std::thread worker([&] {
        thread_local Cleanup cleanup{model, expected};
        (void)cleanup;
        CHECK(core::bitwise_equal(evaluate_ethane(model), expected));
    });
    worker.join();
}

void lifetime_and_reclamation() {
    auto dead = std::make_unique<HelmholtzModel>(ethane());
    const HelmholtzModel survivor(ethane());
    const auto expected = evaluate_ethane(survivor);
    auto* recorded = dead.get();
    Barrier step(2);
    std::thread worker([&] {
        CHECK(core::bitwise_equal(evaluate_ethane(*recorded), expected));
        CHECK(core::bitwise_equal(evaluate_ethane(survivor), expected));
        CHECK(Workspaces::idle_count() == 2);
        step.arrive_and_wait();
        step.arrive_and_wait();
        for (int i = 0; i < 3; ++i) CHECK(core::bitwise_equal(evaluate_ethane(survivor), expected));
        CHECK(Workspaces::idle_count() == 1);
        step.arrive_and_wait();
    });
    step.arrive_and_wait();
    dead.reset();
    step.arrive_and_wait();
    survivor.pressure_actions(temperature, pressure, pure, DensityBranch::Vapor, observables, {}, nullptr,
        [&](const auto& apply) {
            CHECK(apply(pressure_motions(pure.size())).density_status == available);
            step.arrive_and_wait();
            worker.join();
            CHECK(apply(pressure_motions(pure.size())).density_status == available);
        });
    CHECK(core::bitwise_equal(evaluate_ethane(survivor), expected));
    evaluate_from_earlier_tls_destructor(survivor, expected);

    std::thread replacement([&] {
        const HelmholtzModel fresh(ethane());
        CHECK(core::bitwise_equal(evaluate_ethane(fresh), expected));
        CHECK(fresh.counters().recordings == 1);
    });
    replacement.join();

    std::vector<std::unique_ptr<HelmholtzModel>> models;
    for (int i = 0; i < 10; ++i) models.push_back(std::make_unique<HelmholtzModel>(ethane()));
    std::thread lru([&] {
        for (int i = 0; i < 8; ++i) evaluate_ethane(*models[i]);
        evaluate_ethane(*models[0]);
        evaluate_ethane(*models[8]);
        CHECK(Workspaces::idle_count() == 8);
        evaluate_ethane(*models[0]);
        CHECK(models[0]->counters().recordings == 1);
        evaluate_ethane(*models[1]);
        CHECK(models[1]->counters().recordings == 2);
        CHECK(Workspaces::idle_count() == 8);
    });
    lru.join();
}

void deferred_address_reuse() {
    alignas(HelmholtzModel) std::byte storage[sizeof(HelmholtzModel)];
    auto p = aqueous_electrolyte();
    p.permittivity_form = PermittivityForm::DensityTemperatureIonSuppression;
    p.dielectric_volume_m3_per_mol[0] = 0.3777e-3;
    p.dielectric_temperature_k[0] = 1403.0;
    auto* model = ::new (storage) HelmholtzModel(p);
    const HelmholtzModel reference(p);
    constexpr double v = 1.0 / 55000.0;
    const auto expected = reference.evaluate(temperature, v, salt, DerivativeOrder::PhaseHessian);
    auto pending = reference.evaluate(temperature, v, salt, DerivativeOrder::PhaseGradient);
    Barrier step(2);
    std::thread worker([&] {
        auto deferred = model->evaluate(temperature, v, salt, DerivativeOrder::PhaseGradient);
        CHECK(deferred.complete_hessian && deferred.hessian.empty());
        step.arrive_and_wait();
        step.arrive_and_wait();
        try {
            deferred.complete_hessian(*model, deferred);
            CHECK(false);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string_view(e.what()) == "phase Hessian completion model or point mismatch");
        }
        CHECK(deferred.hessian.empty());
        const auto fresh = model->evaluate(temperature, v, salt, DerivativeOrder::PhaseHessian);
        CHECK(core::bitwise_equal(fresh.hessian, expected.hessian));
        CHECK(model->counters().recordings == 1);
        CHECK(Workspaces::idle_count() == 1);
        CHECK(pending.complete_hessian && pending.hessian.empty());
        pending.complete_hessian(reference, pending);
        CHECK(core::bitwise_equal(pending.hessian, expected.hessian));
    });
    step.arrive_and_wait();
    auto* address = model;
    std::destroy_at(model);
    model = ::new (storage) HelmholtzModel(std::move(p));
    CHECK(model == address);
    step.arrive_and_wait();
    worker.join();
    CHECK(reference.counters().recordings == 2);
    std::destroy_at(model);
}

void publication_and_reentry() {
    const HelmholtzModel model(ethane());
    evaluate_ethane(model);
    model.reset_counters();
    Barrier step(2);
    std::thread worker([&] {
        try {
            model.pressure_actions(temperature, pressure, pure, DensityBranch::Vapor, observables, {}, nullptr,
                [&](const auto& apply) {
                    const auto action = apply(pressure_motions(pure.size()));
                    CHECK(action.density_status == available);
                    step.arrive_and_wait();
                    step.arrive_and_wait();
                    evaluate_ethane(model);
                });
            CHECK(false);
        } catch (const std::logic_error& e) {
            CHECK(std::string_view(e.what()) == "re-entrant HelmholtzModel evaluation");
        }
        evaluate_ethane(model);
    });
    step.arrive_and_wait();
    const auto unpublished = model.counters();
    model.reset_counters();
    step.arrive_and_wait();
    worker.join();
    CHECK(counts(unpublished) == counts(SweepCounters{}));
    const auto finished = model.counters();
    CHECK(finished.forward > 0 && finished.recordings == 2 && finished.maximum_energy_order > 0);
    evaluate_ethane(model);
    CHECK(model.counters().recordings == finished.recordings);

    // A lease stays pinned across nested calls, even when all eight idle places are used.
    model.pressure_actions(temperature, pressure, pure, DensityBranch::Vapor, observables, {}, nullptr,
        [&](const auto& apply) {
            std::vector<std::unique_ptr<HelmholtzModel>> nested;
            for (int i = 0; i < 9; ++i) {
                nested.push_back(std::make_unique<HelmholtzModel>(ethane()));
                evaluate_ethane(*nested.back());
            }
            CHECK(Workspaces::idle_count() == 8);
            CHECK(apply(pressure_motions(pure.size())).density_status == available);
        });
}

void live_center_reader() {
    const HelmholtzModel model(ethane());
    const auto get = [&](double t, ReferenceTaylorBatch* batch) {
        const auto r = model.reference_taylor(t, volume, pure, pure, reference_motion, 1, false, nullptr, batch);
        CHECK(r.status == available);
        return r;
    };
    ReferenceTaylorBatch shared(model.identity());
    const auto expected = get(temperature, &shared);
    const std::vector<double> key{temperature, volume, 1.0};
    std::weak_ptr<const HelmholtzDerivatives> evicted;
    Barrier step(2);
    std::thread reader([&] {
        const auto center = Workspaces::center(model, key);
        CHECK(center);
        evicted = center;
        Replay before;
        before.put(*center);
        step.arrive_and_wait();
        step.arrive_and_wait();
        Replay after;
        after.put(*center);
        CHECK(before.out.str() == after.out.str());
        const auto cached = get(temperature, &shared);
        CHECK(core::bitwise_equal(cached.contraction, expected.contraction));
        CHECK(cached.diagnostics.forward_sweeps == 0);
    });
    step.arrive_and_wait();
    for (int i = 1; i <= 16; ++i) get(temperature + i, &shared);
    const auto size = Workspaces::center_count(model);
    const bool still_owned = !evicted.expired();
    const bool removed = !Workspaces::center(model, key);
    step.arrive_and_wait();
    reader.join();
    CHECK(size == 16 && still_owned && removed);
    CHECK(evicted.expired());
}

void mixed_calls() {
    const HelmholtzModel associating(associating_binary()), electrolyte(aqueous_electrolyte());
    ReferenceTaylorBatch serial_batch(electrolyte.identity()), worker_batch(electrolyte.identity());
    const auto sweep = [&](ReferenceTaylorBatch& batch, bool mark_miss, Replay& result) {
        for (const auto& [model, x] : {std::pair{&associating, &mixture}, std::pair{&electrolyte, &salt}}) {
            for (double t : {temperature, temperature + 10}) {
                const auto state = model->state_at_pressure(t, pressure, *x, branch, {}, true);
                CHECK(state.molar_density > 0);
                result.put(state);
                result.put(model->evaluate(t, 1.0 / state.molar_density, *x, DerivativeOrder::Hessian));
                const auto action = model->pressure_actions(t, pressure, *x, branch, observables, pressure_motions(x->size()));
                CHECK(action.density_status == available);
                CHECK(action.results.size() == observables.size());
                for (const auto& row : action.results) CHECK(row.status == available && row.action);
                result.action(action, false);
            }
        }
        for (double t : {temperature, temperature + 10}) {
            const auto ref = electrolyte.reference_taylor(t, 1.0 / 55000.0, {1.0, 0.0, 0.0},
                {0.0, 1.0, 1.0}, reference_motion, 1, true, nullptr, &batch);
            CHECK(ref.status == available);
            if (!mark_miss) CHECK(ref.diagnostics.forward_sweeps == 0);
            result.reference(ref, false);
        }
    };
    Replay serial;
    sweep(serial_batch, true, serial);
    const auto expected = serial.out.str();
    constexpr std::size_t thread_count = 8;
    Barrier start(thread_count);
    std::vector<std::thread> workers;
    for (std::size_t i = 0; i < thread_count; ++i) workers.emplace_back([&] {
        start.arrive_and_wait();
        for (int pass = 0; pass < 2; ++pass) {
            Replay actual;
            sweep(worker_batch, pass == 0, actual);
            CHECK(actual.out.str() == expected);
            start.arrive_and_wait();
        }
    });
    for (auto& worker : workers) worker.join();
    std::cout << "mixed calls: " << thread_count << " workers, 2 passes, " << serial.numbers
        << " floating-point fields per worker and pass\n";
}

void slot_capacity() {
    const HelmholtzModel model(ethane());
    const auto expected = evaluate_ethane(model);
    for (int i = 0; i < 300; ++i) {
        std::thread worker([&] { CHECK(core::bitwise_equal(evaluate_ethane(model), expected)); });
        worker.join();
    }
    for (const int live : {64, 256}) {
        std::mutex mutex;
        std::condition_variable ready;
        int arrived = 0;
        bool release = false;
        std::vector<std::thread> workers;
        const auto finish = [&] {
            {
                std::lock_guard lock(mutex);
                release = true;
            }
            ready.notify_all();
            for (auto& worker : workers) worker.join();
        };
        try {
            for (int i = 1; i < live; ++i) workers.emplace_back([&] {
                CHECK(core::bitwise_equal(evaluate_ethane(model), expected));
                std::unique_lock lock(mutex);
                ++arrived;
                ready.notify_all();
                ready.wait(lock, [&] { return release; });
            });
            {
                std::unique_lock lock(mutex);
                ready.wait(lock, [&] { return arrived == live - 1; });
            }
            CHECK(core::bitwise_equal(evaluate_ethane(model), expected));
            if (live == 256) {
                std::thread overflow([&] {
                    try {
                        evaluate_ethane(model);
                        CHECK(false);
                    } catch (const std::runtime_error& error) {
                        CHECK(std::string_view(error.what()) == "CppAD thread slots exhausted (maximum 256 live threads)");
                    }
                });
                overflow.join();
            }
        } catch (...) {
            finish();
            throw;
        }
        finish();
    }
    std::cout << "slots: 300 joined workers, 64 and 256 live callers, typed refusal for caller 257\n";
}
}  // namespace

int main(int argc, char** argv) {
    Replay serial;
    serial_replay(serial);
    if (argc == 2 && std::string_view(argv[1]) == "--serial-replay") {
        std::cout << serial.out.str();
        return 0;
    }
    std::cout << "serial replay: " << serial.numbers << " floating-point fields\n";
    lifetime_and_reclamation();
    deferred_address_reuse();
    publication_and_reentry();
    live_center_reader();
    mixed_calls();
    slot_capacity();
}
