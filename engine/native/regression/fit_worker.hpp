// Included once, by fit.cpp inside its anonymous namespace: fit-worker processes and their serialization.
#ifdef _WIN32
#include "fit_windows.hpp"
#else
#ifdef __APPLE__
#ifndef MSG_NOSIGNAL
#define MSG_NOSIGNAL 0  // SO_NOSIGPIPE on each worker socket
#endif
#elif !defined(SYS_close_range) && defined(__linux__) && defined(__x86_64__)
#define SYS_close_range 436  // The package targets linux-64, including the glibc 2.17 sysroot.
#endif
using Channel = int;
int extension_image = -1;

// Sources stay above inherited fd 3/4 so the child's descriptor copies cannot overwrite one another.
int open_image(const void* address) {
    Dl_info image{};
    if (!dladdr(address, &image)) return -1;
    const int opened = open(image.dli_fname, O_RDONLY | O_CLOEXEC);
    if (opened < 0) return -1;
    const int retained = fcntl(opened, F_DUPFD_CLOEXEC, 5);
    close(opened);
    return retained;
}

// Pin the mapped inode before an incremental link can replace the on-disk file.
const int native_image = open_image(reinterpret_cast<const void*>(&interrupted));
#endif

// Every member of a request aggregate in declaration order, named by position: the structured binding stops
// compiling when a member is added or removed, so a worker's request cannot silently omit one.
#define FIELDS(T, ...) template<class Record> auto fields(Record& item, const T*) { auto& [__VA_ARGS__] = item; return std::tie(__VA_ARGS__); }
FIELDS(ResidualEnergyAction, action, status, diagnostics)
FIELDS(PropertyActionDiagnostics, site_rank, site_factorizations, site_solves, site_pivot_ratio, association_residual,
    pressure_density_derivative, pressure_residual, stability_determinant, pressure_factorizations, pressure_solves, thermal_evaluations,
    recordings, directional_paths, forward_sweeps, branch, returned_branch, stable_root_count, first_numerical_failure, site_conditioning)
FIELDS(core::ConditioningObservation, operation, basis, norm, method, cause, point_kind, criterion, dimension, rank,
    precision_bits, attempt, stage, iteration, threshold, condition, matrix_norm, error, criterion_value, coordinates,
    row_scale, column_scale, controls, phase, component, export_displacement, available)
FIELDS(core::NumericalRank, basis, dimension, rank, threshold, observation, first_conditioning_warning)
FIELDS(FixedParameters, ideal_gas, a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r,
    association_precomputed_rule_slot, s, t, u, born_solvation_membership, v, w, x, y, z, A, B, solvent_molar_volume,
    C, D, E, F, G, H, I, J, K, L, M, N, association_volume_scale)
FIELDS(IdealPolynomial, a, b, c, d)
FIELDS(IdealCorrelation, a, b)
FIELDS(IdealInterval, a, b, c, d, e)
FIELDS(ThermochemistryRecord, a, b)
FIELDS(CoordinateTarget, a, b, c)
FIELDS(ReactionCoordinate, a, b, c, log_shifts)
FIELDS(Coordinate, a, b, c, d, e, f)
FIELDS(equilibrium::PhaseSpec, a, b, c, d, e, f, declared_composition_guess, g)
FIELDS(equilibrium::FeedSpec, a, b, c, d)
FIELDS(ReactionLogPolynomial, a, b, c, d, e, f, g, h, i, j)
FIELDS(equilibrium::ReactionSpec, a, b, c, d, e, f)
FIELDS(equilibrium::SolidSpec, a, b, c, d, e, f, g, calorics, pressure_min_pa, pressure_max_pa)
FIELDS(NeutralReferenceDeclaration, a, b, c, d)
FIELDS(equilibrium::CriticalDeclaration, a, b)
FIELDS(equilibrium::AffineLoading, a, b, c, d, e, f)
FIELDS(Countercurrent, stages, fixed_feeds, aqueous_transfer, organic_transfer, volume_m3, link_tolerance, max_sweeps)
FIELDS(Observation, a, b, c, d, e, f, g, analytical_solute_molality, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w, x, y, z, stability_options, pressure_reference, pressure_ratio, site, solvent, negative_log10, log_terms, countercurrent)
// Declaration validation refuses prepared trials before worker serialization.
template<class Record> auto fields(Record& item, const equilibrium::StabilityOptions*) {
    auto& [a, b, prepared, c, d, e, f, g, plane_value_errors] = item;
    return std::tie(a, b, c, d, e, f, g, plane_value_errors);
}
FIELDS(equilibrium::StabilityPhaseComparison, phase, added_species, missing_species, composition_max_distance, volume_log_distance)
FIELDS(equilibrium::StabilityTrial, disposition, a, b, c, d, e, f, g, h, i, seed, j, k, l, m, present_phase_comparisons, diagnostic_cause, n, o, pivot_only)
FIELDS(equilibrium::StabilityReport, a, b, c, d, e, f, g, h, i, j, k)
FIELDS(equilibrium::StabilityMeasure, a, options, b, c, d, e, f, g, h, i, coincident_supports)
FIELDS(HydrationHold, a, b, c, d, e, f)
FIELDS(Failure, a, b, c, d, e, f, convergence)
FIELDS(MeasuredInput, a, b, c, d, e, f)
FIELDS(MeasurementGroup, a, b, c, d)
FIELDS(MeasurementUncertainty, a, b, c, d)
FIELDS(InputColumn, group, input, kind, affine, lower, upper, feed)
FIELDS(MeasurementChart, membership, rows, columns, factor, feeds)
FIELDS(CoordinateSet, coordinates)
FIELDS(FitLoss, kind, scale)
FIELDS(GaussianPrior, coordinates, mean, covariance, contrasts)
FIELDS(FitControls, options, iterations, seconds, workers, loss)
FIELDS(CheckGroup, name, rows, metric, maximum, mean, baseline, report_only)
FIELDS(FitRequest, parameters, thermochemistry, coordinates, observations, weights, controls, holds, checks, baseline,
    singular_vectors, minimax, uncertainty, start, groups, priors, multiplicities)
FIELDS(MinimaxRequest, targets, scales, q, tolerance, distance, margin)
FIELDS(TrialFailure, trial, observation, optimizer, status, message, jacobian, actions, first, value, convergence)
FIELDS(RefitStart, status, termination, message, usable, cost, seconds, projected_gradient, rank, iterations,
    residual_evaluations, jacobian_evaluations, optimizer, physical, lower, upper, failure, stability,
    covariance_outcome, information_margin, negative_curvature)
FIELDS(PredictionUncertainty, outcome, message, value, variance, status, sandwich_variance)
FIELDS(BootstrapRecord, index, process, outcome, message, multiplicities, starts, selected, predictions)
// Admission refuses discovery and spinodal conditions before this transport.
template<class Record> auto fields(Record& item, const equilibrium::EquilibriumProblem*) {
    auto& [origin, a, b, c, d, prescribed, e, f, g, h, discovery, j, k, volume_m3, internal_energy_j,
        molar_enthalpy, molar_entropy, molar_volume, molar_internal_energy, spinodal, l, m, loading, n, o, solids] = item;
    return std::tie(origin, a, b, c, d, prescribed, e, f, g, h, j, k, volume_m3, internal_energy_j,
        molar_enthalpy, molar_entropy, molar_volume, molar_internal_energy, l, m, loading, n, o, solids);
}
// Saturation replies carry physical records and estimates; compiled caches and optimizer memory stay in the worker.
FIELDS(equilibrium::NumericalEstimate, a, b, c, d, e)
FIELDS(equilibrium::EquilibriumComparison, a, b, c, d, e)
FIELDS(equilibrium::EquilibriumNumericalEstimates, a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w)
FIELDS(equilibrium::SaturationOperand, a, b, c)
FIELDS(equilibrium::SaturationCandidate, a, b, c)
FIELDS(equilibrium::SaturationComparison, a, b, c, d)
FIELDS(equilibrium::SolvedStateActionDiagnostics, a, b, c, d, e, f, g, h, i, j)
FIELDS(equilibrium::IpoptPoint, a, b, c, d, e, f, g, h, i)
FIELDS(equilibrium::IpoptDiagnostics, a, b, c, d, e, f, g, h, i, j)
FIELDS(equilibrium::SaturationNode, a, b, c, d, e, f, g, h, i, j, k, l)
FIELDS(equilibrium::SaturationSearch, a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p, q, r, s, t, u, v, w)
FIELDS(equilibrium::EquilibriumResult::HeldSpecies, phase, species, fraction, chemical_row, complementarity, response)
template<class Record> auto fields(Record& v, const equilibrium::EquilibriumResult*) {
    return std::tie(v.declaration, v.success, v.message, v.solver_status, v.temperature, v.pressure,
        v.amounts, v.feed_composition, v.mole_fractions, v.molar_densities, v.packing_fractions, v.residuals, v.classified_residuals,
        v.coordinates, v.phase_count, v.iterations, v.evaluations, v.hessian_calls, v.convergence,
        v.first_numerical_failure, v.last_rank, v.rank_records, v.requested_tolerance_met,
        v.topology_event, v.topology_phase, v.topology_pair, v.solver_settings, v.numerical_estimates,
        v.ipopt_diagnostics, v.recovered_ipopt_diagnostics, v.held_species, v.attempt);
}
template<class Record> auto fields(Record& v, const Prediction*) {
    return std::tie(v.solver_options, v.value, v.unit, v.status, v.message, v.residual, v.first_numerical_failure, v.refusal_convergence, v.refused_operation,
        v.saturation, v.saturation_loading, v.endpoint_loading, v.added_amount, v.cap_branch,
        v.stability, v.pressure_reference, v.stability_raw_gradient, v.analytical_osmotic_coefficient, v.analytical_osmotic_cause);
}
// A derived record cannot be bound as a whole; its size pins the scalar and vector members listed here.
template<class Record> auto fields(Record& v, const Parameters*) {
    static_assert(sizeof(Parameters) == sizeof(FixedParameters) + 2 * sizeof(double) + 18 * sizeof(std::vector<double>));
    using Base = std::conditional_t<std::is_const_v<Record>, const FixedParameters, FixedParameters>;
    auto& fixed = static_cast<Base&>(v);
    return std::tuple_cat(fields(fixed, &fixed), std::tie(v.ionic_region_relative_permittivity,
        v.born_c_dielectric, v.packing_diameter_angstrom, v.debye_huckel_diameter_angstrom, v.born_diameter_angstrom,
        v.ion_suppression_coefficient, v.segment_count, v.sigma_constant, v.dispersion_energy_over_k, v.k_ij,
        v.k_ij_reciprocal_temperature_slope, v.l_ij, v.association_energy_over_k, v.association_volume,
        v.dielectric_volume_m3_per_mol, v.dielectric_temperature_k, v.temperature_law_coefficient,
        v.cation_pair_mixing, v.cation_triple_mixing, v.pathway_weight));
}

// The same view names the initialization fields for both ends of a state-worker channel.
template<class Request, class Chart, class Weights>
auto state_worker_request(Request& request, Chart& measurement, Weights& weights) {
    return std::tie(request.parameters, request.thermochemistry, request.coordinates.coordinates, request.observations,
                    request.holds, request.uncertainty, request.controls.solver_options.values, measurement, weights);
}

// Whole values in one message, written or read in memory: trivially copyable bytes; a size, then the elements of
// a vector or string; a flag or alternative index, then the value; or every member of an aggregate above.
template<class T, template<class...> class Template> constexpr bool instance_of = false;
template<template<class...> class Template, class... T> constexpr bool instance_of<Template<T...>, Template> = true;

template<bool Writing>
struct Wire final {
    std::string& message;
    std::size_t at = 0;
    template<class... T> void operator()(T&... values) { (one(values), ...); }
    template<class T> void bytes(T* data, std::size_t size) {
        if constexpr (Writing) {
            if (size) message.append(reinterpret_cast<const char*>(data), size);
        } else {
            if (size > message.size() - at) throw std::runtime_error("fit worker message size");
            if (size) std::memcpy(data, message.data() + at, size);
            at += size;
        }
    }
    template<class T, std::size_t N> void one(const std::array<T, N>& values) { for (auto& value : values) one(value); }
    template<class T, std::size_t N> void one(std::array<T, N>& values) { for (auto& value : values) one(value); }
    template<class V> void one(V& value) {
        using T = std::remove_cv_t<V>;
        if constexpr (instance_of<T, std::vector> || std::is_same_v<T, std::string>) {
            auto size = value.size();
            one(size);
            using Element = typename T::value_type;
            if constexpr (!Writing) {
                const auto minimum = std::is_trivially_copyable_v<Element> ? sizeof(Element) : 1;
                if (size > (message.size() - at) / minimum) throw std::runtime_error("fit worker message size");
                value.resize(size);
            }
            if constexpr (std::is_trivially_copyable_v<Element>) bytes(value.data(), size * sizeof(Element));
            else for (auto& element : value) one(element);
        } else if constexpr (instance_of<T, std::optional> || instance_of<T, std::shared_ptr>) {
            bool present = static_cast<bool>(value);
            one(present);
            if constexpr (Writing) {
                if (present) one(*value);
            } else if (!present) value.reset();
            else if constexpr (instance_of<T, std::optional>) one(value.emplace());
            else {
                auto owned = std::make_shared<std::remove_const_t<typename T::element_type>>();
                one(*owned);
                value = std::move(owned);
            }
        } else if constexpr (instance_of<T, std::variant>) {
            auto index = value.index();
            one(index);
            if constexpr (!Writing) select(value, index, std::make_index_sequence<std::variant_size_v<T>>{});
            std::visit([&](auto& item) { one(item); }, value);
        } else if constexpr (instance_of<T, std::pair> || instance_of<T, std::tuple>) std::apply(*this, value);
        else if constexpr (instance_of<T, std::map>) {
            auto size = value.size();
            one(size);
            if constexpr (Writing) for (const auto& entry : value) one(entry);
            else {
                value.clear();
                while (size--) {
                    std::pair<typename T::key_type, typename T::mapped_type> entry;
                    one(entry);
                    value.insert(std::move(entry));
                }
            }
        } else if constexpr (std::is_same_v<T, core::Convergence>) {
            auto& [residual, criterion, floor, amplification, contraction, iterations, evaluations, stop, cause, rank, backward_error, limit] = value;
            (*this)(residual, floor, amplification, contraction, iterations, evaluations, stop, cause, rank, backward_error, limit);
            std::string name = criterion ? criterion->name : "";
            double target = criterion ? criterion->value : 0;
            (*this)(name, target);
            if constexpr (!Writing) {
                criterion.reset();
                for (const auto* entry : policy::ENTRIES) if (name == entry->name) {
                    auto owned = std::make_shared<policy::Tolerance>(*entry);
                    owned->value = target;
                    criterion = std::move(owned);
                    break;
                }
                if (!name.empty() && !criterion) throw std::runtime_error("fit worker criterion name");
            }
        } else if constexpr (std::is_same_v<T, ObservationEvaluation>) {
            RowLayout{}.visit([&](auto member, std::size_t) { one(value.*member); });
            (*this)(value.first_numerical_failure, value.first_numerical_failure_observation);
        } else if constexpr (std::is_same_v<T, policy::SolverOptions>) one(value.values);
        else if constexpr (std::is_trivially_copyable_v<T>) bytes(&value, sizeof(T));
        else std::apply(*this, fields(value, static_cast<const T*>(nullptr)));
    }
    template<class T, std::size_t... I> void select(T& value, std::size_t index, std::index_sequence<I...>) {
        if (!((index == I && (value.template emplace<I>(), true)) || ...))
            throw std::runtime_error("fit worker variant index");
    }
};
using Reader = Wire<false>;

// Bytes over a worker socket; a wait polls the fit's cancellation every 0.1 s.
#ifndef _WIN32
void transfer(int fd, char* at, std::size_t left, bool out) {
    while (left > 0) {
        pollfd ready{fd, static_cast<short>(out ? POLLOUT : POLLIN), 0};
        if (poll(&ready, 1, 100) <= 0) {
            if (interrupted()) throw FitInterrupted{};
            continue;
        }
        const auto moved = out ? send(fd, at, left, MSG_NOSIGNAL) : recv(fd, at, left, 0);
        if (moved < 0 && errno == EINTR) continue;
        if (moved <= 0) throw std::runtime_error("fit worker process unavailable");
        at += moved;
        left -= static_cast<std::size_t>(moved);
    }
}
#endif
// One message: its byte count, then the values.
template <class... T> void put(Channel fd, const T&... values) {
    std::string message(sizeof(std::size_t), '\0');
    Wire<true>{message}(values...);
    const std::size_t size = message.size() - sizeof(std::size_t);
    std::memcpy(message.data(), &size, sizeof size);
    transfer(fd, message.data(), message.size(), true);
}
std::string read_message(Channel fd) {
    std::size_t size = 0;
    transfer(fd, reinterpret_cast<char*>(&size), sizeof size, false);
    std::string message(size, '\0');
    transfer(fd, message.data(), size, false);
    return message;
}
template <class... T> void get(Channel fd, T&... values) {
    auto message = read_message(fd);
    Reader{message}(values...);
}

// Ipopt 3.11.9 drives MUMPS 5.6, whose Fortran modules and C I/O state are process-global (#380), so concurrent
// states run in worker processes. They start by exec, since fork alone is unsafe in a threaded host, and inherit
// only their own socket and pinned images after pre-exec descriptor closure. The fit kills and reaps them on every exit,
// an exception or cancellation included.
#ifndef _WIN32
struct Workers final {
    std::vector<int> sockets;
    std::vector<pid_t> processes;
    ~Workers() {
        for (const pid_t process : processes) kill(process, SIGKILL);
        for (const int fd : sockets) close(fd);
        for (const pid_t process : processes)
            while (waitpid(process, nullptr, 0) < 0 && errno == EINTR) {}
    }
    std::string exit_state() {
        const auto pid = processes.back();
        int status = 0;
        pid_t waited;
        do { waited = waitpid(pid, &status, WNOHANG); } while (waited < 0 && errno == EINTR);
        if (waited == 0) {
            kill(pid, SIGKILL);
            do { waited = waitpid(pid, &status, 0); } while (waited < 0 && errno == EINTR);
        }
        processes.pop_back();
        if (waited != pid) return "exit status unavailable";
        if (WIFEXITED(status)) return "exit " + std::to_string(WEXITSTATUS(status));
        return "signal " + std::to_string(WTERMSIG(status));
    }
    // One worker: its socket end as fd 0, the extension/native images as fd 3/4 and the standard streams. Its own
    // process group keeps terminal signals away: the fit, not its workers, answers an interrupt.
    void start() {
        processes.reserve(processes.size() + 1);
        sockets.reserve(sockets.size() + 1);
        std::vector<char*> command;
        for (auto& word : fit_host.worker) command.push_back(word.data());
        command.push_back(nullptr);
        char** arguments = command.data();
        int pair[2];
#ifdef __APPLE__
        if (socketpair(AF_UNIX, SOCK_STREAM, 0, pair) != 0) throw std::runtime_error("fit worker socket unavailable");
        sockets.push_back(pair[0]);
        const int on = 1;
        posix_spawn_file_actions_t actions;
        posix_spawnattr_t attributes;
        posix_spawn_file_actions_init(&actions);
        posix_spawnattr_init(&attributes);
        pid_t process = 0;
        const int error = fcntl(pair[0], F_SETFD, FD_CLOEXEC) || fcntl(pair[1], F_SETFD, FD_CLOEXEC)
            || setsockopt(pair[0], SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof on) || setsockopt(pair[1], SOL_SOCKET, SO_NOSIGPIPE, &on, sizeof on)
            || posix_spawn_file_actions_adddup2(&actions, pair[1], 0) || posix_spawn_file_actions_adddup2(&actions, extension_image, 3)
            || posix_spawn_file_actions_adddup2(&actions, native_image, 4) || posix_spawn_file_actions_addinherit_np(&actions, 1)
            || posix_spawn_file_actions_addinherit_np(&actions, 2) || posix_spawnattr_setflags(&attributes, POSIX_SPAWN_CLOEXEC_DEFAULT | POSIX_SPAWN_SETPGROUP)
            || posix_spawnattr_setpgroup(&attributes, 0) || posix_spawn(&process, arguments[0], &actions, &attributes, arguments, *_NSGetEnviron());
        posix_spawn_file_actions_destroy(&actions);
        posix_spawnattr_destroy(&attributes);
#else
        rlimit descriptors;
        if (getrlimit(RLIMIT_NOFILE, &descriptors) != 0) throw std::runtime_error("fit worker process unavailable");
        // linux-64: nr_open bounds descriptor allocation, even when the soft limit was lowered.
        rlim_t nr_open = std::numeric_limits<int>::max();
        std::ifstream("/proc/sys/fs/nr_open") >> nr_open;
        const rlim_t descriptor_limit = std::min(descriptors.rlim_max, nr_open);
        if (socketpair(AF_UNIX, SOCK_STREAM | SOCK_CLOEXEC, 0, pair) != 0) throw std::runtime_error("fit worker socket unavailable");
        sockets.push_back(pair[0]);
        pid_t process = 0;
        const int error = (process = fork()) < 0;
        if (process == 0) {
            if (setpgid(0, 0) != 0) _exit(127);
            const int sources[] = {fcntl(pair[1], F_DUPFD_CLOEXEC, 5), fcntl(extension_image, F_DUPFD_CLOEXEC, 5), fcntl(native_image, F_DUPFD_CLOEXEC, 5)};
            const int targets[] = {0, 3, 4};
            for (int i = 0; i < 3; ++i)
                if (sources[i] < 0 || dup2(sources[i], targets[i]) < 0 || fcntl(targets[i], F_SETFD, 0) < 0) _exit(127);
            if (syscall(SYS_close_range, 5, ~0U, 0) != 0) {
                const int directory = static_cast<int>(syscall(SYS_open, "/proc/self/fd", O_RDONLY | O_DIRECTORY | O_CLOEXEC));
                if (directory >= 0) {
                    char buffer[4096];
                    long bytes;
                    while ((bytes = syscall(SYS_getdents64, directory, buffer, sizeof buffer)) > 0) {
                        for (long at = 0; at < bytes;) {
                            // linux_dirent64 has d_reclen at byte 16 and d_name at byte 19 on linux-64.
                            unsigned short length;
                            std::memcpy(&length, buffer + at + 16, sizeof length);
                            int fd = 0;
                            for (const char* digit = buffer + at + 19; *digit >= '0' && *digit <= '9'; ++digit) fd = 10 * fd + *digit - '0';
                            if (fd >= 5 && fd != directory && close(fd) != 0) _exit(127);
                            at += length;
                        }
                    }
                    if (bytes < 0 || close(directory) != 0) _exit(127);
                } else for (rlim_t fd = 5; fd < descriptor_limit; ++fd)
                    if (close(static_cast<int>(fd)) != 0 && errno != EBADF) _exit(127);
            }
            execve(arguments[0], arguments, environ);
            _exit(127);
        }
#endif
        close(pair[1]);
        if (error != 0) throw std::runtime_error("fit worker process unavailable");
        processes.push_back(process);
    }
};
unsigned processors() { return std::max(1u, std::thread::hardware_concurrency()); }
unsigned long process_id() { return static_cast<unsigned long>(getpid()); }
bool reply_ready(Channel fd) {
    pollfd ready{fd, POLLIN, 0};
    return poll(&ready, 1, 0) > 0;
}
#endif
