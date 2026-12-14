#pragma once
#include "equilibrium/continuation.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "surface/parameter_builder.hpp"
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <limits>
#include <set>
#include <type_traits>

namespace epcsaft::equilibrium {
inline constexpr int asl_record_vector_limit = 64;
inline constexpr std::size_t asl_record_atom_limit = 4096;
inline constexpr std::size_t asl_record_byte_limit = 4 * 1024 * 1024;

// Explicit caller coordinates; no chemical identity selects a feed map or phase.
struct AslFeedMap {
    std::vector<double> offset, anchor;
    std::vector<std::vector<double>> matrix;
    std::size_t identity_component = 0;
    double minimum_gap = 0.0;
    bool warm_start = false, candidate_solids = false;
    std::vector<double> amounts(const std::vector<double>& q, bool direction = false) const {
        auto result = direction ? std::vector<double>(offset.size(), 0.0) : offset;
        for (std::size_t i = 0; i < result.size(); ++i)
            for (std::size_t j = 0; j < q.size(); ++j) result[i] += matrix[i][j] * q[j];
        return result;
    }
    void validate(const EquilibriumProblem& problem, const Parameters& parameters) const {
        const auto n = parameters.component_count();
        auto require = [](bool ok, const char* condition) {
            if (!ok) throw std::invalid_argument(std::string("invalid ASL affine feed/phase contract: ") + condition);
        };
        require(n > 0 && n <= asl_record_vector_limit && !anchor.empty() && anchor.size() <= asl_record_vector_limit,
                "1 to 64 components and 1 to 64 anchor controls");
        require(offset.size() == n && matrix.size() == n && problem.feed.values.size() == n, "feed offset, matrix and amounts have one row per component");
        require(!problem.temperature.free && !problem.pressure.free && problem.feed.kind == FeedKind::Amounts, "fixed T and P with an absolute amount feed");
        // Two fluid phases with an identity gap, or one liquid beside declared-present (Free) solids with neither.
        const bool pair = problem.phases.size() == 2;
        require(pair ? identity_component < n && std::isfinite(minimum_gap) && minimum_gap > 0.0
                     : problem.phases.size() == 1 && !problem.solids.empty() && !identity_component && minimum_gap == 0.0,
                "two phases with an identity component and a positive gap, or one phase beside solids with neither");
        if (candidate_solids) {
            require(!problem.solids.empty() && problem.solids.size() <= asl_record_vector_limit, "1 to 64 candidate solids");
            require(!warm_start, "candidate solids require a cold solve");
            require(!pair || problem.phases[0].kind != problem.phases[1].kind, "candidate pair requires liquid and vapor");
            std::set<std::string> names;
            for (const auto& s : problem.solids)
                require(!s.name.empty() && names.insert(s.name).second, "distinct nonempty candidate names");
        }
        if (warm_start)
            require(pair && problem.phases[0].kind == PhaseKind::Liquid && problem.phases[1].kind == PhaseKind::Liquid
                    && !problem.reactions.empty() && problem.solids.empty(), "warm start requires reactive liquid-liquid equilibrium without solids");
        for (const auto& solid : problem.solids) require(solid.amount.kind == AmountKind::Free, "every solid amount free");
        require(problem.topology_declared, "declared topology");
        // At least one liquid; a vapor's declared support holds only zero-charge components.
        require(problem.phases[0].kind == PhaseKind::Liquid || (pair && problem.phases[1].kind == PhaseKind::Liquid), "at least one liquid phase");
        for (const auto& p : problem.phases) {
            require(p.is_free() && p.support_declared && !p.support.empty(), "every phase amount free with a declared nonempty support");
            for (auto i : p.support)
                require(i < n && (p.kind == PhaseKind::Liquid || (parameters.charge_number.empty() ? 0 : parameters.charge_number[i]) == 0),
                        "support indices within the components and only zero-charge components in a vapor");
        }
        for (double q : anchor) require(std::isfinite(q) && q >= 0.0, "finite nonnegative anchor controls");
        std::vector<double> charge(anchor.size() + 1, 0.0), norm(charge.size(), 0.0);
        for (std::size_t i = 0; i < n; ++i) {
            require(std::isfinite(offset[i]) && offset[i] >= 0.0 && matrix[i].size() == anchor.size(),
                    "finite nonnegative feed offset and one matrix column per anchor control");
            for (std::size_t j = 0; j <= anchor.size(); ++j) {
                const double v = j == anchor.size() ? offset[i] : matrix[i][j];
                require(std::isfinite(v), "finite feed matrix");
                const double z = parameters.charge_number.empty() ? 0 : parameters.charge_number[i];
                charge[j] += z * v; norm[j] += std::abs(z * v);
            }
        }
        // Dot-product roundoff only; this does not relax equilibrium or charge tolerances.
        const double roundoff = std::numeric_limits<double>::epsilon() * (n + anchor.size() + 1);
        for (std::size_t j = 0; j < charge.size(); ++j)
            require(std::abs(charge[j]) <= roundoff * norm[j], "electroneutral feed offset and matrix columns");
        const auto feed = amounts(anchor);
        for (std::size_t i = 0; i < n; ++i)
            require(std::isfinite(feed[i]) && feed[i] >= 0.0 && std::isfinite(problem.feed.values[i])
                    && std::abs(feed[i] - problem.feed.values[i]) <= roundoff * std::max(1.0, feed[i]),
                    "feed amounts equal to the map at the anchor controls");
    }
};

inline std::string canonical_hexfloat(double value) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == sizeof(std::uint64_t));
    if (!std::isfinite(value)) throw std::invalid_argument("nonfinite ASL record value");
    std::uint64_t bits = 0;
    std::memcpy(&bits, &value, sizeof(bits));
    const bool negative = (bits >> 63) != 0;
    const auto biased = static_cast<int>((bits >> 52) & 0x7ffu);
    const std::uint64_t fraction = bits & ((std::uint64_t{1} << 52) - 1);
    std::string out = negative ? "-0x" : "0x";
    if (biased == 0 && fraction == 0) return out + "0p+0";
    out.push_back(biased == 0 ? '0' : '1');
    if (fraction != 0) {
        out.push_back('.');
        static constexpr char digits[] = "0123456789abcdef";
        for (int shift = 48; shift >= 0; shift -= 4)
            out.push_back(digits[(fraction >> shift) & 0xfu]);
        while (out.back() == '0') out.pop_back();
    }
    const int exponent = biased == 0 ? -1022 : biased - 1023;
    out.push_back('p');
    if (exponent >= 0) out.push_back('+');
    out += std::to_string(exponent);
    return out;
}

// The writing archive; the adapter's RecordReader is the reading one. Both offer tag, text, number, whole and count.
class AslRecordWriter {
    std::string text_;
    void put(const std::string& value) {
        if (value.size() > asl_record_atom_limit || value.find('\0') != std::string::npos) throw std::invalid_argument("invalid ASL record atom");
        text_ += std::to_string(value.size()) + ":" + value + ",";
    }
public:
    void tag(const char* name) { put(name); }
    void text(const std::string& value) { put(value); }
    void number(double value) { put(canonical_hexfloat(value)); }
    template<class T> void whole(T value, std::size_t = 0) {
        if constexpr (std::is_enum_v<T>) put(std::to_string(static_cast<std::size_t>(value)));
        else put(std::to_string(value));
    }
    void count(std::size_t n, std::size_t maximum) {
        if (n > maximum) throw std::invalid_argument("ASL record vector exceeds " + std::to_string(maximum));
        whole(n);
    }
    bool present(const char* name, bool present) { if (present) put(name); return present; }  // an optional named block
    std::string finish() const {
        if (text_.size() > asl_record_byte_limit) throw std::invalid_argument("ASL record exceeds 4 MiB");
        return text_;
    }
};

// Schema helpers traverse the same fields in both archives, in their wire order.
template <class A, class V, class Each> void list(A& a, V& values, Each each, std::size_t maximum = asl_record_vector_limit) {
    std::size_t n = values.size();
    a.count(n, maximum);
    if constexpr (std::is_same_v<V, std::vector<typename V::value_type>>) values.resize(n);
    else if (n != values.size()) throw std::invalid_argument("invalid ASL interval");  // a fixed coefficient array
    for (auto& value : values) each(value);
}
template <class A, class T, class Each> void optional(A& a, std::optional<T>& value, Each each) {  // a list of 0 or 1
    std::size_t n = value.has_value();
    a.count(n, 1);
    if (n && !value) value.emplace();
    if (value) each(*value);
}
template <class A> auto numbers(A& a) { return [&a](double& value) { a.number(value); }; }
template <class A> auto wholes(A& a, std::size_t maximum = 64) { return [&a, maximum](auto& value) { a.whole(value, maximum); }; }

template <class A, class T> void atom(A& archive, T& value) {
    if constexpr (std::is_same_v<T, double>) archive.number(value);
    else if constexpr (std::is_same_v<T, std::string>) archive.text(value);
    else if constexpr (std::is_same_v<T, bool>) archive.whole(value, 1);
    else archive.whole(value);
}

template <class A, class... T> void atoms(A& archive, T&... values) { (atom(archive, values), ...); }

template <class A, class... T> void field(A& archive, const char* name, T&... values) {
    archive.tag(name);
    atoms(archive, values...);
}

template <class A, class V, class Each>
void field_list(A& archive, const char* name, V& values, Each each, std::size_t maximum = asl_record_vector_limit) {
    archive.tag(name);
    list(archive, values, each, maximum);
}

template <class A> void expect(A& archive, const char* expected, const char* message) {
    std::string value = expected;
    archive.text(value);
    if (value != expected) throw std::invalid_argument(message);
}

template <class A> void document(A& a, ParameterDocument& d) {
    field_list(a, "component_ids", d.component_ids, [&a](auto& id) { a.text(id); });
    field_list(a, "site_component", d.site_component, wholes(a));
    field_list(a, "site_multiplicity", d.site_multiplicity, wholes(a));
    for (auto [name, choice] : {std::pair{"base_choice", &d.base_choice}, {"association_choice", &d.association_choice},
         {"electrolyte_choice", &d.electrolyte_choice}, {"ionic_dispersion_choice", &d.ionic_dispersion_choice},
         {"permittivity_choice", &d.permittivity_choice}, {"polar_choice", &d.polar_choice}})
        field(a, name, *choice);
    if (a.present("dipole_chain_policy", d.dipole_chain_policy.has_value())) {
        auto& policy = d.dipole_chain_policy ? *d.dipole_chain_policy : d.dipole_chain_policy.emplace();
        a.text(policy);
    }
    if (a.present("association_volume_scale", d.association_volume_scale.has_value())) {
        auto& scale = d.association_volume_scale ? *d.association_volume_scale : d.association_volume_scale.emplace();
        a.text(scale);
    }
    // Bound parameter-list allocation and parsing work for serialized records.
    if (d.entries.size() > 4096) throw std::invalid_argument("ASL record exceeds 4096 parameters");
    field_list(a, "parameter_entries", d.entries, [&a](ParameterEntry& e) {
        atoms(a, e.identity, e.field);
        list(a, e.index, wholes(a));
        atoms(a, e.magnitude, e.unit);
    }, 4096);
}

// The slot assignment of CoordinateSet::apply, in model.active_parameters() order.
inline auto model_at(const HelmholtzModel& model, const std::vector<double>& theta) {
    auto parameters = model.parameters();
    const auto& active = model.active_parameters();
    if (theta.size() != active.size()) throw std::invalid_argument("active parameter dimension mismatch");
    for (std::size_t k = 0; k < theta.size(); ++k)
        for (auto i : active[k].indices) detail::family_values(parameters, active[k].family).first[i] = theta[k];
    return std::make_unique<HelmholtzModel>(std::move(parameters), active, model.thermochemistry(), model.solver_options());
}

// The active parameters in model order; their values are the document's.
template <class A> void active_parameters(A& a, std::vector<ActiveParameter>& active) {
    field_list(a, "active_parameters", active, [&a](ActiveParameter& p) {
        a.whole(p.family, epcsaft::detail::PARAMETER_FAMILY_COUNT - 1); list(a, p.indices, wholes(a, SIZE_MAX));
    });
}

// Each value through SolverOptions::value, so an unset option travels as its default.
template <class A> void solver_values(A& a, policy::SolverOptions& options) {
    a.tag("solver_options");
    for (std::size_t i = 0; i < options.values.size(); ++i) { double v = options.value(i); a.number(v); options.values[i] = v; }
}

// ln K(T) law coefficients and interval in record order; standard_state_id follows them.
// One reaction record: name, nu, its target, then the reference flag, P0 (empty: system pressure) and the
// ReferenceSourceBasis index.
template <class A> void reaction(A& a, ReactionSpec& r) {
    if (std::is_same_v<A, AslRecordWriter> && r.equilibrium_constant.has_value() + r.affinity_j_per_mol.has_value() + r.correlation.has_value() != 1)
        throw std::invalid_argument("ASL requires exactly one reaction target: K, affinity or correlation");
    a.text(r.name); list(a, r.stoichiometry, numbers(a));
    std::string target = r.correlation ? "correlation" : r.equilibrium_constant ? "K" : "affinity";
    a.text(target);
    if (target == "correlation") {
        auto& c = r.correlation ? *r.correlation : r.correlation.emplace();
        atoms(a, c.a, c.b, c.c, c.d, c.reference_temperature, c.temperature_min, c.temperature_max, c.e, c.f,
              c.standard_state_id);
    } else if (target == "K" || target == "affinity") {
        auto& value = target == "K" ? r.equilibrium_constant : r.affinity_j_per_mol;
        a.number(value ? *value : value.emplace());
    } else throw std::invalid_argument("unsupported reaction target");
    optional(a, r.reference, [&a](ReactionReference& reference) {
        optional(a, reference.reference_pressure_pa, numbers(a)); a.whole(reference.source_basis, 1);
    });
}

// Neutral-reference flag; then solvent index (empty: none), solute molality ratios, m0 and SpeciesReference indices.
template <class A> void source_reference(A& a, std::optional<NeutralReferenceDeclaration>& s) {
    a.tag("source_reference");
    optional(a, s, [&a](NeutralReferenceDeclaration& d) {
        optional(a, d.solvent_index, wholes(a)); list(a, d.solute_molality_ratios, numbers(a));
        a.number(d.standard_molality_mol_per_kg);
        list(a, d.species_reference, wholes(a, 2));
    });
}

// Thermochemistry interval forms, in IdealCorrelation variant order; each holds its coefficients, then its anchors.
inline const std::array ideal_tags = {"polynomial", "shomate", "nasa7", "nasa9", "dippr107",
                                      "planck-einstein", "wilhoit-rmg"};
using IdealForm = decltype(IdealCorrelation::form);
static_assert(ideal_tags.size() == std::variant_size_v<IdealForm>);
inline const std::array<IdealForm, ideal_tags.size()> ideal_forms = {
    IdealPolynomial{}, IdealShomate{}, IdealNASA7{}, IdealNASA9{}, IdealDIPPR107{}, IdealOscillatorSum{}, IdealScaledPolynomial{}};
template <class C> std::vector<double*> ideal_anchors(C& c) {
    if constexpr (std::is_same_v<C, IdealShomate>) return {&c.formation_enthalpy};
    if constexpr (ideal_has_anchor<C>) return {&c.reference_temperature, &c.reference_enthalpy, &c.reference_entropy};
    return {};
}
template <class A> void ideal_intervals(A& a, std::vector<IdealInterval>& intervals) {
    list(a, intervals, [&a](IdealInterval& item) {
        atoms(a, item.lower, item.upper, item.lower_inclusive, item.upper_inclusive, item.correlation.source_pressure);
        // NOLINTNEXTLINE(performance-unnecessary-copy-initialization): the reader overwrites tag.
        std::string tag = ideal_tags[item.correlation.form.index()];
        a.text(tag);
        const auto form = std::find(ideal_tags.begin(), ideal_tags.end(), tag);
        if (form == ideal_tags.end()) throw std::invalid_argument("unknown ASL thermochemistry form " + tag);
        if constexpr (!std::is_same_v<A, AslRecordWriter>) item.correlation.form = ideal_forms[form - ideal_tags.begin()];
        std::visit([&a](auto& c) {
            list(a, c.coefficients, numbers(a));
            const auto anchors = ideal_anchors(c);
            std::size_t n = anchors.size();
            a.whole(n);
            if (n != anchors.size()) throw std::invalid_argument("invalid ASL interval");
            for (double* value : anchors) a.number(*value);
        }, item.correlation.form);
    });
}
// The presence flag, then the standard pressure and each component's intervals.
template <class A> void thermochemistry(A& a, std::optional<ThermochemistryRecord>& t) {
    optional(a, t, [&a](ThermochemistryRecord& record) {
        field(a, "standard_pressure", record.standard_pressure);
        field_list(a, "component_intervals", record.component_intervals, [&a](auto& intervals) { ideal_intervals(a, intervals); });
        if (a.present("formation_references", !record.formation_references.empty()))
            list(a, record.formation_references, [&a](auto& reference) {
                optional(a, reference, [&a](FormationReference& v) {
                    constexpr auto maximum_basis = static_cast<std::size_t>(CaloricBasis::NonFormation);
                    a.whole(v.enthalpy_basis, maximum_basis);
                    a.whole(v.entropy_basis, maximum_basis);
                    atoms(a, v.reference_state, v.reference_temperature);
                    optional(a, v.enthalpy_offset, numbers(a));
                    optional(a, v.entropy_offset, numbers(a));
                });
            });
    });
}

// The solid block after its "solids" field: the count, the neutral reference where `reference` is given (the property
// record), then each solid's ln K(T) law and V_s, each solid declared present (Free). Every solid has a T column, so an
// isothermal K is declared as a constant law on its interval.
template <class A> void solid_rows(A& a, std::vector<SolidSpec>& solids, std::optional<NeutralReferenceDeclaration>* reference = nullptr) {
    std::size_t n = solids.size();
    a.whole(n);
    if (reference && n > 0) {
        if (std::is_same_v<A, AslRecordWriter> && !*reference) throw std::invalid_argument("ASL solid rows require a neutral reference");
        source_reference(a, *reference);
    }
    solids.resize(n);
    for (auto& solid : solids) {
        auto r = solid_law(solid);
        if (std::is_same_v<A, AslRecordWriter> && !r.correlation) throw std::invalid_argument("ASL solid rows require a ln K(T) law");
        reaction(a, r);
        if (!r.correlation) throw std::invalid_argument("ASL solid rows require a ln K(T) law");
        if constexpr (!std::is_same_v<A, AslRecordWriter>)
            solid = {r.name, r.stoichiometry, r.equilibrium_constant, r.correlation, r.reference, 0.0, {}};
        if (a.present("pressure_bounds", solid.pressure_min_pa || solid.pressure_max_pa)) {
            optional(a, solid.pressure_min_pa, numbers(a));
            optional(a, solid.pressure_max_pa, numbers(a));
        }
        a.number(solid.molar_volume_m3_per_mol);
        if (!reference) ideal_intervals(a, solid.calorics);
    }
}

struct AslModelRecord {
    ParameterDocument document;
    std::vector<ActiveParameter> active;
    std::optional<ThermochemistryRecord> calorics;

    template <class A> void visit_tail(A& a, policy::SolverOptions& options) {
        solver_values(a, options);
        active_parameters(a, active);
        thermochemistry(a, calorics);
    }

    std::unique_ptr<HelmholtzModel> make_model(const policy::SolverOptions& options) {
        return std::make_unique<HelmholtzModel>(build_parameters(document), std::move(active), std::move(calorics), options);
    }
};

template <class A> void visit(A& a, AslModelRecord& model, EquilibriumProblem& p, ContinuationOptions& options, AslFeedMap& map) {
    map.candidate_solids = a.present("epcsaft.asl.equilibrium.v10", map.candidate_solids);
    if (!map.candidate_solids) a.tag("epcsaft.asl.equilibrium.v9");
    document(a, model.document);
    field(a, "temperature", p.temperature.value);
    field(a, "pressure", p.pressure.value);
    a.tag("feed_kind");
    expect(a, "amounts", "equilibrium callback requires absolute amounts");
    field_list(a, "feed_amounts", p.feed.values, numbers(a));
    field_list(a, "phases", p.phases, [&a](PhaseSpec& phase) {
        a.text(phase.name);
        std::string kind = phase.kind == PhaseKind::Liquid ? "liquid" : "vapor";
        a.text(kind);
        if (kind != "liquid" && kind != "vapor") throw std::invalid_argument("equilibrium callback requires liquid or vapor phases");
        phase.kind = kind == "liquid" ? PhaseKind::Liquid : PhaseKind::Vapor;
        list(a, phase.support, wholes(a)); a.whole(phase.support_declared, 1);
        expect(a, "free", "equilibrium callback requires free phase amounts");
        a.number(phase.amount.fraction); list(a, phase.composition_guess, numbers(a));
        optional(a, phase.packing_guess, numbers(a));
    });
    field_list(a, "reactions", p.reactions, [&a](auto& r) { reaction(a, r); });
    field_list(a, "standard_gibbs_j_per_mol", p.standard_gibbs_j_per_mol, numbers(a));
    source_reference(a, p.source_reference);
    if (a.present("solids", !p.solids.empty())) solid_rows(a, p.solids);  // a record without solids keeps its layout
    field(a, "topology_declared", p.topology_declared);
    model.visit_tail(a, p.solver_options);
    field(a, "continuation_options", options.initial_step, options.minimum_step);
    a.whole(options.max_steps, SIZE_MAX); a.whole(options.max_retries_per_step, SIZE_MAX);  // continue_equilibrium validates both
    map.warm_start = a.present("warm_start", map.warm_start);
    field_list(a, "feed_offset", map.offset, numbers(a));
    field_list(a, "feed_matrix", map.matrix, [&a](auto& row) { list(a, row, numbers(a)); });
    field_list(a, "anchor_controls", map.anchor, numbers(a));
    field(a, "phase_identity", map.identity_component, map.minimum_gap);
}

// Output selectors only. The first active input is always q[2 + C], independent of the declared rows.
struct AslPropertyRows {
    AslPropertyRows(std::size_t components, std::size_t solids)
        : first_solid(first_ln_fugacity_coefficient + components), osmotic_pressure(first_solid + solids) {}
    static constexpr std::size_t density = 0, molar_enthalpy = 1, first_ln_fugacity_coefficient = 2;
    const std::size_t first_solid, osmotic_pressure;
    const std::size_t osmotic_pressure_constant_volume = osmotic_pressure + 1;
    const std::size_t ln_solvent_activity = osmotic_pressure + 2;
    const std::size_t compressibility_factor = osmotic_pressure + 3;
    const std::size_t speed_of_sound = osmotic_pressure + 4;
    const std::size_t isothermal_compressibility = osmotic_pressure + 5;
    const std::size_t isobaric_expansivity = osmotic_pressure + 6;
    const std::size_t joule_thomson_coefficient = osmotic_pressure + 7;
};

inline std::optional<std::size_t> asl_solvent_index(const ParameterDocument& document, const Parameters& parameters,
                                                   const std::optional<std::string>& solvent) {
    if (!solvent) return std::nullopt;
    const auto& ids = document.component_ids;
    const auto it = std::find(ids.begin(), ids.end(), *solvent);
    if (solvent->empty() || it == ids.end() || std::find(it + 1, ids.end(), *solvent) != ids.end())
        throw std::invalid_argument("ASL solvent must name exactly one component ID");
    const std::size_t index = it - ids.begin();
    if (parameters.charge_number.at(index) != 0) throw std::invalid_argument("ASL solvent must be neutral");
    return index;
}

// The property solvent is independent of the source-basis reference carried by solid rows.
template <class A> void visit(A& a, AslModelRecord& model, bool& require_phase_identity, policy::SolverOptions& options,
    std::vector<SolidSpec>& solids, std::optional<NeutralReferenceDeclaration>& reference, std::optional<std::string>& solvent) {
    field(a, "epcsaft.asl.property.v5", require_phase_identity);
    document(a, model.document);
    model.visit_tail(a, options);
    if (a.present("solvent", solvent.has_value())) a.text(solvent ? *solvent : solvent.emplace());
    a.tag("solids");
    solid_rows(a, solids, &reference);
}

inline std::string asl_record(ParameterDocument d, std::vector<ActiveParameter> active, std::optional<ThermochemistryRecord> t,
    EquilibriumProblem p, ContinuationOptions options, AslFeedMap map, const policy::SolverOptions& solver_options) {
    p.solver_options = p.solver_options.resolved(solver_options);
    AslRecordWriter w;
    AslModelRecord model{std::move(d), std::move(active), std::move(t)};
    visit(w, model, p, options, map);
    return w.finish();
}

inline std::string asl_property_record(ParameterDocument d, const HelmholtzModel& source, bool require_phase_identity,
    std::vector<SolidSpec> solids, std::optional<NeutralReferenceDeclaration> reference, std::optional<std::string> solvent) {
    core::Scope scope("asl_property_record");
    asl_solvent_index(d, source.parameters(), solvent);
    AslRecordWriter w;
    AslModelRecord model{std::move(d), source.active_parameters(), source.thermochemistry()};
    auto solver_options = source.solver_options();
    visit(w, model, require_phase_identity, solver_options, solids, reference, solvent);
    return w.finish();
}

struct AslIonicReference {
    std::vector<double> solvent_fractions;
    std::array<std::size_t, 2> ions{};
    std::array<int, 2> stoichiometry{};
};

template <class A> void visit(A& a, AslModelRecord& model, policy::SolverOptions& options, AslIonicReference& reference) {
    a.tag("epcsaft.asl.ionic_reference.v1");
    document(a, model.document);
    model.visit_tail(a, options);
    field_list(a, "solvent_fractions", reference.solvent_fractions, numbers(a));
    field_list(a, "ions", reference.ions, wholes(a));
    field_list(a, "stoichiometry", reference.stoichiometry, wholes(a, std::numeric_limits<int>::max()));
}
}  // namespace epcsaft::equilibrium
