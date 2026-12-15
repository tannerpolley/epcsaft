#include "surface/parameter_builder.hpp"
#include "core/decimal_parse.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "properties/parameter_families.hpp"
#include "properties/helmholtz_model.hpp"

#include <algorithm>
#include <charconv>
#include <climits>
#include <cmath>
#include <cstring>
#include <limits>
#include <map>
#include <numeric>
#include <set>

namespace epcsaft {
namespace {
using P = Parameters;
using F = detail::ParameterFamily;
constexpr F fixed = F(detail::PARAMETER_FAMILY_COUNT);
using Entry = ParameterEntry;
using Index = std::vector<std::size_t>;
using Law = TemperatureLaw;
// Rule corrections own law coefficients without overriding an explicit energy or volume slot.
constexpr int volume_correction_target = static_cast<int>(Law::AssociationVolume) + 1;
constexpr int energy_correction_target = volume_correction_target + 1;
constexpr int mixing_slope_target = energy_correction_target + 1;
constexpr auto mixing_slope_unit = "kilogram ** 0.5 / mole ** 0.5";
using Entries = std::map<std::string, std::map<Index, const Entry *>>;
using Owners = std::array<std::map<std::size_t, int>, energy_correction_target + 1>;
using D = std::vector<double> P::*;
using I = std::vector<int> P::*;
// Fitted fields take their native member from the same family table as active coordinates.
struct Storage {
    D values{};
    I integers{};
    double P::*scalar{};
    F family = fixed;
    Storage() = default;
    Storage(D v) : values(v) {}
    Storage(I v) : integers(v) {}
    Storage(double P::*v) : scalar(v) {}
    Storage(F f)
        : values(detail::family_storage<P>(f).values), scalar(detail::family_storage<P>(f).scalar), family(f) {}
};
struct Layout {
    Index bounds;
    std::size_t size = 0, width = 0;
};
enum Value { Any, Nonnegative, Positive, Flag, One };
struct Use {
    int required = 0, allowed = 7;
    Value range = Any;
};
struct Field {
    const char *name;
    const Layout &layout;
    const char *unit;
    Storage target{};
    Use use{};
    int law = -1;
};

[[noreturn]] void reject(const std::string &message) {
    throw std::invalid_argument(message);
}
const std::string &id(const Entry &e) {
    return e.identity.empty() ? e.field : e.identity;
}

double factor(const Entry &e, const std::string &unit) {
    if (unit == "molar mass") {
        if (e.unit == "gram / mole") return 1e-3;
        if (e.unit == "kilogram / mole" || e.unit == "kg / mol") return 1;
    } else if (e.unit == unit)
        return unit == "liter / mole" ? 1e-3 : 1;
    reject("unit " + e.unit + " for " + id(e) + ": expected " + unit);
}
std::string kelvin(int power) {
    if (!power) return "dimensionless";
    return std::string(power < 0 ? "1 / kelvin" : "kelvin") +
           (std::abs(power) == 1 ? "" : " ** " + std::to_string(std::abs(power)));
}
template <class T>
core::Declared<T> choice(const std::string &key, const char *kind, const std::map<std::string, T> &forms,
                         const char *absent = "none") {
    if (key == absent) return {};
    const auto it = forms.find(key);
    if (it == forms.end()) reject("unknown " + std::string(kind) + " choice " + key);
    return it->second;
}
void resolve_association(P &p, const std::vector<std::string> &names, const std::vector<const Entry *> &rules,
                         Owners &owners, Entries &rows) {
    auto &active_edges = p.association_active;
    const auto s = p.site_count();
    using Rule = AssociationRuleKind;
    static const std::map<std::string, Rule> registry{{"arithmetic-energy-geometric-volume", Rule::ArithmeticGeometric},
                                                     {"wolbach-sandler", Rule::WolbachSandler},
                                                     {"geometric-mean-strength", Rule::GeometricMeanStrength},
                                                     {"induced-association", Rule::Induced}};
    const auto& roles = rows["association_site_role"];
    const auto valid_roles = [&](std::size_t a, std::size_t b) {
        const auto role = [&](std::size_t site) {
            const auto it = roles.find({site});
            return it == roles.end() ? std::nullopt : std::optional(it->second->magnitude);
        };
        const auto first = role(a), second = role(b);
        return first != 0.0 && second != 0.0 && (!first || !second || *first != *second);
    };
    const auto self_edge = [&](int slot, const Entry& e) {
        const auto a = slot / s, b = slot % s;
        if (a == b || p.site_component[a] != p.site_component[b] || !active_edges[slot] || !valid_roles(a, b))
            reject("combining rule needs an active donor-acceptor self edge: " + id(e));
    };
    const auto contains = [s](int slot, std::size_t site) { return slot / s == site || slot % s == site; };
    const auto law = [&](Law target, int slot) { return owners[int(target)].count(slot); };
    const auto consume = [&](int target, int slot) {
        const auto correction = owners[target].extract(slot);
        return correction.empty() ? -1 : correction.mapped();
    };
    for (const auto *rule : rules) {
        const auto &e = *rule;
        const auto &x = e.index;
        const auto found = registry.find(e.identity);
        if (found == registry.end()) reject("unknown association rule " + id(e));
        const auto kind = found->second;
        const bool wolbach = kind == Rule::WolbachSandler, geometric = kind == Rule::GeometricMeanStrength,
                   induced = kind == Rule::Induced;
        if (wolbach && p.association_volume_scale == AssociationVolumeScale::DiameterCubed)
            reject("association_volume_scale diameter-cubed is incompatible with wolbach-sandler");
        const auto edge = [&](int a, int b) {
            return int(x[a] * s + x[b]);
        };
        const int out = edge(0, 1), rev = edge(1, 0), a = std::min(edge(2, 3), edge(3, 2)),
                  b = std::min(edge(4, 5), edge(5, 4));
        if (p.site_component[x[0]] == p.site_component[x[1]] || !valid_roles(x[0], x[1]))
            reject("combining rule needs unlike donor-acceptor endpoints: " + id(e));
        self_edge(a, e);
        self_edge(b, e);
        if (induced) {
            if (contains(a, x[0]) == contains(a, x[1])) reject("induced association needs the partner self edge");
            const auto site = contains(a, x[0]) ? x[1] : x[0];
            for (std::size_t other = 0; other < s; ++other)
                if (p.site_component[other] == p.site_component[site] && active_edges[site * s + other])
                    reject("induced association site already has a self edge");
        } else if (!((contains(a, x[0]) && contains(b, x[1])) || (contains(a, x[1]) && contains(b, x[0])))) {
            reject("combining rule self edges must contain the output sites: " + id(e));
        }
        if (active_edges[out]) reject("duplicate " + id(e));
        const auto volume = consume(volume_correction_target, std::min(out, rev)),
                   energy = consume(energy_correction_target, std::min(out, rev));
        if (geometric) {
            if (energy >= 0 || volume >= 0) reject("corrections are incompatible with geometric-mean-strength");
            const auto positive = [](double value) { return std::isfinite(value) && value > 0.0; };
            for (const int self : {a, b})
                if ((!law(Law::AssociationEnergyOverK, self) && !positive(p.association_energy_over_k[self])) ||
                    (!law(Law::AssociationVolume, self) && !positive(p.association_volume[self])))
                    reject("geometric-mean-strength requires strictly positive self energy and volume");
        }
        active_edges[out] = active_edges[rev] = geometric ? ASSOCIATION_GEOMETRIC_MEAN_EDGE
                                                         : wolbach || induced ? 2 : 1;
        p.association_thermal_rule.push_back({kind, out, rev, a, induced ? -1 : b, volume, energy, induced ? b : -1});
    }
    if (!owners[volume_correction_target].empty()) reject("unconsumed association_volume_correction");
    if (!owners[energy_correction_target].empty()) reject("unconsumed association_energy_correction");
    if ((!p.pathway_weight.empty() || !p.site_pathway.empty() || !owners[int(Law::KijComplement)].empty()) &&
        (p.site_pathway.empty() || rows["pathway_weight"].size() != 3 || p.pathway_loading[0] < 0))
        reject("incomplete or unconsumed pathway_weight declaration");
    const auto &lij_laws = owners[int(Law::Lij)];
    const auto nonzero_lij = [&](std::size_t i, std::size_t j) {
        const auto n = names.size();
        if (p.l_ij[i * n + j] != 0.0) return true;
        const auto law = lij_laws.find(std::min(i, j) * n + std::max(i, j));
        if (law == lij_laws.end()) return false;
        for (std::size_t term = 0; term < p.temperature_law_coefficient.size(); ++term)
            if (p.temperature_law_term_law[term] == law->second && p.temperature_law_coefficient[term] != 0.0)
                return true;
        return false;
    };
    std::map<Index, bool> cross;
    for (std::size_t a = 0; a < s; ++a)
        for (std::size_t b = 0; b < s; ++b) {
            const bool active = active_edges[a * s + b] != 0;
            if (active && !p.site_pathway.empty() && p.site_pathway[a] != p.site_pathway[b])
                reject("association edge crosses pathway blocks: sites " + std::to_string(a) + "/" + std::to_string(b));
            auto i = std::size_t(p.site_component[a]), j = std::size_t(p.site_component[b]);
            if (association_uses_size_mixing(active_edges[a * s + b])
                && p.association_volume_scale == AssociationVolumeScale::DiameterCubed && nonzero_lij(i, j))
                reject("association_volume_scale diameter-cubed requires identically zero l_ij on active site pairs");
            if (i < j) cross[{i, j}] |= active;
        }
    for (const auto &[ix, active] : cross)
        if (rows["no_cross_association"].count(ix) == active)
            reject(std::string(active ? "no_cross_association contradicts a cross edge: "
                                      : "missing cross association or no_cross_association: ") +
                   names[ix[0]] + "/" + names[ix[1]]);
}

// Fixed group entries use row indices, independent of the active-family registry.
std::shared_ptr<const SegmentGroups> group_entries(const ParameterDocument& d) {
    Entries fields;
    for (const auto& e : d.entries) {
        if (e.field.find("group_") != 0) continue;
        if (!fields[e.field].emplace(e.index, &e).second) reject("duplicate group entry " + id(e));
    }
    if (fields.empty()) return {};
    SegmentGroups g;
    const auto take = [&](const char* name, const Index& index, const char* unit = "dimensionless") {
        auto entry = fields[name].extract(index);
        if (entry.empty()) reject(std::string("missing ") + name);
        const auto& e = *entry.mapped();
        return e.magnitude * factor(e, unit);
    };
    const auto rows = fields["group_m"].size();
    for (const auto& [ix, entry] : fields["group_m"]) {
        if (ix.size() != 2 || ix[0] != g.rows.size()) reject("invalid group row index");
        const auto occurrences = take("group_occurrences", ix);
        if (!(occurrences > 0 && occurrences <= INT_MAX && std::floor(occurrences) == occurrences))
            reject("invalid group occurrences");
        g.rows.push_back({ix[1], entry->magnitude * factor(*entry, "dimensionless"), take("group_sigma", ix, "angstrom"),
            take("group_epsilon", ix, "kelvin"), take("group_dipole", ix, "debye"), std::size_t(occurrences)});
    }
    fields.erase("group_m");
    for (const auto& [ix, entry] : fields["group_bond"]) {
        if (ix.size() != 2) reject("invalid group bond index");
        g.bonds.push_back({ix[0], ix[1], entry->magnitude * factor(*entry, "dimensionless")});
    }
    fields.erase("group_bond");
    if (take("group_bond_count", {}) != g.bonds.size()) reject("incomplete group bonds");
    for (const auto& [ix, entry] : fields["group_k"]) {
        if (ix.size() != 2) reject("invalid group pair index");
        g.pairs[{ix[0], ix[1]}] = {entry->magnitude * factor(*entry, "dimensionless"), take("group_l", ix)};
    }
    fields.erase("group_k");
    if (!fields["group_phi"].empty())
        for (std::size_t i = 0; i < d.component_ids.size(); ++i) g.phi.push_back(take("group_phi", {i}));
    g.site_rows.assign(d.site_component.size(), rows);
    for (const auto& [ix, entry] : fields["group_site"]) {
        if (ix.size() != 2 || ix[0] >= g.site_rows.size() || ix[1] >= rows || g.site_rows[ix[0]] != rows
            || entry->magnitude * factor(*entry, "dimensionless") != 1) reject("invalid group site index");
        g.site_rows[ix[0]] = ix[1];
    }
    fields.erase("group_site");
    for (const auto& [name, entries] : fields)
        if (!entries.empty()) reject("unconsumed group field " + name);
    return std::make_shared<const SegmentGroups>(std::move(g));
}

// Fixed graph entries carry physical link ordinals, independently of packing row pairs.
std::shared_ptr<const ChargeGraph> charge_entries(const ParameterDocument& d) {
    Entries fields;
    for (const auto& e : d.entries) {
        if (e.field.find("charge_graph_") != 0) continue;
        if (!fields[e.field.substr(13)].emplace(e.index, &e).second)
            reject("duplicate charge graph entry " + id(e));
    }
    if (fields.empty()) return {};
    const auto take = [&](const char* name, const Index& index, const char* unit = "dimensionless") {
        auto entry = fields[name].extract(index);
        if (entry.empty()) reject(std::string("missing charge graph ") + name);
        const auto& e = *entry.mapped();
        return e.magnitude * factor(e, unit);
    };
    const auto energy = take("energy", {});
    if (energy != 0 && energy != 1) reject("unsupported charge graph energy or finite-k overlap");
    if (take("polarization", {}) != 0) reject("unsupported or overlapping graph polarization");
    if (take("self_energy", {}) != 0) reject("unsupported or overlapping graph self-energy");
    ChargeGraph graph{energy ? ChargeGraph::Energy::ChargedHardChain : ChargeGraph::Energy::FormFactorOnly, {}};
    for (const auto& [ix, e] : fields["denominator"]) {
        if (ix.size() != 2 || ix[0] != graph.chains.size()) reject("invalid charge graph chain");
        graph.chains.push_back({ix[1], e->magnitude * factor(*e, "dimensionless"), {}, {}});
    }
    fields.erase("denominator");
    for (const auto& [ix, e] : fields["numerator"]) {
        if (ix.size() != 3 || ix[0] >= graph.chains.size()) reject("invalid charge center index");
        auto& chain = graph.chains[ix[0]];
        if (ix[1] != chain.centers.size()) reject("charge center order");
        std::optional<double> width;
        if (fields["width"].count(ix)) width = take("width", ix, "angstrom");
        chain.centers.push_back({ix[2], e->magnitude * factor(*e, "dimensionless"), width});
        if (ix[1]) chain.links.push_back({take("length", {ix[0], ix[1]-1, ix[1]}, "angstrom"), {}});
    }
    fields.erase("numerator");
    for (const auto& [ix, e] : fields["bond"]) {
        if (ix.size() != 4 || ix[0] >= graph.chains.size() || ix[1] >= graph.chains[ix[0]].links.size())
            reject("invalid charged bond index");
        auto& bond = graph.chains[ix[0]].links[ix[1]].charged_bond;
        if (bond) reject("duplicate physical charged bond");
        bond = SegmentGroups::Bond{ix[2], ix[3], e->magnitude * factor(*e, "dimensionless")};
    }
    fields.erase("bond");
    for (const auto& [name, entries] : fields)
        if (!entries.empty()) reject("unconsumed charge graph field " + name);
    return std::make_shared<const ChargeGraph>(std::move(graph));
}

P read(const ParameterDocument &d, const P *fitted = nullptr, ParameterDocument *output = nullptr) {
    const auto &names = d.component_ids;
    const auto n = names.size(), s = d.site_component.size(), count = d.entries.size();
    P p;
    p.groups = group_entries(d);
    p.charge_graph = charge_entries(d);
    p.ideal_gas = d.base_choice == "ideal-gas";
    if (!p.ideal_gas && d.base_choice != "pc-saft") reject("unknown base choice " + d.base_choice);
    if (d.site_multiplicity.size() != s || (!d.site_ids.empty() && d.site_ids.size() != s))
        reject("site structural lists have different sizes");
    if (d.association_choice != "general-site" && (d.association_choice != "none" || s))
        reject("invalid association choice or topology: " + d.association_choice);
    if (d.association_volume_scale) {
        const auto &scale = *d.association_volume_scale;
        if (scale == "diameter-cubed") p.association_volume_scale = AssociationVolumeScale::DiameterCubed;
        else if (scale != "sigma-cubed") reject("unknown association_volume_scale " + scale);
        if (d.association_choice == "none" || p.ideal_gas)
            reject("association_volume_scale requires general-site association");
    }
    for (int i : d.site_component)
        if (i < 0 || std::size_t(i) >= n) reject("site component out of range");
    using E = ElectrolyteForm;
    using V = PermittivityForm;
    p.electrolyte_form = choice<E>(d.electrolyte_choice, "electrolyte",
                                   {{"fully-dissociated-debye-huckel", E::DebyeHuckel},
                                    {"born", E::DebyeHuckelBorn},
                                    {"msa", E::Msa},
                                    {"msa-born", E::MsaBorn},
                                    {"symmetric-bimsa", E::SymmetricBiMsa}});
    using Disp = IonicDispersion;
    p.ionic_dispersion = choice<Disp>(
        d.ionic_dispersion_choice, "ionic_dispersion",
        {{"all-ion-pairs", Disp::AllIonPairs}, {"exclude-same-sign-ion-pairs", Disp::ExcludeSameSign}}, "");
    if (p.electrolyte_form.declared() != p.ionic_dispersion.declared())
        reject("missing or unconsumed model/electrolyte/ionic_dispersion");
    const auto &perm = d.permittivity_choice;
    p.permittivity_form =
        choice<V>(perm, "permittivity",
                  {{"solvent-only", V::IonSuppression},
                   {"ion-fraction-suppression", V::IonSuppression},
                   {"ion-specific-suppression", V::IonSuppression},
                   {"solvent-mole-weighting", V::SolventMoleWeighting},
                   {"solvent-volume-weighting", V::SolventVolumeWeighting},
                   {"solvent-volume-weighting-ion-specific-suppression", V::SolventVolumeWeightingIonSuppression},
                   {"full-species-mole-weighting", V::FullSpeciesMoleWeighting},
                   {"component-permittivity-mixing", V::ComponentMixing},
                   {"solvent-density-temperature", V::DensityTemperature},
                   {"solvent-density-temperature-arithmetic", V::DensityTemperatureArithmetic},
                   {"solvent-density-temperature-ion-specific-suppression", V::DensityTemperatureIonSuppression},
                   {"solvent-density-temperature-ion-specific-susceptibility-suppression",
                    V::DensityTemperatureSusceptibilitySuppression},
                   {"local-field-density", V::LocalFieldDensity},
                   {"local-field-density-ion-suppression", V::LocalFieldDensityIonSuppression},
                   {"dipolar-perturbation", V::DipolarPerturbation}});
    using Polar = PolarFamily;
    p.polar_family = choice<Polar>(d.polar_choice, "polar",
        {{"none", Polar::None}, {"dipole-dipole", Polar::DipoleDipole},
         {"quadrupole-quadrupole", Polar::QuadrupoleQuadrupole}, {"dipole-quadrupole", Polar::DipoleQuadrupole}}, "");
    const bool combined = p.polar_family.is(Polar::DipoleQuadrupole);
    const bool dipole = combined || p.polar_family.is(Polar::DipoleDipole);
    const bool quad = combined || p.polar_family.is(Polar::QuadrupoleQuadrupole);
    if (d.dipole_chain_policy) {
        if (!dipole) reject("unconsumed dipole_chain_policy");
        if (*d.dipole_chain_policy == "require-at-most-two") p.dipole_chain_policy = DipoleChainPolicy::RequireAtMostTwo;
        else if (*d.dipole_chain_policy != "cap-mixed-at-two") reject("unknown dipole_chain_policy");
    } else if (combined) reject("dipole-quadrupole requires dipole_chain_policy");
    if (combined && p.electrolyte_form.declared()) reject("dipole-quadrupole requires a neutral residual model");
    if (p.ideal_gas && (d.association_choice != "none" || p.electrolyte_form.declared() ||
                        p.permittivity_form.declared() || dipole || quad))
        reject("ideal-gas has unconsumed residual families or sites");
    p.site_component = d.site_component;
    p.site_multiplicity = d.site_multiplicity;
    p.site_ids = d.site_ids;
    p.association_active.resize(s * s);
    const bool born = born_charging(p.electrolyte_form),
               density = density_temperature_permittivity(p.permittivity_form);
    const bool dipolar = p.permittivity_form.is(V::DipolarPerturbation),
               volume = volume_weighted_permittivity(p.permittivity_form),
               mixed_suppression = p.permittivity_form.is(V::SolventVolumeWeightingIonSuppression);
    const bool mole = p.permittivity_form.is(V::SolventMoleWeighting),
               full = p.permittivity_form.is(V::FullSpeciesMoleWeighting);
    const bool bulk = perm == "ion-fraction-suppression",
               quotient = density_temperature_ion_suppression(p.permittivity_form);
    p.permittivity_solvent_normalized = volume;
    constexpr auto one = "dimensionless", K = "kelvin", length = "angstrom";
    const Layout component{{n}, n}, pair{{n, n}, n * n, n}, edge{{s, s}, s * s, s}, global{{}, 1}, site{{s}, s},
        weight{{3}, 3};
    const Layout loading{{n, n}}, cation{{n, n, n, n}}, sigma{{count, n}}, reciprocal{{count, n}}, term{{count, 4}},
        slope{{count}}, combining{{s, s, s, s, s, s}};
    const Layout mixing{{n, n, n}}, triple{{n, n, n, n}};
    const Layout polynomial{{count, n, std::size_t(INT_MAX) + 1}};
    // Presence masks distinguish a neutral molecule, a simple ion, and a molecular ion.
    constexpr int neutral = 1, simple = 2, molecular = 4, charged = simple | molecular, all = neutral | charged;
    constexpr Use optional{}, required{all}, forbidden{0, 0}, neutralMass{neutral}, ion{charged};
    constexpr Use packing{simple, neutral | simple}, solvent{neutral, neutral}, polar{all, all, Nonnegative};
    constexpr Use member{0, all, One}, boolean{0, all, Flag}, normalization{all, all, Flag},
        positive{all, all, Positive};
    const Use suppressionUse = bulk || quotient || perm == "ion-specific-suppression"
                                   ? Use{bulk ? 0 : charged, quotient ? charged : all}
                                   : forbidden;
    const bool local = local_field_permittivity(p.permittivity_form);
    const Use dielectric = density || dipolar || local ? forbidden : optional, perturbation = dipolar ? required : forbidden;
    const Use born_input = born && !local ? required : forbidden;
    const Use optical = local ? optional : forbidden, orientation = local ? Use{0, neutral} : forbidden;
    const Use shell = local && born ? Use{0, all, Nonnegative} : forbidden;
    const bool declared_msa_diameter = msa_screening(p.electrolyte_form) &&
        std::any_of(d.entries.begin(), d.entries.end(), [](const Entry &e) { return e.field == "msa_diameter"; });
    const Use msa_diameter = declared_msa_diameter ? Use{charged, charged, Positive} : forbidden;
    if (declared_msa_diameter) p.msa_diameter_angstrom.resize(n);
    const Use molecular_geometry = p.groups ? forbidden : required;
    const Use molecular_pair = p.groups ? forbidden : optional;
    const Field fields[] = {
        {"charge_number", component, p.ideal_gas ? one : "elementary-charge", &P::charge_number,
         p.ideal_gas ? optional : required},
        {"molar_mass", component, "molar mass", &P::molar_mass_kg_per_mol, p.ideal_gas ? optional : neutralMass},
        {"charged_molecule_ion", component, one, &P::molecular_ion, {0, charged, One}},
        {"segment_count", component, one, F::SegmentCount, molecular_geometry},
        {"sigma_constant", component, length, F::SigmaConstant, molecular_geometry},
        {"dispersion_energy_over_k", component, K, F::DispersionEnergyOverK, molecular_geometry},
        {"packing_diameter", component, length, F::PackingDiameter, packing},
        {"debye_huckel_diameter", component, length, F::DebyeHuckelDiameter,
         msa_screening(p.electrolyte_form) ? optional : ion},
        {"born_diameter", component, length, F::BornDiameter,
         local && born ? Use{charged, charged, Positive} : born ? ion : forbidden},
        {"msa_diameter", component, length, F::MsaDiameter, msa_diameter},
        {"solvation_factor", component, one, &P::solvation_factor, born_input},
        {"born_solvent", component, one, &P::born_solvation_membership, born && !local ? boolean : forbidden},
        {"ion_suppression_coefficient", component, one, F::IonSuppressionCoefficient, suppressionUse},
        {"ion_solvent_suppression_coefficient", pair, one,
         mixed_suppression ? &P::ion_solvent_suppression_coefficient : nullptr, mixed_suppression ? optional : forbidden},
        {"relative_permittivity", component, one, &P::relative_permittivity, dielectric},
        {"permittivity_reference_temperature", component, K, &P::permittivity_reference_temperature_k, dielectric},
        {"solvent_molar_volume", component, "liter / mole", volume ? &P::solvent_molar_volume_m3_per_mol : nullptr,
         volume ? optional : forbidden},
        {"permittivity_solvent", component, one, &P::permittivity_solvent, mole ? member : forbidden},
        {"permittivity_normalization", global, one, {}, mole ? normalization : forbidden},
        {"solvent_volume_reference_temperature", global, K, {}, volume ? positive : forbidden},
        {"solvent_volume_reference_pressure", global, "pascal", {}, volume ? positive : forbidden},
        {"dielectric_volume", component, "liter / mole", F::DielectricVolume, density ? solvent : forbidden},
        {"dielectric_temperature", component, K, F::DielectricTemperature, density ? solvent : forbidden},
        {"dipole_scaling", component, "debye ** 2", &P::dipole_scaling_debye2, perturbation},
        {"polarizability_scaling", component, "angstrom ** 3", &P::polarizability_scaling_angstrom3, perturbation},
        {"correlation_integral_parameter", component, one, &P::correlation_integral_parameter, perturbation},
        {"dipole_count", component, one, dipole ? &P::dipole_count : nullptr, dipole && !p.groups ? polar : forbidden},
        {"dipole_moment", component, "debye", dipole ? Storage(F::DipoleMoment) : Storage{}, dipole && !p.groups ? polar : forbidden},
        {"quadrupole_count", component, one, quad ? &P::quadrupole_count : nullptr, quad ? polar : forbidden},
        {"quadrupole_moment", component, "debye * angstrom", quad ? Storage(F::QuadrupoleMoment) : Storage{},
         quad ? polar : forbidden},
        {"local_field_reduction", global, one, {}, local ? required : forbidden},
        {"local_field_orientation_law", component, one, {}, local ? required : forbidden},
        {"local_field_dipole", component, "coulomb * meter", &P::local_field_dipole, orientation},
        {"local_field_polarizability", component, "coulomb ** 2 * meter ** 2 / joule",
         &P::local_field_polarizability, local ? Use{all, all, Nonnegative} : forbidden},
        {"local_field_reducing_volume", component, "liter / mole", &P::local_field_reducing_volume, orientation},
        {"local_field_b", component, one, &P::local_field_b, orientation},
        {"local_field_d", component, one, &P::local_field_d, orientation},
        {"local_field_e", component, one, &P::local_field_e, orientation},
        {"local_field_reference_temperature", component, K, &P::local_field_reference_temperature, orientation},
        {"local_field_cross_even", pair, one, &P::local_field_cross_even, optical},
        {"local_field_cross_odd", pair, one, &P::local_field_cross_odd, optical},
        {"local_field_suppression_volume", pair, "liter / mole", &P::local_field_suppression_volume,
         local_field_ion_suppression(p.permittivity_form) ? Use{0, all, Nonnegative} : forbidden},
        {"born_work_form", global, one, {}, local && born ? required : forbidden},
        {"born_shell_loading_volume", pair, "liter / mole", &P::born_shell_loading_volume, shell},
        {"born_shell_thickness", pair, one, &P::born_shell_thickness, shell},
        {"born_shell_dielectric_fraction", global, one, &P::born_shell_dielectric_fraction, shell},
        {"born_c_shell", global, one, &P::born_c_shell, born_input},
        {"born_c_dielectric", global, one, F::BornCDielectric, born_input},
        {"ionic_region_relative_permittivity", global, one, F::IonicRegionRelativePermittivity, born_input},
        {"k_ij", pair, one, F::Kij, molecular_pair, int(Law::Kij)},
        {"k_ij_qq", pair, one, F::KijQQ, quad ? optional : forbidden},
        {"k_ij_mu_q", pair, one, F::KijMuQ, combined ? optional : forbidden},
        {"l_ij", pair, one, F::Lij, molecular_pair, int(Law::Lij)},
        {"k_ij_complement", pair, nullptr, {}, optional, int(Law::KijComplement)},
        {"k_ij_reciprocal_temperature_slope", pair, K, F::KijReciprocalTemperatureSlope, molecular_pair},
        {"k_ij_reference_temperature", pair, K, &P::k_ij_reference_temperature_k, molecular_pair},
        {"no_cross_association", pair, one},
        {"association_energy_over_k", edge, K, F::AssociationEnergyOverK, optional, int(Law::AssociationEnergyOverK)},
        {"contact_distance", edge, length, F::ContactDistance, {0, all, Positive}},
        {"association_volume", edge, one, F::AssociationVolume, optional, int(Law::AssociationVolume)},
        {"association_volume_correction", edge, one, F::TemperatureLawCoefficient, optional, volume_correction_target},
        {"association_energy_correction", edge, one, F::TemperatureLawCoefficient, optional, energy_correction_target},
        {"association_combining_rule", combining, nullptr},
        {"association_site_role", site, one},
        {"site_pathway", site, one, &P::site_pathway},
        {"site_correction", site, one, &P::site_correction},
        {"pathway_loading", loading, one},
        {"pathway_weight", weight, one, F::PathwayWeight},
        {"ion_mixing_kernel", mixing, one},
        {"ion_mixing_contact", mixing, one},
        {"ion_mixing_electrostatic", mixing, one},
        {"ion_mixing_reference_density", mixing, "kilogram / meter ** 3"},
        {"ion_mixing_reference_packing", mixing, one},
        {"ion_mixing_additional_solvent", mixing, one},
        {"ion_pair_mixing", mixing, "kilogram / mole", F::CationPairMixing},
        {"ion_triple_mixing", triple, "kilogram ** 2 / mole ** 2", F::CationTripleMixing},
        {"ion_mixing", cation, one},
        {"ion_mixing_solvent", cation, one},
        {"mixing_a_phi", cation, mixing_slope_unit, F::TemperatureLawCoefficient, optional, mixing_slope_target},
        {"cation_pair_mixing", cation, "kilogram / mole", F::CationPairMixing},
        {"cation_triple_mixing", cation, "kilogram ** 2 / mole ** 2", F::CationTripleMixing},
        {"sigma_term_amplitude", sigma, length, F::SigmaTermAmplitude},
        {"sigma_term_exponent", sigma, "1 / kelvin", &P::sigma_term_exponent},
        {"permittivity_term_coefficient", polynomial, nullptr, F::PermittivityTermCoefficient, dielectric},
        {"permittivity_reciprocal_temperature_coefficient", reciprocal, K, F::PermittivityTermCoefficient,
         dielectric},
        {"temperature_law_coefficient", term, nullptr, F::TemperatureLawCoefficient},
        {"temperature_law_reciprocal_slope", slope, K, F::TemperatureLawCoefficient},
    };
    std::map<std::string, const Field *> schema;
    Entries rows;
    const std::string suffix = "_temperature_law";
    for (const auto &f : fields) {
        const auto &t = f.target;
        if (p.ideal_gas && t.integers != &P::charge_number && t.values != &P::molar_mass_kg_per_mol) continue;
        schema[f.name] = &f;
        if (f.law >= 0) schema[f.name + suffix] = &f;
        if (!local && (std::string_view(f.name).find("local_field_") == 0 ||
                       std::string_view(f.name).find("born_shell_") == 0)) continue;
        if (p.groups && (&f.layout == &component) && (t.family == F::SegmentCount || t.family == F::SigmaConstant
            || t.family == F::DispersionEnergyOverK || t.family == F::DipoleMoment || t.values == &P::dipole_count)) continue;
        if (t.values && t.family != F::KijQQ && t.family != F::KijMuQ &&
            &f.layout != &weight && t.family != F::MsaDiameter && t.family != F::ContactDistance && f.law < volume_correction_target)
            (p.*t.values).resize(f.layout.size);
    }
    p.charge_number.resize(n);
    if (!p.ideal_gas) p.molecular_ion.resize(n);
    if (mole || volume) p.permittivity_solvent.resize(n);
    using Cations = std::pair<std::string, std::string>;
    struct MixingSlots {
        bool legacy;
        std::size_t pair = 0, first = 0;
        std::map<std::string, std::size_t> counters;
    };
    std::map<Cations, MixingSlots> cations;
    std::map<std::size_t, std::pair<int, double>> laws;
    Owners owners;
    std::vector<const Entry *> rules;
    std::set<std::string> mixing_ids, identities;
    std::map<std::size_t, std::size_t> intercepts;
    // Preserve original magnitudes unless a fitted native slot actually changed.
    const auto transfer = [&](F family, std::size_t slot, const Entry &e, double scale, double decoded) {
        if (!fitted || family == fixed) return;
        const auto [target, size] = detail::family_values(*fitted, family);
        if (slot >= size || !std::memcmp(target + slot, &decoded, sizeof(double))) return;
        if (!output)
            reject("fitted " + e.field + " slot " + std::to_string(slot) + " does not round-trip in " + e.unit);
        output->entries[&e - d.entries.data()].magnitude = target[slot] / scale;
    };
    const auto visit = [&](const Entry &e, bool declaring) {
        if (e.field.find("group_") == 0 || e.field.find("charge_graph_") == 0) return;
        const auto it = schema.find(e.field);
        if (it == schema.end())
            reject((p.ideal_gas ? "ideal-gas unconsumed " : "unknown parameter field " + e.field + " for ") + id(e));
        const Field &f = *it->second;
        const auto &t = f.target;
        if (!f.use.allowed) reject("unconsumed " + id(e));
        const bool law = e.field != f.name, correction = f.law >= volume_correction_target,
                   declaration = law || correction;
        if (t.family == F::IonSuppressionCoefficient && e.index.empty() && quotient) reject("unconsumed " + id(e));
        const bool shared = t.family == F::IonSuppressionCoefficient && e.index.empty() && !quotient;
        const auto *shape = shared ? &global : &f.layout;
        const bool ion = shape == &mixing || shape == &triple;
        if (declaring && !declaration && shape != &cation && !ion) return;
        const auto &bounds = shape->bounds;
        Index ix = e.index;
        if (ix.size() != bounds.size() + declaration) reject("invalid index for " + id(e));
        if (declaration) ix.erase(ix.begin());
        if (!std::equal(ix.begin(), ix.end(), bounds.begin(), std::less<>{}))
            reject(std::string(shape == &term ? "invalid temperature law term " : "invalid index for ") + id(e));
        if ((shape == &pair || shape == &loading) && ix[0] == ix[1]) reject("invalid component pair for " + id(e));
        if ((shape == &cation || ion) && ix[1] > ix[2]) std::swap(ix[1], ix[2]);
        const bool swapped = shape->width && ix[0] > ix[1];
        if (swapped) std::swap(ix[0], ix[1]);
        const auto w = shape->width;
        const auto first = ix.empty() ? 0 : ix.front();
        auto slot = w ? first * w + ix[1] : first, reverse = w ? ix[1] * w + first : first;
        if (declaring) {
            if (shape == &cation || ion) {
                auto &slots = cations.try_emplace(std::minmax(names[ix[1]], names[ix[2]]),
                                                  MixingSlots{!ion, 0, 0, {}}).first->second;
                if (slots.legacy == ion) reject("conflicting cation mixing topology: " + id(e));
                if (shape == &triple) slots.counters.emplace(names[ix[3]], ix[3]);
                if (!declaration) return;
            }
            const auto info = std::pair{f.law, law ? e.magnitude * factor(e, K) : 0.};
            if (law && !(std::isfinite(info.second) && info.second > 0))
                reject("invalid reference temperature for " + id(e));
            if (laws.emplace(e.index[0], info).first->second != info) reject("conflicting temperature law " + id(e));
            if (shape == &cation) return;
            owners[f.law][slot] = e.index[0];
            if (!correction) p.temperature_law_slot.push_back({f.law, int(slot), int(e.index[0])});
            return;
        }
        if (!rows[f.name].emplace(ix, &e).second) reject("duplicate " + id(e));
        if (shape == &edge && !correction) {
            const int kind = t.family == F::ContactDistance ? ASSOCIATION_ION_PAIR_EDGE : 1;
            if (p.association_active[slot] && p.association_active[slot] != kind)
                reject("conflicting ion-pair and ordinary association edges: " + id(e));
            if (kind == ASSOCIATION_ION_PAIR_EDGE) p.contact_distance_angstrom.resize(edge.size);
            p.association_active[slot] = p.association_active[reverse] = kind;
        }
        if (ion || shape == &cation) {
            const auto &slots = cations.at(std::minmax(names[ix[1]], names[ix[2]]));
            auto &record = p.cation_mixing[slots.pair];
            slot = reverse = slots.pair;
            if (t.family == F::CationTripleMixing)
                slot = reverse = ion ? slots.counters.at(names[ix[3]]) : slots.first;
            auto &dest = record.participants;
            if (!ion) {
                if (dest[3] >= 0 && dest[3] != int(ix[3])) reject("conflicting cation mixing topology: " + id(e));
                dest[3] = int(ix[3]);
            }
            if (f.law == mixing_slope_target) {
                if (record.slope_law >= 0) reject("duplicate ion_mixing A_phi");
                record.reference_solvent = int(ix[0]);
                record.slope_law = int(e.index[0]);
            } else if (e.field == "ion_mixing_solvent" || e.field == "ion_mixing_additional_solvent") {
                factor(e, one);
                if (e.magnitude != 1) reject("invalid ion_mixing solvent");
                record.additional_solvents.push_back(int(ix[0]));
                return;
            } else {
                const std::array<int, 4> topology{int(ix[0]), int(ix[1]), int(ix[2]), ion ? -1 : int(ix[3])};
                if (dest[0] >= 0 && dest != topology) reject("conflicting cation mixing topology: " + id(e));
                dest = topology;
                if (ion && t.family == fixed) {
                    const double value = e.magnitude * factor(e, f.unit);
                    if (e.field == "ion_mixing_reference_density") record.reference_density_kg_per_m3 = value;
                    else if (e.field == "ion_mixing_reference_packing") record.reference_packing_fraction = value;
                    else if (e.field == "ion_mixing_kernel") {
                        if (value != 1 && value != 2) reject("invalid ion_mixing kernel");
                        record.kernel = IonMixingKernel(int(value));
                    } else {
                        if (value != 0 && value != 1) reject("invalid " + id(e));
                        if (e.field == "ion_mixing_contact") record.contact = IonMixingContact(int(value));
                        else record.form = value ? ElectrostaticMixing::Local : ElectrostaticMixing::None;
                    }
                    return;
                }
                if (e.field == "ion_mixing") {
                    factor(e, one);
                    if (e.magnitude != 0 && e.magnitude != 1) reject("invalid electrostatic_mixing");
                    record.form = e.magnitude == 1 ? ElectrostaticMixing::Unsymmetrical : ElectrostaticMixing::None;
                    return;
                }
                if (e.identity.empty() || !mixing_ids.insert(e.identity).second)
                    reject("conflicting cation mixing identity: " + id(e));
            }
        }
        if (law) return;
        if (shared) {
            factor(e, one);
            return;
        }
        if (shape == &combining) {
            rules.push_back(&e);
            return;
        }
        const bool coefficient = t.family == F::TemperatureLawCoefficient;
        int power = shape == &polynomial ? int(ix[2]) : -1, exponent = -power;
        std::string coefficient_unit;
        if (coefficient) {
            const auto number = e.index[0];
            if (!laws.count(number)) reject("temperature law term without its law: " + id(e));
            const auto [target, ref] = laws.at(number);
            const bool constant = correction;
            if ((ref == 0) != constant) reject("invalid temperature law term " + id(e));
            power = constant ? 0 : shape == &slope ? -1 : int(ix[1]);
            exponent = (target == int(Law::AssociationEnergyOverK)) - power;
            if (target == mixing_slope_target) {
                if (power < 0) reject("ion_mixing A_phi must be a polynomial");
                coefficient_unit = mixing_slope_unit;
                if (power) coefficient_unit += " / kelvin" + (power == 1 ? std::string() : " ** " + std::to_string(power));
            } else coefficient_unit = kelvin(exponent);
            slot = reverse = p.temperature_law_coefficient.size();
            if (constant && intercepts.count(number)) {
                slot = intercepts.at(number);
                if (e.identity != p.temperature_law_coefficient_identity[slot] ||
                    e.magnitude * factor(e, coefficient_unit) != p.temperature_law_coefficient[slot])
                    reject("conflicting constant temperature law " + id(e));
                transfer(t.family, slot, e, 1, p.temperature_law_coefficient[slot]);
                return;
            }
            if (!identities.insert(e.identity).second) reject("repeated temperature law coefficient " + id(e));
            if (!power) intercepts[number] = slot;
            p.temperature_law_term_law.push_back(number);
            p.temperature_law_term_power.push_back(power);
            p.temperature_law_coefficient_identity.push_back(e.identity);
        } else if (shape == &sigma || shape == &polynomial || shape == &reciprocal) {
            auto &components = shape == &sigma ? p.sigma_term_component : p.permittivity_term_component;
            components.resize(std::max(components.size(), slot + 1), -1);
            if (components[slot] != -1 && (shape != &sigma || components[slot] != int(ix[1])))
                reject("conflicting term index for " + id(e));
            components[slot] = ix[1];
            if (t.family == F::SigmaTermAmplitude) {
                p.sigma_term_amplitude_identity.resize(components.size());
                p.sigma_term_amplitude_identity[slot] = e.identity;
            } else if (shape != &sigma) {
                p.permittivity_term_coefficient_identity.resize(components.size());
                p.permittivity_term_coefficient_identity[slot] = e.identity;
                p.permittivity_term_power.resize(components.size());
                p.permittivity_term_power[slot] = power;
            }
        }
        if (!f.unit && !coefficient && shape != &polynomial)
            reject("unknown parameter field " + e.field + " for " + id(e));
        const double scale = factor(e, coefficient ? coefficient_unit : !f.unit ? kelvin(exponent) : f.unit), v = e.magnitude * scale;
        const auto range = f.use.range;
        if (e.field == "association_site_role" && v != -1.0 && v != 0.0 && v != 1.0)
            reject("invalid " + id(e));
        if (t.integers == &P::molecular_ion && v != 1) reject("charged_molecule_ion is not 1: " + id(e));
        if (local && (e.field.find("local_field_") == 0 || e.field.find("born_shell_") == 0) && !std::isfinite(v))
            reject("invalid " + id(e));
        if ((coefficient && !std::isfinite(v)) || (range == Positive && !(std::isfinite(v) && v > 0)) ||
            (range == Nonnegative && !(std::isfinite(v) && v >= 0)) || (range == One && v != 1) ||
            (range == Flag && v != 0 && v != 1))
            reject("invalid " + id(e));
        if (t.values) {
            auto &values = p.*t.values;
            if (t.family == F::KijQQ || t.family == F::KijMuQ) {
                auto &declared = t.family == F::KijQQ ? p.k_ij_qq_declared : p.k_ij_mu_q_declared;
                declared.resize(pair.size);
                declared[slot] = declared[reverse] = 1;
                values.resize(pair.size);
            }
            values.resize(std::max({values.size(), slot + 1, shape == &weight ? weight.size : 0}));
            if (t.values == &P::local_field_cross_odd) {
                values[slot] = v == 0 ? 0 : swapped ? -v : v;
                values[reverse] = v == 0 ? 0 : -values[slot];
            } else values[slot] = values[reverse] = v;
        }
        if (t.scalar) p.*t.scalar = v;
        if (t.integers) {
            if (v != std::trunc(v) || !(v >= INT_MIN && v <= INT_MAX) || (p.ideal_gas && v != 0) ||
                (shape == &site && (v < 1 || v > (t.integers == &P::site_pathway ? 2 : 1))))
                reject("invalid " + id(e));
            (p.*t.integers).resize(shape->size);
            (p.*t.integers)[slot] = int(v);
        } else if (range == Flag)
            p.permittivity_solvent_normalized = v == 1;
        else if (shape == &loading) {
            if (v != 0 || p.pathway_loading[0] >= 0) reject("repeated or nonzero " + id(e));
            p.pathway_loading = {int(ix[0]), int(ix[1])};
        } else if (shape == &pair && !t.values && v != 0)
            reject("nonzero declaration " + id(e));
        if (!bulk || t.family != F::IonSuppressionCoefficient) transfer(t.family, slot, e, scale, v);
    };
    // Only temperature-law ownership and sorted cation slots need a declaration pass.
    for (const auto &e : d.entries) visit(e, true);
    std::size_t triples = 0;
    for (auto &[key, slots] : cations) {
        slots.pair = p.cation_mixing.size();
        slots.first = triples;
        auto &record = p.cation_mixing.emplace_back(-1, -1, -1, -1);
        if (slots.legacy) ++triples;
        for (auto &[name, index] : slots.counters) {
            record.counter_ions.push_back(int(index));
            index = triples++;
        }
    }
    p.cation_pair_mixing.resize(cations.size(), NAN);
    p.cation_triple_mixing.resize(triples, NAN);
    for (const auto &e : d.entries) visit(e, false);
    for (const auto &[key, slots] : cations) {
        if (slots.legacy) continue;
        const auto &record = p.cation_mixing[slots.pair];
        const auto &dest = record.participants;
        const Index index{std::size_t(dest[0]), std::size_t(dest[1]), std::size_t(dest[2])};
        for (auto field : {"ion_mixing_kernel", "ion_mixing_contact", "ion_mixing_electrostatic",
                           "ion_mixing_reference_density", "ion_pair_mixing"})
            if (!rows[field].count(index)) reject("missing " + std::string(field));
        if (bool(rows["ion_mixing_reference_packing"].count(index)) != (record.contact == IonMixingContact::Additive))
            reject("missing or unconsumed ion_mixing_reference_packing");
    }
    if (!p.ideal_gas) {
        for (const auto *field : {"sigma_term_amplitude", "sigma_term_exponent"})
            if (rows[field].size() != p.sigma_term_component.size()) reject("incomplete sigma term");
        if (std::count(p.permittivity_term_component.begin(), p.permittivity_term_component.end(), -1))
            reject("incomplete permittivity term");
        for (const auto &[number, law] : laws) {
            if (number != p.temperature_law_reference_k.size() || !intercepts.count(number))
                reject("nonconsecutive temperature law or missing power-0 coefficient: " + std::to_string(number));
            p.temperature_law_reference_k.push_back(law.second);
        }
        const auto &suppression = rows["ion_suppression_coefficient"];
        if (bulk && !suppression.count({}))
            reject("missing model/relative_permittivity/ion_fraction_suppression_coefficient");
        for (const auto &f : fields)
            if (&f.layout == &global && f.use.required && rows[f.name].empty())
                reject("missing " + std::string(f.name));
        if (local) {
            const bool ionic = std::any_of(p.charge_number.begin(), p.charge_number.end(), [](int z) { return z != 0; });
            if (ionic != p.electrolyte_form.declared()) reject("missing or unconsumed electrolyte on local-field model");
            const auto marker = [&](const char *field, Index index, int first, int last) {
                const auto it = rows[field].find(index);
                if (it == rows[field].end()) reject("missing " + std::string(field));
                const auto value = it->second->magnitude;
                if (!(value >= first && value <= last && std::trunc(value) == value)) reject("invalid " + id(*it->second));
                return int(value);
            };
            p.local_field_reduction = LocalFieldReduction(marker("local_field_reduction", {}, 0, 1));
            if (born) p.born_work_form = BornWorkForm(marker("born_work_form", {}, 1, 2));
            const bool c1 = p.born_work_form == BornWorkForm::C1Shell;
            if (rows["born_shell_dielectric_fraction"].empty() == c1 || p.born_shell_dielectric_fraction > 1)
                reject("missing or invalid born_shell_dielectric_fraction");
            p.local_field_order.resize(n);
            std::iota(p.local_field_order.begin(), p.local_field_order.end(), 0);
            std::sort(p.local_field_order.begin(), p.local_field_order.end(),
                      [&](auto i, auto j) { return names[i] < names[j]; });
            const bool common = p.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
            const auto coverage = [&](const char *field, Index index, bool needed) {
                if (bool(rows[field].count(index)) != needed)
                    reject(std::string(needed ? "missing " : "unconsumed ") + field + "/" + names[index.front()]);
            };
            for (std::size_t i = 0; i < n; ++i) {
                const auto law = OrientationLaw(marker("local_field_orientation_law", {i}, 0, 2));
                p.local_field_orientation_law.push_back(law);
                const bool orient = law != OrientationLaw::None, generic = law == OrientationLaw::LogReducedDensity;
                if (orient && p.charge_number[i]) reject("local_field_orientation_law requires a neutral component");
                coverage("local_field_dipole", {i}, orient);
                if (orient && !(p.local_field_dipole[i] > 0)) reject("invalid local_field_dipole");
                coverage("local_field_reducing_volume", {i}, generic || (common && !p.charge_number[i]));
                if (rows["local_field_reducing_volume"].count({i}) && !(p.local_field_reducing_volume[i] > 0))
                    reject("invalid local_field_reducing_volume");
                for (auto field : {"local_field_b", "local_field_d", "local_field_e", "local_field_reference_temperature"})
                    coverage(field, {i}, generic);
                if (generic && !(p.local_field_reference_temperature[i] > 0)) reject("invalid local_field_reference_temperature");
            }
            for (std::size_t i = 0; i < n; ++i) for (auto j = i + 1; j < n; ++j) {
                const bool salt = bool(p.charge_number[i]) != bool(p.charge_number[j]);
                const bool orient = p.local_field_orientation_law[p.charge_number[i] ? j : i] != OrientationLaw::None;
                const bool cross = rows["local_field_cross_even"].count({i, j});
                if (cross && (!common || p.charge_number[i] || p.charge_number[j])) reject("invalid local_field_cross_even pair");
                coverage("local_field_cross_odd", {i, j}, cross);
                coverage("local_field_suppression_volume", {i, j}, salt && orient && local_field_ion_suppression(p.permittivity_form));
                for (auto field : {"born_shell_loading_volume", "born_shell_thickness"}) coverage(field, {i, j}, c1 && salt);
            }
        }
        for (std::size_t i = 0; i < n; ++i) {
            const bool ion = p.charge_number[i] != 0;
            const auto path = "component/" + names[i] + "/";
            const int role = !ion ? neutral : p.molecular_ion[i] ? molecular : simple;
            for (const auto &f : fields)
                if (&f.layout == &component) {
                    const bool present = rows[f.name].count({i});
                    if (present ? !(f.use.allowed & role) : (f.use.required & role))
                        reject(std::string(present ? "unconsumed " : "missing ") + path +
                               (f.target.family == F::SigmaConstant ? "segment_diameter" : f.name));
                }
            if (bulk) {
                const auto &e = *suppression.at({});
                p.ion_suppression_coefficient[i] = ion ? e.magnitude : 0;
                if (ion) transfer(F::IonSuppressionCoefficient, i, e, 1., e.magnitude);
            }
            if (!p.born_solvation_membership.empty() && p.charge_number[i]) {
                if (p.solvation_factor[i] != 1)
                    reject(path + "solvation_factor must equal 1 when born_solvent is declared");
                p.born_solvation_membership[i] = 1;
            }
            const bool constant = rows["relative_permittivity"].count({i});
            const auto &thermal = p.permittivity_term_component;
            const bool law = constant || std::find(thermal.begin(), thermal.end(), int(i)) != thermal.end();
            if (volume) p.permittivity_solvent[i] = rows["solvent_molar_volume"].count({i});
            if (mixed_suppression && law && !p.permittivity_solvent[i]) reject("missing " + path + "solvent_molar_volume");
            if ((mole || volume) && law != bool(p.permittivity_solvent[i]))
                reject("missing or unconsumed solvent dielectric law");
            if (full && !(p.charge_number[i] ? constant : law)) reject("missing " + path + "relative_permittivity");
        }
        for (std::size_t i = 0; i < n; ++i) {
            const bool ion = p.charge_number[i] != 0;
            for (auto j = i + 1; j < n; ++j) {
                const auto slot = i * n + j;
                const auto ids = std::minmax(names[i], names[j]);
                const auto path = "pair/" + ids.first + "/" + ids.second;
                if (mixed_suppression) {
                    const auto &coefficients = rows["ion_solvent_suppression_coefficient"];
                    const bool present = coefficients.count({i, j});
                    const bool needed = (ion != (p.charge_number[j] != 0)) &&
                        p.permittivity_solvent[ion ? j : i];
                    if (present != needed)
                        reject(std::string(present ? "unconsumed " : "missing ") + path + "/ion_solvent_suppression_coefficient");
                }
                const bool excluded = p.ionic_dispersion.is(IonicDispersion::ExcludeSameSign) &&
                                      (static_cast<long long>(p.charge_number[i]) * p.charge_number[j] > 0) &&
                                      !(p.molecular_ion[i] && p.molecular_ion[j]);
                if (!p.groups && !excluded && !rows["k_ij"].count({i, j}))
                    reject("missing " + path + "/k_ij");
                if (excluded)
                    for (auto name : {"k_ij", "k_ij_reference_temperature", "k_ij_reciprocal_temperature_slope"})
                        if (const auto it = rows[name].find({i, j}); it != rows[name].end())
                            reject("unconsumed " + id(*it->second) + " under exclude-same-sign-ion-pairs");
                if (owners[int(Law::Kij)].count(slot) && p.k_ij_reference_temperature_k[slot] != 0)
                    reject("unconsumed k_ij slope of a temperature law pair");
                if (p.k_ij_reciprocal_temperature_slope[slot] != 0 && p.k_ij_reference_temperature_k[slot] == 0)
                    reject("missing pair reference temperature/" + names[i] + "/" + names[j]);
            }
        }
        if (!std::count(p.born_solvation_membership.begin(), p.born_solvation_membership.end(), 0))
            p.born_solvation_membership.clear();
        resolve_association(p, names, rules, owners, rows);
        detail::validate_bimsa(p);
        if (std::none_of(p.charge_number.begin(), p.charge_number.end(), [](int z) { return z != 0; })) {
            p.electrolyte_form = {};
            if (!local) p.permittivity_form = {};
            p.ionic_dispersion = {};
            p.permittivity_solvent.clear();
            p.ion_solvent_suppression_coefficient.clear();
            p.permittivity_solvent_normalized = false;
        }
    }
    if (p.groups) detail::admit_groups(p);
    if (p.charge_graph) detail::admit_charge_graph(p);
    if (fitted && (p.charge_graph || fitted->charge_graph) && p.form_identity() != fitted->form_identity())
        reject("fitted charge graph differs from fixed document (#475)");
    if (fitted && !output)
        for (const auto &f : fields) {
            const auto family = f.target.family;
            if (family == fixed) continue;
            const auto [target, size] = detail::family_values(*fitted, family);
            const auto [got, count] = detail::family_values(p, family);
            if (size != count) reject("fitted " + std::string(f.name) + " slot count differs from the document's");
            for (std::size_t i = 0; i < size; ++i)
                if (std::memcmp(target + i, got + i, sizeof(double)))
                    reject("fitted " + std::string(f.name) + " slot " + std::to_string(i) + " has no document entry");
        }
    return p;
}
} // namespace

Parameters build_parameters(const ParameterDocument &d) {
    core::Scope scope("build_parameters");
    return read(d);
}

ParameterDocument fitted_document(const ParameterDocument &start, const Parameters &fitted) {
    core::Scope scope("fitted_document");
    auto result = start;
    read(start, &fitted, &result);
    read(result, &fitted);
    return result;
}
// NASA9 coefficients in units of the source gas constant, rescaled once to the Engine's.
ThermochemistryRecord prepare_thermochemistry(ThermochemistryRecord record, double source_gas_constant) {
    core::Scope scope("prepare_thermochemistry");
    if (!std::isfinite(source_gas_constant) || source_gas_constant <= 0.0) reject("invalid source gas constant");
    const double scale = source_gas_constant / GAS_CONSTANT_J_PER_MOL_K;
    for (auto &intervals : record.component_intervals) {
        validate_ideal_intervals(intervals); // also refuses a species without intervals
        for (auto &interval : intervals) {
            auto *nasa9 = std::get_if<IdealNASA9>(&interval.correlation.form);
            if (nasa9 == nullptr) reject("thermochemistry packet interval is not NASA9");
            for (double &coefficient : nasa9->coefficients) coefficient *= scale;
        }
    }
    return record;
}

namespace {
using Q = DomainQuantity;
struct Axis {
    const char *name, *unit;
};
constexpr Axis domain_axes[] = {{"solute_molality", "mole / kilogram"},
                                {"ionic_strength", "mole / kilogram"},
                                {"ion_mole_fraction", "dimensionless"},
                                {"temperature", "kelvin"},
                                {"pressure", "pascal"}};
} // namespace
DomainBounds admit_domains(const Parameters &p, std::vector<DomainBound> bounds) {
    core::Scope scope("admit_domains");
    DomainBounds result{std::move(bounds)};
    const auto &laws = p.local_field_orientation_law;
    if (local_field_permittivity(p.permittivity_form) &&
        std::find(laws.begin(), laws.end(), OrientationLaw::IapwsR897) != laws.end()) {
        for (auto limit : {DomainLimit::Minimum, DomainLimit::Maximum})
            result.values.push_back({"IAPWS", "R8-97 extrapolation", "", "kelvin", Q::Temperature, limit,
                                     0, {}, limit == DomainLimit::Minimum ? 238. : 873.});
    }
    for (auto &b : result.values) {
        result.pressure |= b.quantity == Q::Pressure;
        if (b.quantity == Q::Pressure && (b.unit == "bar" || b.unit == "megapascal")) {
            // Shift the shortest decimal magnitude before rounding to pascal.
            char digits[std::numeric_limits<double>::max_digits10 - std::numeric_limits<double>::min_exponent10 + 8];
            const auto [end, error] = std::to_chars(digits, std::end(digits) - 2, b.bound, std::chars_format::fixed);
            std::memcpy(end, b.unit == "bar" ? "e5" : "e6", 2);
            if (error != std::errc{} || !core::parse_decimal_double({digits, std::size_t(end + 2 - digits)}, b.bound, true))
                reject("invalid parameter domain bound or unit");
            b.unit = "pascal";
        }
        const auto q = std::size_t(b.quantity);
        if (!(std::isfinite(b.bound) && b.bound >= 0) || q >= std::size(domain_axes) || b.unit != domain_axes[q].unit ||
            (b.quantity <= Q::IonicStrength && (b.solvent >= p.component_count() || b.solutes.empty())) ||
            std::any_of(b.solutes.begin(), b.solutes.end(), [&](auto i) { return i >= p.component_count(); }))
            reject("invalid parameter domain bound or unit");
    }
    for (const auto &lo : result.values)
        if (lo.limit == DomainLimit::Minimum)
            for (const auto &hi : result.values)
                if (hi.limit == DomainLimit::Maximum && lo.bound > hi.bound && lo.packet == hi.packet &&
                    lo.domain_id == hi.domain_id && lo.quantity == hi.quantity && lo.solutes == hi.solutes)
                    reject("parameter domain minimum exceeds maximum");
    return result;
}
void outside_domains(std::vector<OutsideDomain> &result, const Parameters &p, const DomainBounds *bounds,
                     const std::vector<double> &x, std::optional<double> temperature, std::optional<double> pressure,
                     std::size_t row, std::size_t phase, bool validate_composition) {
    const auto n = p.component_count();
    if (validate_composition &&
        (x.size() != n || std::any_of(x.begin(), x.end(), [](double v) { return !(std::isfinite(v) && v >= 0); }) ||
         std::abs(std::accumulate(x.begin(), x.end(), 0.) - 1) > policy::COMPOSITION_SUM_TOLERANCE.value))
        reject("outside_domains requires phase mole fractions summing to one");
    if (!bounds) return;
    for (const auto &b : bounds->values) {
        const auto q = b.quantity;
        auto value = q == Q::Temperature ? temperature : pressure;
        if (q <= Q::IonMoleFraction) {
            const auto amount = [&](std::size_t i) {
                return x[phase * n + i];
            };
            const bool fraction = q == Q::IonMoleFraction;
            if (!fraction && (amount(b.solvent) <= 0 ||
                              std::none_of(b.solutes.begin(), b.solutes.end(), [&](auto i) { return amount(i) > 0; })))
                continue;
            double sum = 0;
            if (q == Q::SoluteMolality)
                sum = amount(b.solutes.front());
            else
                for (std::size_t i = 0; i < n; ++i) {
                    const double z = p.charge_number[i];
                    if (z) sum += amount(i) * (fraction ? 1. : 0.5 * z * z);
                }
            value = fraction ? sum : sum / (amount(b.solvent) * p.molar_mass_kg_per_mol[b.solvent]);
        }
        const bool below = b.limit == DomainLimit::Minimum;
        if (value && (below ? *value < b.bound : *value > b.bound))
            result.push_back({b.packet, b.domain_id, domain_axes[std::size_t(q)].name, below ? "below" : "above",
                              b.unit, b.solute, *value, b.bound, row, phase});
    }
}
} // namespace epcsaft
