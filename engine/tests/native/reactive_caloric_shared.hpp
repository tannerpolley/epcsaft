#pragma once
#include "binary128_support.hpp"
#include "equilibrium_checks_shared.hpp"

// S2 and the reactive-caloric checks share the frozen Gibbs contraction and the scalar ladder.
namespace reactive_caloric_checks {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using binary128_support::Quantity;

inline double gibbs_contraction(const ReferenceCalorics& ref,std::size_t component,
                               std::size_t a,std::size_t b,std::optional<std::size_t> parameter,
                               std::optional<std::size_t> second=std::nullopt) {
    for(const auto& term:ref.gibbs) if(term.temperature_order==a&&term.pressure_order==b&&term.parameter==parameter&&term.second_parameter==second) {
        if(term.column.status!=SolvedStateActionStatus::Available) throw std::runtime_error(term.column.message);
        return term.column.values.at(component);
    }
    throw std::runtime_error("missing frozen Gibbs contraction");
}

struct OracleOutsideChart : std::runtime_error { using std::runtime_error::runtime_error; };
inline bool scalar_ladder(const std::string& id,const Quantity& q,double exact,double step,const std::string& inputs,
                          double relative,const std::function<double(double)>& centered) {
    auto evaluate=[&](double h)->std::optional<double> {
        try { return centered(h); }
        catch(const OracleOutsideChart& error) {
            const auto key=id+"/outside-chart/"+recording_support::number(h);
            recording_support::observe(key, q.name.c_str(), q.unit.c_str(), exact, std::nullopt,
                "native-independent-value-difference",
                recording_support::fields({inputs,recording_support::field("requested_step",h),
                    recording_support::field("resolved",0),recording_support::field("cause",error.what())}));
            return std::nullopt;
        }
    };
    auto coarse_value=evaluate(step);bool good=false;
    for(std::size_t rung=0;rung<6;++rung) {
        const double h=std::ldexp(step,-int(rung+1));const auto fine_value=evaluate(h);
        if(!coarse_value||!fine_value) {coarse_value=fine_value;continue;}
        const double coarse=*coarse_value,fine=*fine_value,rich=(4*fine-coarse)/3,refinement=std::abs(fine-coarse)/3;
        const double sigma=std::abs(exact),target=q.atol+relative*std::max(std::abs(rich),sigma);
        const bool resolved=refinement<=target/4;good=resolved&&std::abs(exact-rich)<=target;
        const auto row=recording_support::fields({inputs,recording_support::field("coarse_step",2*h),recording_support::field("fine_step",h),
            recording_support::field("D_h",coarse),recording_support::field("D_h2",fine),recording_support::field("Richardson",rich),
            recording_support::field("refinement",refinement),recording_support::field("sigma",sigma),recording_support::field("target",target),
            recording_support::field("error",std::abs(exact-rich)),recording_support::field("error_over_target",std::abs(exact-rich)/target),
            recording_support::field("resolved",resolved)});
        const auto key=id+"/rung-"+std::to_string(rung);
        if(!resolved&&rung<5) recording_support::observe(key, q.name.c_str(), q.unit.c_str(), exact, rich,
            "native-independent-value-difference", row);
        else recording_support::compare_custom(key, q.name.c_str(), q.unit.c_str(), exact, rich,
            "abs(exact-R)<=atol+relative*max(abs(R),sigma) && refinement<=target/4", good,
            "native-independent-value-difference", row);
        if(resolved) break;coarse_value=fine_value;
    }
    return good;
}

}  // namespace reactive_caloric_checks

namespace reactive_caloric_checks {
struct Case {
    std::string name;
    Parameters parameters;
    std::vector<ActiveParameter> active;
    ThermochemistryRecord records;
    EquilibriumProblem problem;
    bool ionic = false;
};

inline Case input(bool ionic, bool fixed, bool unreactive = false) {
    Case c;
    c.ionic = ionic;
    c.name = unreactive ? "U" : std::string(ionic ? "I" : "E") + (fixed ? "-fix" : "-sys");
    c.parameters = ionic ? properties_support::aqueous_electrolyte() : properties_support::parameters(2);
    if (!ionic) {
        c.parameters.segment_count = {1.6069, 1.6069};
        c.parameters.sigma_constant = {3.5206, 3.5206};
        c.parameters.dispersion_energy_over_k = {191.42, 191.42};
        c.parameters.molar_mass_kg_per_mol = {0.03007, 0.03007};
    }
    c.active = {{ParameterFamily::DispersionEnergyOverK, {0}}};
    if (!ionic) c.active.push_back({ParameterFamily::DispersionEnergyOverK, {1}});
    c.records.standard_pressure = 1e5;
    c.records.component_intervals.resize(ionic ? 3 : 2);
    c.records.component_intervals[0] = {{200.0, ionic ? 500.0 : 400.0, true, true,
        {ionic ? IdealPolynomial{{33.59}, 298.15, -241826.0, 188.83}
               : IdealPolynomial{{52.0, 0.12}, 300.0, 0.0, 0.0}, 1e5}}};
    if (unreactive) c.records.component_intervals[1] = c.records.component_intervals[0];
    c.problem = equilibrium_support::flash(ionic ? 3 : 2);
    c.problem.temperature = FreeValue::fixed(ionic ? 298.15 : 260.0);
    c.problem.pressure = FreeValue::fixed(ionic ? 1e5 : 3e6);
    c.problem.feed.values = ionic ? std::vector<double>{1.0, 1e-6, 1e-6} : std::vector<double>{2.0, 0.2};
    c.problem.source_reference = NeutralReferenceDeclaration{0,
        ionic ? std::vector<double>{0.0, 1.0, 1.0} : std::vector<double>{0.0, 1.0}, 1.0};
    if (!unreactive) c.problem.reactions = {{ionic ? "H2O=Na++Cl-" : "2A=B",
        ionic ? std::vector<double>{-1.0, 1.0, 1.0} : std::vector<double>{-2.0, 1.0},
        std::nullopt, std::nullopt,
        ionic ? ReactionLogPolynomial{std::log(1e-8), 0, 0, 0, 298.15, 250, 350, "analytic-source"}
              : ReactionLogPolynomial{std::log(0.3), 200, 3, -0.004, 300, 250, 350, "analytic-source"},
        ReactionReference{fixed ? std::optional<double>(ionic ? 2e5 : 5e6) : std::nullopt,
            ionic ? ReferenceSourceBasis::CommonMolalityInfiniteDilution
                  : ReferenceSourceBasis::RawMoleFractionInfiniteDilution}}};
    return c;
}

inline bool compare(const std::string& id,const Quantity& q,double exact,double reference,
                    const std::string& inputs,double rtol,const char* method="native-identity") {
    const double target=q.atol+rtol*std::abs(reference);
    const bool good=std::isfinite(exact)&&std::isfinite(reference)&&std::abs(exact-reference)<=target;
    recording_support::compare_custom(id, q.name.c_str(), q.unit.c_str(), exact, reference,
        "abs(exact-reference)<=atol+rtol*abs(reference)", good, method,
        recording_support::fields({inputs,recording_support::field("target",target),recording_support::field("error",std::abs(exact-reference)),
            recording_support::field("error_over_target",std::abs(exact-reference)/target)}));
    return good;
}
}
