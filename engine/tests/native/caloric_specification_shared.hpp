#pragma once
#include "equilibrium_checks_shared.hpp"

// The issue-224 caloric and critical-envelope checks share the recorded comparison and the
// derivative ladder.
namespace caloric_specification_checks {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using namespace equilibrium_checks;
inline void compare(const std::string& id, double actual, double reference, double scale, double tolerance,
                    const std::string& inputs = "") {
    const bool volume = id.rfind("TV/", 0) == 0 || id.rfind("UV/", 0) == 0;
    const double error = std::abs(actual-reference)/scale;
    recording_support::compare_custom(id, "caloric-specification", "SI", actual, reference, "positive quantity scale",
        std::isfinite(error)&&error<=tolerance, volume ? "Paterson2023/Clapeyron0.6.29" : "issue-224",
        recording_support::fields({inputs,recording_support::field("scale",scale),
            recording_support::field("error",error),recording_support::field("criterion",tolerance)}));
}
inline void ladder(const CompiledSystem& c,const std::vector<double>& y,const std::vector<double>& scale,const std::string& id,
                   const std::vector<double>& objectives={0.,0.5,1.}, double hessian_tolerance=1e-5) {
    const std::size_t n=y.size(),m=c.rows.size();
    std::vector<std::vector<double>> weights(1,std::vector<double>(m));
    for(std::size_t j=0;j<m;++j)weights[0][j]=(j%2?-1:1)*(0.3+0.07*j);
    for(std::size_t r=0;r<m;++r)if(c.rows[r].kind>=RowKind::Enthalpy){weights.emplace_back(m,0.);weights.back()[r]=1;}
    recording_support::observe(id+"/F5/point", "callback-coordinates", "chart", y[c.primal_size-1], std::nullopt,
        "off-solution-chart",
        recording_support::fields({recording_support::field("point",y),recording_support::field("feed_mol",c.problem.feed.values)}));
    const auto J=c.jacobian(y);std::vector<std::vector<double>> H;
    for(const auto& w:weights)H.push_back(c.hessian(y,w));  // feasibility objective is constant for every factor
    const std::size_t sets=weights.size()*objectives.size();
    for(std::size_t column=0;column<n;++column) {
        std::vector<double> bestJ(m,1e100),previous_change(sets,0),largest(sets,0),noise(sets,0);
        std::vector<std::vector<double>> bestH(sets,std::vector<double>(n,1e100)),previousH(sets);std::vector<bool> refinement(sets,false);
        std::vector<std::array<double,2>> atJ(m);std::vector<std::vector<std::array<double,2>>> atH(sets,std::vector<std::array<double,2>>(n));  // exact, reference at the best step
        for(int rung=0;rung<5;++rung) {
            const double step=std::ldexp(0.002,-rung)*scale[column];auto plus=y,minus=y;plus[column]+=step;minus[column]-=step;
            const auto fp=c.evaluate(plus).values,fm=c.evaluate(minus).values;
            for(std::size_t row=0;row<m;++row) {
                const double exact=J[row*n+column]*scale[column],ref=(fp[row]-fm[row])/(2*step)*scale[column];
                const double error=std::abs(exact-ref)/std::max(1.,std::abs(ref));
                if(error<bestJ[row]){bestJ[row]=error;atJ[row]={exact,ref};}
            }
            for(std::size_t k=0;k<sets;++k) {
                const auto& w=weights[k/objectives.size()];const double objective=objectives[k%objectives.size()];
                const auto gp=weighted_gradient(c,plus,w,objective),gm=weighted_gradient(c,minus,w,objective);
                double change=0,floor=0;std::vector<double> refs(n);
                for(std::size_t row=0;row<n;++row) {
                    refs[row]=(gp[row]-gm[row])/(2*step);const double factor=scale[row]*scale[column];
                    const double exact=H[k/objectives.size()][row*n+column]*factor,error=std::abs(exact-refs[row]*factor)/std::max(1.,std::abs(refs[row]*factor));
                    if(error<bestH[k][row]){bestH[k][row]=error;atH[k][row]={exact,refs[row]*factor};}
                    if(rung)change=std::max(change,std::abs(refs[row]-previousH[k][row])*factor);
                    floor=std::max(floor,std::numeric_limits<double>::epsilon()*(std::abs(gp[row])+std::abs(gm[row]))*factor/step);
                }
                if(rung) {
                    largest[k]=std::max(largest[k],change);noise[k]=std::max(noise[k],floor);
                    const double ratio=change?previous_change[k]/change:0;
                    if(rung>1&&change>32*floor&&ratio>3.5&&ratio<4.5)refinement[k]=true;
                    previous_change[k]=change;
                }
                previousH[k]=refs;
            }
        }
        const auto entry=[&](const std::array<double,2>& at) {
            return recording_support::fields({recording_support::field("exact",at[0]),recording_support::field("reference",at[1]),recording_support::field("coordinate_scale",scale[column])});
        };
        for(std::size_t row=0;row<m;++row)compare(id+"/F5/J/"+std::to_string(column)+"/"+std::to_string(row),bestJ[row],0,1,1e-6,entry(atJ[row]));
        for(std::size_t k=0;k<sets;++k) {
            const std::string label=id+"/F5/H/"+std::to_string(k/objectives.size())+"/"+std::to_string(objectives[k%objectives.size()])+"/"+std::to_string(column);
            for(std::size_t row=0;row<n;++row)compare(label+"/"+std::to_string(row),bestH[k][row],0,1,hessian_tolerance,entry(atH[k][row]));
            recording_support::observe(label+"/refinement", "second-order-refinement", "chart", largest[k], noise[k],
                "centered-refinement",
                recording_support::fields({recording_support::field("refined",refinement[k]?1:0)}));
            CHECK(refinement[k]||largest[k]<=32*noise[k]);
        }
    }
}
}  // namespace caloric_specification_checks

namespace caloric_specification_checks {
inline double total(const HelmholtzModel& m, const EquilibriumResult& r, bool h) {
    double value=0; const std::size_t c=m.parameters().component_count();
    for(std::size_t p=0;p<r.phase_count;++p) {
        std::vector<double> x(r.mole_fractions.begin()+p*c,r.mole_fractions.begin()+(p+1)*c);
        const auto s=m.state(*r.temperature,r.molar_densities[p],x);
        value+=r.amounts[p]*(h?*s.caloric(epcsaft::PropertyObservable::TotalEnthalpy):*s.caloric(epcsaft::PropertyObservable::TotalEntropy));
    }
    return value;
}

inline EquilibriumProblem binary() {
    auto p=equilibrium_support::flash(2); p.phases.push_back(equilibrium_support::phase("V",PhaseKind::Vapor));
    p.temperature=FreeValue::fixed(180);p.pressure=FreeValue::fixed(1e6);p.solver_options.values[epcsaft::policy::row] = 1e-11;
    return p;
}

inline SolvedStateActionDirection direction(const CompiledSystem& c) {
    return {0,0,std::vector<double>(c.n_feed.size()),std::vector<double>(c.model->active_parameters().size())};
}

inline double action(const CompiledSystem& c,const EquilibriumResult& r,const std::vector<SolvedStateActionDirection>& d,
                     SolvedStateObservableKind kind=SolvedStateObservableKind::Temperature) {
    const auto batch=solved_state_actions(c,r,{{{kind}},d});
    const auto& value=batch.results[0];
    if(!value.action) throw std::runtime_error("PH/PS action unavailable: "+value.diagnostic_message.value_or("no diagnostic"));
    // Numbered within the running case, so a row's id does not depend on which cases ran before it.
    static const char* numbered_case=nullptr;static std::size_t call=0;
    if(numbered_case!=recording_support::active_test_id()) {numbered_case=recording_support::active_test_id();call=0;}
    recording_support::observe("PH4/action-call-"+std::to_string(++call),
        kind==SolvedStateObservableKind::SystemEnthalpy?"system-enthalpy-action":"solved-temperature-action",
        value.unit.c_str(), *value.action, std::nullopt, "implicit-exact-action",
        recording_support::fields({recording_support::field("order",d.size()),recording_support::field("T_K",*r.temperature),
            recording_support::field("P_Pa",*r.pressure),recording_support::field("condition",batch.diagnostics.condition_estimate.value_or(0)),
            recording_support::field("backward_error",batch.diagnostics.maximum_linear_residual.value_or(0)),
            recording_support::field("energy_order",batch.diagnostics.maximum_energy_order)}));
    return *value.action;
}

inline double volume(const EquilibriumResult& r) {
    double v=0;for(std::size_t p=0;p<r.phase_count;++p)v+=r.amounts[p]/r.molar_densities[p];return v;
}
}
