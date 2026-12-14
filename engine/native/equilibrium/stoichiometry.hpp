#pragma once
#include "core/export.hpp"
#include "core/exact_zero_dot.hpp"

#include "equilibrium/problem.hpp"

#include <cstddef>
#include <map>
#include <optional>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace epcsaft::equilibrium {

CompiledSystem compile_reaction_relaxed_split(const HelmholtzModel&, const EquilibriumProblem&);

using core::exact_zero_dot;
void validate_reaction_set(std::size_t, const std::vector<ReactionSpec>&);
bool conserves_charge(const std::vector<int>&, const std::vector<double>&);
void admit_snapshot(const PhaseSnapshot&, const std::vector<int>&, const Parameters*);
bool same_problem_state(const EquilibriumProblem&, const EquilibriumProblem&);
bool same_solved_problem(const EquilibriumProblem&, const EquilibriumProblem&);
bool same_stability_options(const StabilityOptions&, const StabilityOptions&);
std::vector<double> reconstruct_conserved_functional(std::vector<double> candidate,
    const std::vector<ReactionSpec>& reactions);
void restrict_inventory_balances(CompiledSystem& compiled, const std::vector<bool>& active);
// The problem's reactions with each referenced one replaced by its central reference reaction at T and P.
std::vector<ReactionSpec> central_reference_reactions(
    const HelmholtzModel& model, const EquilibriumProblem& request, double temperature, double pressure,
    std::vector<NeutralReferenceReactionDiagnostic>& diagnostics, const ReferenceJets& jets,
    const std::vector<NeutralReferenceReactionDiagnostic>* fixed_pressure = nullptr, bool consumed_center = false);

EPC_API std::vector<double> resolve_feed(
    const HelmholtzModel& model, const FeedSpec& feed
);

EPC_API std::vector<double> resolve_feed(const IdealMoleFraction& model, const FeedSpec& feed);

using SaltMolalities = std::map<std::string, std::pair<std::map<std::size_t, int>, double>>;
EPC_API std::vector<double> salt_solute_molalities(
    const HelmholtzModel& model, std::size_t solvent, const SaltMolalities& salts);

std::vector<std::vector<double>> balance_basis(
    std::size_t components, const std::vector<ReactionSpec>& reactions, CompiledSystem* observations = nullptr
);

enum class InventoryStatus { Optimal, DependentPresent, Infeasible, Unbounded, NumericalFailure };
const char* inventory_cause(InventoryStatus);

struct Assemblage {
    InventoryStatus status;
    std::vector<double> amounts;
};
// Moiety columns in declaration order, present first. Costs are supplied for already admitted entrants only.
Assemblage frozen_assemblage(const std::vector<double>& balance,
    const std::vector<std::vector<double>>& columns, const std::vector<double>& entering_cost);

InventoryStatus reduce_solid_face(CompiledSystem&, std::vector<double>& point,
    const std::vector<std::size_t>& indices, EquilibriumResult&);
Assemblage solid_donor_transfer(const CompiledSystem&, const PhasePoint&,
    const std::vector<std::size_t>& entrants, const std::vector<double>& costs);

struct DonorTransfer {
    InventoryStatus status;
    double capacity;
    std::vector<std::vector<double>> per_mole;  // t_p / epsilon, empty for unchanged phases
};
DonorTransfer donor_transfer(const CompiledSystem&, const PhasePoint&, const std::vector<double>& trial);

// series[k][i] is d^k g_i / dT^k of the minimum-norm standard state (one gauge for every
// order) or of a supplied constant vector; order <= 3. A supplied vector must satisfy the
// reaction targets at this temperature by the inferred-vector criterion.
std::vector<std::vector<double>> standard_state_series(
    double temperature, std::size_t components,
    const std::vector<ReactionSpec>& reactions,
    const std::vector<double>& supplied, std::size_t order, const ThermochemistryRecord* thermochemistry = nullptr,
    std::vector<std::vector<double>>* inverse_map = nullptr, CompiledSystem* observations = nullptr
);

// standard_state_series(T, C, reactions with affinity targets `values`, {}, 0).front(): the same validation, solve and
// consistency refusal, so the same bits, with the stoichiometric matrix factored once and kept for later columns.
struct StandardStateFactor;
class SpeciesSlopeMap final {
public:
    SpeciesSlopeMap(double temperature, std::size_t components, std::vector<ReactionSpec> reactions);
    std::vector<double> operator()(const std::vector<double>& values);
private:
    std::size_t components_;
    std::vector<std::string> labels_;
    std::shared_ptr<const StandardStateFactor> factor_;
};

// series[k][r] is d^k t_r / dT^k of the reaction target t_r = nu_r . g in J/mol:
// affinity, -R T ln K, or -R T ln K(T) from the P3 correlation on the EOS density basis.
EPC_API std::vector<std::vector<double>> reaction_target_series(
    double temperature, const std::vector<ReactionSpec>& reactions, std::size_t order,
    const ThermochemistryRecord* thermochemistry = nullptr, const std::string& standard_state_id = EOS_STANDARD_STATE_ID
);

// A constant supplied Gibbs vector admits no temperature-dependent reaction target: the first
// reaction whose |T^k t^(k)|, k = 1..3, exceeds sqrt(eps) max(1, |t|), if any.
std::optional<std::size_t> thermal_reference_missing(
    double temperature, const std::vector<ReactionSpec>& reactions, const std::vector<double>& supplied, const ThermochemistryRecord* thermochemistry = nullptr
);

// True when the declared reaction space conserves total moles: rank([B; e]) == rank(B).
bool conserves_total_moles(const std::vector<std::vector<double>>& basis);

// participant[i]: species i has a nonzero coefficient in a declared reaction. With the fed species
// it forms ALG-STABILITY's U.
std::vector<bool> reaction_participants(std::size_t components, const std::vector<ReactionSpec>& reactions);

bool admit_phase_supports(const std::vector<PhaseSpec>& phases, const std::vector<int>& z,
    const std::vector<bool>& required, std::vector<bool>& covered);

// ALG-EQUILIBRIUM phase support: an omitted support is the candidates, zero-charge only in a vapor;
// a declared support is sorted and refused (core::DeclarationError) if empty, repeated, out of range,
// or, in a vapor, holding a charged component outside DensityTemperature permittivity.
std::vector<std::size_t> resolve_support(const PhaseSpec& phase, const std::vector<std::size_t>& candidates,
    const std::vector<int>& z, const Parameters* parameters = nullptr);

EPC_API std::vector<double> matvec(
    const std::vector<std::vector<double>>& matrix,
    const std::vector<double>& vector
);

template <typename Base>
Base sum(const std::vector<Base>& values) {
    return std::accumulate(values.begin(), values.end(), Base(0));
}

EPC_API std::size_t reaction_rank(
    std::size_t components, const std::vector<ReactionSpec>& reactions
);

std::string reaction_name(const ReactionSpec& reaction, std::size_t index);

bool all_numeric(const std::vector<double>& values);

}  // namespace epcsaft::equilibrium
