#pragma once

#include "equilibrium/gibbs_minimizer.hpp"

#include <IpTNLP.hpp>

namespace epcsaft::equilibrium {

EPC_API Retry retry_after(Attempt, const CompiledSystem&, bool non_error, bool fatal, Ipopt::SolverReturn, TopologyEvent, core::Stop, Candidate);

class GibbsMinimizer final : public Ipopt::TNLP {
public:
    EPC_API GibbsMinimizer(const CompiledSystem& compiled, std::vector<double> start,
                   core::Scope* scope = nullptr, const DriverLimits* limits = nullptr, bool physical_amounts = false,
                   std::optional<std::pair<std::size_t, double>> log_packing_lower_bound = {},
                   SpinodalWorkspace* spinodal = nullptr);
    EPC_API ~GibbsMinimizer() override;
    EPC_API bool get_nlp_info(Ipopt::Index& n, Ipopt::Index& m,
                      Ipopt::Index& nnz_jac_g, Ipopt::Index& nnz_h_lag,
                      IndexStyleEnum& index_style) override;
    bool get_bounds_info(Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
                         Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u) override;
    bool get_starting_point(Ipopt::Index n, bool init_x, Ipopt::Number* x,
                            bool init_z, Ipopt::Number* z_L, Ipopt::Number* z_U,
                            Ipopt::Index m, bool init_lambda, Ipopt::Number* lambda) override;
    EPC_API bool eval_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
                Ipopt::Number& value) override;
    EPC_API bool eval_grad_f(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
                     Ipopt::Number* grad_f) override;
    EPC_API bool eval_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
                Ipopt::Index m, Ipopt::Number* g) override;
    EPC_API bool eval_jac_g(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
                    Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow,
                    Ipopt::Index* jCol, Ipopt::Number* values) override;
    EPC_API bool eval_h(Ipopt::Index n, const Ipopt::Number* x, bool new_x,
                Ipopt::Number obj_factor, Ipopt::Index m, const Ipopt::Number* lambda,
                bool new_lambda, Ipopt::Index nele_hess, Ipopt::Index* iRow,
                Ipopt::Index* jCol, Ipopt::Number* values) override;
    bool intermediate_callback(Ipopt::AlgorithmMode mode, Ipopt::Index iter,
                                Ipopt::Number obj_value, Ipopt::Number inf_pr,
                                Ipopt::Number inf_du, Ipopt::Number mu,
                                Ipopt::Number d_norm, Ipopt::Number regularization_size,
                                Ipopt::Number alpha_du, Ipopt::Number alpha_pr,
                                Ipopt::Index ls_trials, const Ipopt::IpoptData* ip_data,
                                Ipopt::IpoptCalculatedQuantities* ip_cq) override;
    void finalize_solution(Ipopt::SolverReturn status, Ipopt::Index n,
                           const Ipopt::Number* x, const Ipopt::Number* z_L,
                           const Ipopt::Number* z_U, Ipopt::Index m,
                           const Ipopt::Number* g, const Ipopt::Number* lambda,
                           Ipopt::Number objective,
                           const Ipopt::IpoptData* ip_data,
                           Ipopt::IpoptCalculatedQuantities* ip_cq) override;

    bool initialize_warm(const OptimizerState&, double cap, bool predicted);
    bool physical_bounds(std::vector<double>& lower, std::vector<double>& upper);
    std::shared_ptr<const OptimizerState> optimizer_state() const { return endpoint_; }
    const std::vector<double>& solution() const noexcept { return solution_; }
    const std::vector<double>& constraint_multipliers() const noexcept {
        return constraint_multipliers_;
    }
    // Ipopt's lower-bound multipliers at the endpoint, per physical column of the extensive objective.
    const std::vector<double>& lower_multipliers() const noexcept { return lower_multipliers_; }
    const std::optional<PhasePoint>& last_prepared() const noexcept { return prepared_; }
    const std::optional<PointEvaluation>& last_rows() const noexcept { return rows_; }
    std::vector<double> last_classified() const { return rows_ && prepared_ ? compiled_.classified_residuals(*prepared_, rows_->values) : std::vector<double>{}; }
    Ipopt::SolverReturn status() const noexcept { return status_; }
    std::size_t iterations() const noexcept { return iterations_; }
    std::size_t evaluations() const noexcept { return evaluations_; }
    std::size_t hessian_calls() const noexcept { return hessian_calls_; }
    std::size_t prepared_points() const noexcept { return prepared_points_; }  // distinct callback points

    double regularization_size() const noexcept { return regularization_size_; }
    const std::optional<std::string>& step_rule_error() const noexcept { return step_rule_error_; }
    bool amount_limited() const { return !amount_columns_.empty(); }
    void begin_ipopt() { observations_.ipopt_diagnostics.emplace(); }
    void finish_ipopt(int initialized, int returned, bool predicted, bool physical) noexcept {
        auto& d = *observations_.ipopt_diagnostics;
        d.initialization_return = initialized; d.application_return = returned;
        d.warm_initialized = warm_; d.predicted = predicted; d.physical_amounts = physical;
    }
    void publish_observations(EquilibriumResult& result) const { observations_.report_observations(result); }
    void rethrow_callback_defects() const {
        if (callback_defect_) std::rethrow_exception(callback_defect_);
    }

private:
    std::vector<std::size_t> constraint_rows_;
    // One latest-point phase evaluation per solve; every derived quantity is cached
    // with it and invalidated when the callback point changes.
    void retain_callback_failure(const std::exception& error, const char* operation) {
        if (dynamic_cast<const BudgetExhausted*>(&error)) return;
        if (!callback_defect_ && driver_defect(error)) callback_defect_ = std::current_exception();
        if (const auto* reference = dynamic_cast<const ReferenceUnavailable*>(&error); reference && reference->pressure_floor)
            observations_.reference_pressure_floor = true;
        core::retain_failure(observations_.first_numerical_failure, error, operation);
    }
    template <typename Evaluate> bool evaluate_callback(const Ipopt::Number* x, const char* operation, const Evaluate&);
    bool step_admitted(const Ipopt::Number* x);
    const PhasePoint& prepared(Ipopt::Index n, const Ipopt::Number* x, bool hessian = false);
    const PointEvaluation& rows_at(Ipopt::Index n, const Ipopt::Number* x);

    const CompiledSystem& compiled_;
    SpinodalWorkspace* spinodal_;
    std::vector<double> start_, lower_multipliers_, warm_lower_, warm_upper_, warm_lambda_;
    std::shared_ptr<const OptimizerState> endpoint_;
    bool warm_ = false, restored_ = false;

    std::optional<PhasePoint> prepared_;
    std::optional<PointEvaluation> rows_;
    std::optional<std::vector<double>> objective_hessian_;
    std::optional<std::vector<double>> constraint_hessian_;
    std::vector<double> callback_point_, constraint_hessian_multipliers_;
    StageWork observations_;
    std::exception_ptr callback_defect_;
    std::vector<double> solution_;
    std::vector<double> constraint_multipliers_;
    Ipopt::SolverReturn status_ = Ipopt::UNASSIGNED;
    std::size_t iterations_ = 0;
    std::size_t evaluations_ = 0;
    std::size_t hessian_calls_ = 0;
    std::size_t prepared_points_ = 0;
    core::Scope* scope_ = nullptr;
    double regularization_size_ = 0.0;
    const DriverLimits* limits_ = nullptr;
    std::optional<std::pair<std::size_t, double>> log_packing_lower_bound_;
    std::size_t consumed_before_ = limits_ ? limits_->consumed : 0;  // the earlier stages' iterations
    std::vector<double> base_, lower_, z_lower_, z_upper_;
    std::vector<std::size_t> amount_columns_;  // the free phase amounts
    std::vector<double> chart_;  // per-column unit of the TNLP coordinates: physical = chart_ * TNLP
    std::optional<std::string> step_rule_error_;
};

}  // namespace epcsaft::equilibrium
