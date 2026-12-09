#include "equilibrium/dense_kkt_solver.hpp"
#include "equilibrium/ipopt.hpp"

#include <IpAlgBuilder.hpp>
#include <IpTNLPAdapter.hpp>
#include <IpTSymLinearSolver.hpp>
#include <IpTSymScalingMethod.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace epcsaft::equilibrium {
namespace {
constexpr char lower = 'L';
constexpr auto lapack_max = std::numeric_limits<lapack::Int>::max();

class DenseKktAlgorithm final : public Ipopt::AlgorithmBuilder {
public:
    Ipopt::SmartPtr<Ipopt::SymLinearSolver> SymLinearSolverFactory(const Ipopt::Journalist&,
        const Ipopt::OptionsList&, const std::string&) override {
        solver = new DenseKktSolver;
        return new Ipopt::TSymLinearSolver(solver, nullptr);
    }

    Ipopt::SmartPtr<DenseKktSolver> solver;
};
}

Ipopt::ApplicationReturnStatus optimize_dense_kkt(Ipopt::IpoptApplication& app,
    const Ipopt::SmartPtr<Ipopt::TNLP>& nlp, core::Scope& scope) {
    const Ipopt::SmartPtr<DenseKktAlgorithm> dense = new DenseKktAlgorithm;
    Ipopt::SmartPtr<Ipopt::AlgorithmBuilder> builder = dense;
    const Ipopt::SmartPtr<Ipopt::NLP> adapted = new Ipopt::TNLPAdapter(nlp, app.Jnlst());
    const auto status = app.OptimizeNLP(adapted, builder);
    if (Ipopt::IsValid(dense->solver)) {
        const auto& work = dense->solver->work();
        scope.probe("dense_kkt_factorizations", {double(work.factorizations), double(work.dimension)});
    }
    return status;
}

bool DenseKktSolver::InitializeImpl(const Ipopt::OptionsList&, const std::string&) {
    factored_ = false;
    return true;
}

Ipopt::ESymSolverStatus DenseKktSolver::InitializeStructure(Ipopt::Index dim, Ipopt::Index nonzeros,
    const Ipopt::Index* rows, const Ipopt::Index* cols) {
    factored_ = false;
    if (dim <= 0 || dim > lapack_max || nonzeros < 0) return Ipopt::SYMSOLVER_FATAL_ERROR;
    const auto width = static_cast<std::size_t>(dim);
    if (width > factors_.max_size() / width) return Ipopt::SYMSOLVER_FATAL_ERROR;
    for (Ipopt::Index i = 0; i < nonzeros; ++i)
        if (cols[i] < 1 || rows[i] < cols[i] || rows[i] > dim) return Ipopt::SYMSOLVER_FATAL_ERROR;
    dim_ = static_cast<lapack::Int>(dim);
    values_.resize(nonzeros);
    factors_.resize(width * width);
    pivots_.resize(width);
    scale_.resize(width);

    constexpr lapack::Int query = -1;
    lapack::Int info = 0;
    double optimal = 0.0;
    lapack::dsytrf_(&lower, &dim_, factors_.data(), &dim_, pivots_.data(), &optimal, &query, &info, 1);
    if (info != 0 || !(optimal >= 1.0 && optimal <= lapack_max)) return Ipopt::SYMSOLVER_FATAL_ERROR;
    workspace_.resize(static_cast<lapack::Int>(optimal));
    return Ipopt::SYMSOLVER_SUCCESS;
}

Ipopt::ESymSolverStatus DenseKktSolver::check_pivot_blocks(double floor) {
    const auto width = static_cast<std::size_t>(dim_);
    negatives_ = 0;
    for (std::size_t i = 0; i < width;) {
        const double a = factors_[i * width + i];
        if (pivots_[i] > 0) {
            if (!std::isfinite(a)) return Ipopt::SYMSOLVER_FATAL_ERROR;
            if (std::abs(a) <= floor) return Ipopt::SYMSOLVER_SINGULAR;
            negatives_ += a < 0.0;
            ++i;
            continue;
        }
        if (pivots_[i] == 0 || i + 1 == width || pivots_[i] != pivots_[i + 1])
            return Ipopt::SYMSOLVER_FATAL_ERROR;

        const double b = factors_[i * width + i + 1];
        const double c = factors_[(i + 1) * (width + 1)];
        if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(c)) return Ipopt::SYMSOLVER_FATAL_ERROR;
        const double magnitude = std::max({std::abs(a), std::abs(b), std::abs(c)});
        if (magnitude <= floor) return Ipopt::SYMSOLVER_SINGULAR;
        const double u = a / magnitude, v = b / magnitude, w = c / magnitude;
        // The smaller |eigenvalue| is |det(D)| / ||D||_2. Avoid subtracting the two spectral scales.
        const double norm = std::abs((u + w) / 2) + std::hypot((u - w) / 2, v);
        const double least = std::abs(std::fma(u, w, -v * v)) / norm;
        if (least <= floor / magnitude) return Ipopt::SYMSOLVER_SINGULAR;
        ++negatives_;  // A Bunch–Kaufman 2x2 pivot has one negative eigenvalue.
        i += 2;
    }
    return Ipopt::SYMSOLVER_SUCCESS;
}

Ipopt::ESymSolverStatus DenseKktSolver::factor(const Ipopt::Index* rows, const Ipopt::Index* cols) {
    const auto width = static_cast<std::size_t>(dim_);
    std::fill(factors_.begin(), factors_.end(), 0.0);
    for (std::size_t i = 0; i < values_.size(); ++i)
        factors_[(cols[i] - 1) * width + rows[i] - 1] += values_[i];

    std::fill(scale_.begin(), scale_.end(), 0.0);
    for (std::size_t j = 0; j < width; ++j) for (std::size_t i = j; i < width; ++i) {
        const double magnitude = std::abs(factors_[j * width + i]);
        if (!std::isfinite(magnitude)) return Ipopt::SYMSOLVER_FATAL_ERROR;
        scale_[i] = std::max(scale_[i], magnitude);
        scale_[j] = std::max(scale_[j], magnitude);
    }
    for (auto& s : scale_) {
        if (s == 0.0) return Ipopt::SYMSOLVER_SINGULAR;
        s = 1.0 / std::sqrt(s);
    }
    double maximum = 0.0;
    for (std::size_t j = 0; j < width; ++j) for (std::size_t i = j; i < width; ++i) {
        auto& entry = factors_[j * width + i];
        entry = (entry * scale_[i]) * scale_[j];
        maximum = std::max(maximum, std::abs(entry));
    }

    const auto length = static_cast<lapack::Int>(workspace_.size());
    lapack::Int info = 0;
    ++work_.factorizations;
    work_.dimension = std::max<Ipopt::Index>(work_.dimension, dim_);
    lapack::dsytrf_(&lower, &dim_, factors_.data(), &dim_, pivots_.data(), workspace_.data(), &length, &info, 1);
    if (info > 0) return Ipopt::SYMSOLVER_SINGULAR;
    if (info < 0) return Ipopt::SYMSOLVER_FATAL_ERROR;
    return check_pivot_blocks(dim_ * std::numeric_limits<double>::epsilon() * maximum);
}

Ipopt::ESymSolverStatus DenseKktSolver::MultiSolve(bool new_matrix, const Ipopt::Index* rows,
    const Ipopt::Index* cols, Ipopt::Index nrhs, Ipopt::Number* rhs, bool check_inertia, Ipopt::Index expected_negatives) {
    if (nrhs < 0 || nrhs > lapack_max) return Ipopt::SYMSOLVER_FATAL_ERROR;
    if (new_matrix) {
        factored_ = false;
        if (const auto status = factor(rows, cols); status != Ipopt::SYMSOLVER_SUCCESS) return status;
        factored_ = true;
    }
    if (!factored_) return Ipopt::SYMSOLVER_FATAL_ERROR;
    if (check_inertia && negatives_ != expected_negatives) return Ipopt::SYMSOLVER_WRONG_INERTIA;
    if (nrhs == 0) return Ipopt::SYMSOLVER_SUCCESS;

    const auto count = static_cast<lapack::Int>(nrhs);
    const auto scale_rhs = [&] {
        for (Ipopt::Index j = 0; j < nrhs; ++j)
            for (std::size_t i = 0; i < scale_.size(); ++i)
                rhs[j * scale_.size() + i] *= scale_[i];
    };
    scale_rhs();
    lapack::Int info = 0;
    lapack::dsytrs_(&lower, &dim_, &count, factors_.data(), &dim_, pivots_.data(), rhs, &dim_, &info, 1);
    if (info != 0) return Ipopt::SYMSOLVER_FATAL_ERROR;
    scale_rhs();
    return Ipopt::SYMSOLVER_SUCCESS;
}
}  // namespace epcsaft::equilibrium
