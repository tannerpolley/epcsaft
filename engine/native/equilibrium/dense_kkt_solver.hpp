#pragma once

#include <IpSparseSymLinearSolverInterface.hpp>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace epcsaft::equilibrium {
namespace lapack {
using Int = std::int32_t;

// LP64 Fortran interface, including the trailing length of UPLO.
extern "C" {
void dsytrf_(const char*, const Int*, double*, const Int*, Int*, double*, const Int*, Int*, std::size_t);
void dsytrs_(const char*, const Int*, const Int*, const double*, const Int*, const Int*, double*, const Int*, Int*, std::size_t);
}
}

struct DenseKktWork {
    std::size_t factorizations = 0;
    Ipopt::Index dimension = 0;
};

class DenseKktSolver final : public Ipopt::SparseSymLinearSolverInterface {
public:
    bool InitializeImpl(const Ipopt::OptionsList&, const std::string&) override;
    Ipopt::ESymSolverStatus InitializeStructure(Ipopt::Index dim, Ipopt::Index nonzeros,
        const Ipopt::Index* rows, const Ipopt::Index* cols) override;
    Ipopt::Number* GetValuesArrayPtr() override { return values_.data(); }
    Ipopt::ESymSolverStatus MultiSolve(bool new_matrix, const Ipopt::Index* rows, const Ipopt::Index* cols,
        Ipopt::Index nrhs, Ipopt::Number* rhs, bool check_inertia, Ipopt::Index expected_negatives) override;

    EMatrixFormat MatrixFormat() const override { return Triplet_Format; }
    bool ProvidesInertia() const override { return true; }
    bool IncreaseQuality() override { return false; }
    Ipopt::Index NumberOfNegEVals() const override { return negatives_; }
    const DenseKktWork& work() const noexcept { return work_; }

private:
    Ipopt::ESymSolverStatus factor(const Ipopt::Index* rows, const Ipopt::Index* cols);
    Ipopt::ESymSolverStatus check_pivot_blocks(double floor);

    DenseKktWork work_;
    lapack::Int dim_ = 0;
    std::vector<double> values_, factors_, scale_, workspace_;
    std::vector<lapack::Int> pivots_;
    Ipopt::Index negatives_ = 0;
    bool factored_ = false;
};
}  // namespace epcsaft::equilibrium
