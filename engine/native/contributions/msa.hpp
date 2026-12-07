#pragma once

#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "core/trace.hpp"

#include <algorithm>
#include <stdexcept>
#include <vector>

namespace epcsaft {

enum class MsaEvaluation { Initial, Residual, Slope, Energy };

template <typename Scalar>
Scalar msa_ion_volume(const Scalar& n, const Scalar& diameter) {
    return n * diameter * diameter * diameter;
}

template <typename Scalar>
struct MsaMoments final {
    Scalar denominator = Scalar(2.0 / PI), packing{}, coupling{}, q{}, q_gamma{}, h_moment{}, charge_square{}, energy{};
};

// The input sequence is the Bjerrum length followed by (number density, diameter, valence) for each ion.
// Only the contact denominator changes during screening iterations on one input chart.
template <typename Scalar>
class MsaIons {
    struct Ion {
        Scalar n, d, z, volume, charge_diameter, charge_square, inverse_contact;
    };
    std::vector<Ion> ions_;
    Scalar packing_{};
    Scalar charge_square_{};

public:
    explicit MsaIons(const std::vector<Scalar>& inputs) : ions_(inputs.size() / 3) {
        for (std::size_t i = 1; i < inputs.size(); i += 3) {
            const auto& n = inputs[i];
            const auto& d = inputs[i + 1];
            const auto& z = inputs[i + 2];
            auto& ion = ions_[i / 3];
            ion = {n, d, z, msa_ion_volume(n, d), n * z * d, n * z * z, {}};
            packing_ += ion.volume;
            charge_square_ += ion.charge_square;
        }
    }

    // EqIDs primitive_msa_auxiliaries, primitive_msa_screening, primitive_msa_helmholtz
    template <MsaEvaluation evaluation, bool ZeroScreening = false>
    MsaMoments<Scalar> moments(const Scalar& gamma) {
        MsaMoments<Scalar> m;
        m.packing = packing_;
        if constexpr (evaluation == MsaEvaluation::Initial) m.charge_square = charge_square_;
        for (auto& ion : ions_) {
            ion.inverse_contact = ZeroScreening ? Scalar(1.0) : Scalar(1.0) / (Scalar(1.0) + gamma * ion.d);
            m.denominator += ion.volume * ion.inverse_contact;
            m.coupling += ion.charge_diameter * ion.inverse_contact;
            if constexpr (evaluation == MsaEvaluation::Energy) m.energy += ion.charge_square * ion.inverse_contact;
        }
        m.denominator -= packing_ / Scalar(3.0);
        m.coupling /= m.denominator;
        if constexpr (evaluation == MsaEvaluation::Energy) {
            m.energy = gamma * m.energy + m.denominator * m.coupling * m.coupling;
        } else {
            Scalar moment{};
            for (const auto& ion : ions_) {
                const Scalar effective = (ion.z - m.coupling * ion.d * ion.d) * ion.inverse_contact;
                const Scalar q = ion.n * effective * effective;
                m.q += q;
                if constexpr (evaluation == MsaEvaluation::Slope) {
                    m.h_moment += ion.n * effective * ion.d * ion.d * ion.inverse_contact;
                    moment += q * ion.d * ion.inverse_contact;
                }
            }
            if constexpr (evaluation == MsaEvaluation::Slope)
                m.q_gamma = Scalar(2.0) * (m.h_moment * m.h_moment / m.denominator - moment);
        }
        return m;
    }
};

template <MsaEvaluation evaluation, typename Scalar>
MsaMoments<Scalar> msa_moments(const Scalar& gamma, const std::vector<Scalar>& inputs) {
    return MsaIons<Scalar>(inputs).template moments<evaluation>(gamma);
}

template <typename Scalar>
Scalar solve_msa_gamma(const std::vector<Scalar>& inputs, Scalar& slope) {
    core::Scope scope("msa_screening");
    if (!(inputs.front() > 0.0) || !all_finite(inputs))
        throw std::domain_error("MSA requires finite inputs and a positive Bjerrum length");
    for (std::size_t i = 1; i < inputs.size(); i += 3)
        if (inputs[i] < 0.0 || !(inputs[i + 1] > 0.0))
            throw std::domain_error("MSA requires nonnegative ion densities and positive contact diameters");
    MsaIons<Scalar> ions(inputs);
    const auto initial = ions.template moments<MsaEvaluation::Initial, true>(Scalar(0.0));
    if (!(initial.packing < Scalar(6.0 / PI)))
        throw std::domain_error("MSA ion packing requires positive Delta");
    const Scalar scale = scalar_sqrt(Scalar(PI) * inputs.front());
    Scalar lo = 0.0, hi = scale * scalar_sqrt(initial.q);
    if (!(hi > 0.0) || !wide_math::isfinite(hi))
        throw std::domain_error("MSA requires a finite positive screening bracket");
    Scalar gamma = std::min(hi, scale * scalar_sqrt(initial.charge_square));
    const auto maximum = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);
    const auto& target = policy::DENSITY_ROOT_RESIDUAL;
    double relative_residual = 0.0;
    std::size_t evaluations = 0;
    while (evaluations < maximum) {
        ++evaluations;
        const auto m = ions.template moments<MsaEvaluation::Slope>(gamma);
        const Scalar root_q = scalar_sqrt(m.q);
        slope = Scalar(1.0) - scale * m.q_gamma / (Scalar(2.0) * root_q);
        const Scalar residual = gamma - scale * root_q;
        relative_residual = static_cast<double>(wide_math::abs(residual) / gamma);
        if (relative_residual <= target.value || !std::isfinite(relative_residual) || evaluations == maximum) break;
        if (residual > 0.0) hi = gamma;
        else lo = gamma;
        const Scalar next = gamma - residual / slope;
        gamma = lo < next && next < hi ? next : lo + (hi - lo) / Scalar(2.0);
    }
    if (!scope.on() && relative_residual <= target.value) return gamma;
    core::Convergence record;
    record.stop = core::classify(relative_residual, target, std::nullopt, std::nullopt, evaluations == maximum);
    record.cause = "MSA screening";
    record.residual = relative_residual;
    record.iterations = evaluations - 1;
    record.evaluations = evaluations;
    record.criterion = std::make_shared<const policy::Tolerance>(target);
    scope.finish(record);
    if (record.stop != core::Stop::converged) throw core::ConvergenceFailure(record);
    return gamma;
}

template <typename Scalar>
Scalar solve_msa_gamma(const std::vector<Scalar>& inputs) {
    Scalar slope;
    return solve_msa_gamma(inputs, slope);
}

template <typename Scalar>
Scalar msa_gamma(const std::vector<Scalar>& inputs);

template <std::size_t N, typename Base, bool SolveCenter = false>
void msa_gamma_coefficients(const std::vector<Taylor<N, Base>>& inputs, Taylor<N, Base>& gamma,
                           std::size_t first, std::size_t last) {
    std::vector<Base> central;
    central.reserve(inputs.size());
    for (const auto& input : inputs) central.push_back(input.c[0]);
    Base slope;
    if constexpr (SolveCenter && (std::is_floating_point_v<Base> || std::is_same_v<Base, WiderScalar>)) {
        gamma.c[0] = solve_msa_gamma(central, slope);
    } else {
        if constexpr (SolveCenter) gamma.c[0] = msa_gamma(central);
        const auto m = msa_moments<MsaEvaluation::Slope>(gamma.c[0], central);
        slope = Base(1.0) - scalar_sqrt(Base(PI) * central.front()) * m.q_gamma / (Base(2.0) * scalar_sqrt(m.q));
    }
    MsaIons<Taylor<N, Base>> ions(inputs);
    const auto scale = scalar_sqrt(Taylor<N, Base>(PI) * inputs.front());
    for (std::size_t k = first; k <= last; ++k) {
        const auto m = ions.template moments<MsaEvaluation::Residual>(gamma);
        gamma.c[k] = -(gamma - scale * scalar_sqrt(m.q)).c[k] / slope;
    }
}

template <typename Scalar>
Scalar msa_gamma(const std::vector<Scalar>& inputs) {
    if constexpr (is_taylor<Scalar>) {
        Scalar gamma;
        constexpr auto gamma_order = std::tuple_size_v<decltype(gamma.c)> - 1;
        msa_gamma_coefficients<gamma_order, typename decltype(gamma.c)::value_type, true>(inputs, gamma, 1, gamma_order);
        return gamma;
    } else if constexpr (std::is_floating_point_v<Scalar> || std::is_same_v<Scalar, WiderScalar>) {
        return solve_msa_gamma(inputs);
    } else {
        throw std::logic_error("MSA screening requires the native Taylor or double CppAD scalar");
    }
}

template <typename Scalar>
// EqID: primitive_msa_helmholtz
Scalar msa_helmholtz_density(const Scalar& gamma, const std::vector<Scalar>& inputs) {
    return -inputs.front() * msa_moments<MsaEvaluation::Energy>(gamma, inputs).energy + gamma * gamma * gamma / Scalar(3.0 * PI);
}


class MsaScreeningAtomic final : public CppAD::atomic_four<double> {
    template <std::size_t N = 0, typename Operation>
    static bool at_order(std::size_t order, const Operation& run) {
        if (order == N) {
            run(std::integral_constant<std::size_t, N>{});
            return true;
        }
        if constexpr (N < 5) return at_order<N + 1>(order, run);
        return false;
    }

    template <std::size_t N, typename Base>
    static std::vector<Taylor<N, Base>> series(const CppAD::vector<Base>& x) {
        constexpr std::size_t width = N + 1;
        std::vector<Taylor<N, Base>> result(x.size() / width);
        for (std::size_t i = 0; i < result.size(); ++i)
            for (std::size_t k = 0; k < width; ++k) result[i].c[k] = x[i * width + k];
        return result;
    }

    template <typename Base>
    bool forward_coefficients(std::size_t low, std::size_t up, const CppAD::vector<Base>& x, CppAD::vector<Base>& y) {
        if constexpr (std::is_same_v<Base, double>) {
            if (low == 0 && up > 0) return at_order(up, [&](auto order) {
                const auto gamma = msa_gamma(series<order>(x));
                std::copy(gamma.c.begin(), gamma.c.end(), y.begin());
            });
        }
        if (low == 0) {
            std::vector<Base> central;
            for (std::size_t i = 0; i < x.size(); i += up + 1) central.push_back(x[i]);
            if constexpr (std::is_same_v<Base, double>) y[0] = solve_msa_gamma(central);
            else {
                std::vector<Base> value(1);
                (*this)(central, value);
                y[0] = value[0];
            }
        }
        if (up == 0) return true;
        const std::size_t first = std::max(std::size_t{1}, low);
        return at_order(up, [&](auto order) {
            Taylor<order, Base> gamma;
            for (std::size_t k = 0; k < first; ++k) gamma.c[k] = y[k];
            msa_gamma_coefficients(series<order>(x), gamma, first, up);
            for (std::size_t k = first; k <= up; ++k) y[k] = gamma.c[k];
        });
    }

public:
    MsaScreeningAtomic() : atomic_four("msa_screening") {}

    bool for_type(std::size_t, const CppAD::vector<CppAD::ad_type_enum>& x,
                  CppAD::vector<CppAD::ad_type_enum>& y) override {
        y[0] = *std::max_element(x.begin(), x.end());
        return true;
    }

    bool rev_depend(std::size_t, const CppAD::vector<bool>&, CppAD::vector<bool>& x,
                    const CppAD::vector<bool>& y) override {
        for (std::size_t i = 0; i < x.size(); ++i) x[i] = y[0];
        return true;
    }

    bool forward(std::size_t, const CppAD::vector<bool>&, std::size_t low, std::size_t up,
                 const CppAD::vector<double>& x, CppAD::vector<double>& y) override {
        return forward_coefficients(low, up, x, y);
    }

    bool forward(std::size_t, const CppAD::vector<bool>&, std::size_t low, std::size_t up,
                 const CppAD::vector<CppAD::AD<double>>& x, CppAD::vector<CppAD::AD<double>>& y) override {
        return forward_coefficients(low, up, x, y);
    }

    bool reverse(std::size_t, const CppAD::vector<bool>& selected, std::size_t up, const CppAD::vector<double>& x,
                 const CppAD::vector<double>& y, CppAD::vector<double>& dx, const CppAD::vector<double>& dy) override {
        return at_order(up, [&](auto order) {
            using Series = Taylor<order>;
            const auto inputs = series<order>(x);
            const auto gamma = series<order>(y).front();
            const auto m = msa_moments<MsaEvaluation::Slope>(gamma, inputs);
            const Series rhs = scalar_sqrt(PI * inputs[0]) * scalar_sqrt(m.q);
            // Transpose the Taylor convolution of -R_q/R_gamma with the input variations.
            const Series factor = PI / (2.0 * rhs - PI * inputs[0] * m.q_gamma);
            const auto pullback = [&](std::size_t i, const Series& tangent) {
                for (std::size_t k = 0; k <= up; ++k) {
                    double coefficient = 0.0;
                    if (selected[i])
                        for (std::size_t j = k; j <= up; ++j) coefficient += dy[j] * tangent.c[j - k];
                    dx[i * (up + 1) + k] = coefficient;
                }
            };
            pullback(0, factor * m.q);
            const Series dielectric = factor * inputs[0];
            const Series coupling = 2.0 * m.h_moment / m.denominator;
            for (std::size_t i = 1; i < inputs.size(); i += 3) {
                const Series& n = inputs[i];
                const Series& d = inputs[i + 1];
                const Series& z = inputs[i + 2];
                const Series h = 1.0 + gamma * d;
                const Series e = (z - m.coupling * d * d) / h;
                const Series qn = e * e - coupling * d * (z / h - m.coupling * d * d * (1.0 / h - 1.0 / 3.0));
                const Series qd = n * (-2.0 * e * (gamma * e + 2.0 * m.coupling * d) / h
                    - coupling * (z / (h * h) - m.coupling * d * d * (3.0 / h - gamma * d / (h * h) - 1.0)));
                const Series qz = n * (2.0 * e - coupling * d) / h;
                pullback(i, dielectric * qn);
                pullback(i + 1, dielectric * qd);
                pullback(i + 2, dielectric * qz);
            }
        });
    }
};

inline MsaScreeningAtomic& msa_screening_atomic() {
    // CppAD keeps the registration for the lifetime of the parallel runtime.
    static auto* const atomic = new MsaScreeningAtomic;
    return *atomic;
}

inline CppAD::AD<double> msa_gamma(const std::vector<CppAD::AD<double>>& inputs) {
    std::vector<CppAD::AD<double>> result(1);
    msa_screening_atomic()(inputs, result);
    return result.front();
}

}  // namespace epcsaft
