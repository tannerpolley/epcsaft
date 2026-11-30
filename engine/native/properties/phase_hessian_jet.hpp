// Issue #360 B. Multi-seed version of the fixed-temperature site recurrence.
#pragma once

namespace epcsaft::detail {
HelmholtzDerivatives phase_jet_dispatch(bool second, bool dynamic, double temperature, double volume,
    const std::vector<double>& amounts, const Parameters& parameters, const SegmentGeometry<double>& geometry,
    const std::vector<double>& composition, const std::vector<std::size_t>& coordinates,
    const std::vector<double>& sites, const AssociationJacobian& factorization,
    double site_residual, bool retain_site_sensitivity);
}
