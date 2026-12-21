"""Permanent dependency and release coverage checks."""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import audit_wheel
import release_assembly


@pytest.mark.parametrize("edge", ["epcsaft-oracle v0.0.0", "epcsaft-py migration", "solver-adapter"])
def test_locked_production_graph(monkeypatch, edge):
    def graph(cmd, **kwargs):
        assert cmd[:3] == ["cargo", "tree", "--locked"]
        assert {"epcsaft-py", "epcsaft-asl", "extension-module", "normal,build"} <= set(cmd)
        return edge

    monkeypatch.setattr(audit_wheel.subprocess, "check_output", graph)
    with pytest.raises(ValueError, match="forbidden migration"):
        audit_wheel.audit_dependencies()


def test_distribution_matrix():
    assert set(release_assembly.PYTHONS.values()) == {"3.12", "3.13", "3.14"}
    assert set(release_assembly.PLATFORMS) == {
        "manylinux_2_28_x86_64", "manylinux_2_28_aarch64", "macosx_arm64", "macosx_x86_64", "win_amd64",
    }
    assert set(release_assembly.CONDA) == {"linux-64", "osx-arm64", "osx-64", "win-64"}


# Regression suites whose measurements and refusal witnesses survived cutover.
NATIVE = {
    "regression_association_site_checks",
    "regression_bootstrap_checks",
    "regression_capped_addition_checks",
    "regression_checks",
    "regression_design_checks",
    "regression_f1_j1_checks",
    "regression_global_checks",
    "regression_j2_inventory_checks",
    "regression_loss_prior_checks",
    "regression_measurement_checks",
    "regression_observation_kinds_checks",
    "regression_pareto_checks",
    "regression_profile_checks",
    "regression_reaction_checks",
    "regression_reuse_checks",
    "regression_stability_checks",
}
PYTHON = {
    "test_bootstrap",
    "test_bulk_relative_permittivity",
    "test_dense_affine",
    "test_design",
    "test_fit",
    "test_global_fit",
    "test_loss_prior",
    "test_measurements",
    "test_multipole_coordinates",
    "test_neutral_saturation_fit",
    "test_observation_kinds",
    "test_pareto",
    "test_permittivity_coordinates",
    "test_polar_coordinates",
    "test_profile",
    "test_reaction_constants",
    "test_reactive_lle",
    "test_stability",
    "test_temperature_laws",
    "test_thermoml",
    "test_worker_processes",
}


def test_regression_coverage():
    engine = Path(__file__).resolve().parents[2] / "engine"
    native = {p.stem for p in (engine / "rust/crates/epcsaft-fit/tests").glob("*.rs")
              if "#[test]" in p.read_text()}
    python = {p.stem for p in (engine / "tests/regression").glob("test_*.py")
              if "def test_" in p.read_text()}
    assert not NATIVE - native
    assert not PYTHON - python
