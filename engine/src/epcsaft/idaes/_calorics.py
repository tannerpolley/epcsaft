"""Total phase calorics on the same pressure chart as density and enthalpy."""

from typing import Any

from .. import _core

_ROWS = _core.caloric_asl_rows()


def _caloric(b: Any, p: str, name: str) -> Any:
    phase = b.params.get_phase(p)
    function = b.component(f"_gibbs_property_{p}" if name == "molar_gibbs" else f"_caloric_property_{p}")
    return phase.config.equation_of_state._bulk_row(b, p, _ROWS[name], function)


class CaloricProperties:
    @staticmethod
    def entr_mol_phase(b: Any, p: str) -> Any:
        return _caloric(b, p, "molar_entropy")

    @staticmethod
    def cp_mol_phase(b: Any, p: str) -> Any:
        return _caloric(b, p, "isobaric_heat_capacity")

    @staticmethod
    def cv_mol_phase(b: Any, p: str) -> Any:
        return _caloric(b, p, "isochoric_heat_capacity")

    @staticmethod
    def gibbs_mol_phase(b: Any, p: str) -> Any:
        return _caloric(b, p, "molar_gibbs")
