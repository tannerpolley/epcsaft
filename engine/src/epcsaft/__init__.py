"""Declare fluid models and read native thermodynamic results.

Temperatures are in K, pressures in Pa and molar densities in mol/m³.
Caloric state energies use J/mol; residual Helmholtz energies divided by RT
are dimensionless. Equilibrium amounts use mol.
Dimensionless logarithms use the natural logarithm unless named ``log10``.
``Mixture`` and ``Pure`` own state evaluation; ``equilibrium`` declares
phase and reaction problems, and ``regression`` declares parameter estimation.
Native result types and exceptions are re-exported from ``_core``.
"""

import logging
import os
import sys
from importlib.metadata import version
from pathlib import Path

__version__ = version("epcsaft")

_dll_directories: list[object] = []
if sys.platform == "win32":
    _conda_directories = (Path(prefix) / "Library" / "bin" for prefix in dict.fromkeys((sys.prefix, sys.base_prefix)))
    for _directory in (Path(__file__).resolve().parent, *_conda_directories):
        if _directory.is_dir():
            _dll_directories.append(os.add_dll_directory(str(_directory)))

from . import _core  # noqa: E402 -- Windows DLL directories must be registered before native imports.
from . import association_schemes, polymers  # noqa: E402
from .eos import (  # noqa: E402
    ActiveParameter,
    DenseDensityActions,
    DensePressureActions,
    ThermodynamicFactor,
    DensityActionDirection,
    DensityBranch,
    DensityDiagnosticRequest,
    DensityDiagnostics,
    DensityPathologyReport,
    EosError,
    DensityStructureError,
    DerivativeOrder,
    GAS_CONSTANT_J_PER_MOL_K,
    IdealCorrelation,
    IdealDIPPR107,
    IdealOscillatorSum,
    IdealScaledPolynomial,
    IdealInterval,
    IdealNASA7,
    IdealNASA9,
    IdealPolynomial,
    IdealShomate,
    Mixture,
    ParameterActionDirection,
    ParameterFamily,
    PressureActionDirection,
    PropertyActionBatch,
    PropertyActionDiagnostics,
    PropertyActionResult,
    PropertyActionStatus,
    PropertyObservable,
    Pure,
    State,
    StateBatch,
    Superancillary,
    StateStatus,
    DensityPressureClosure,
    DensityPressureWitness,
    LogFugacityTerms,
    VirialCoefficientActions,
    VirialCoefficients,
    VirialParameterColumn,
    VirialParameterStatus,
    ThermochemistryPacket,
    ThermochemistryRecord,
    ThermochemistryStatus,
    FormationReference,
    CaloricBasis,
    CaloricQuantity,
)
from .interfacial import planar_interface  # noqa: E402
from .packet_lookup import find_packets, installed_packet_root  # noqa: E402
from .parameters import DomainWarning, OutsideDomain, ParameterError, Parameters  # noqa: E402
from .reference import MixingProperties, MixingQuantity, MixingStatus, SechenovStatus  # noqa: E402
from .reference import Activity, OsmoticPressureStatus, Reference, SolventActivity  # noqa: E402
from .state_point import StatePoint, StatePointError  # noqa: E402
from ._log import log as _log  # noqa: E402
from ._results import bind_results as _bind_results  # noqa: E402

_bind_results()

ReactionThermochemistry = _core.ReactionThermochemistry
reaction_thermochemistry_density = _core.reaction_thermochemistry_density

Stop = _core.Stop
WorkLimit = _core.WorkLimit
Convergence = _core.Convergence
ConvergenceError = _core.ConvergenceError
tolerances = _core.tolerances
DeclarationError = _core.DeclarationError
IonicReferenceBackground = _core.IonicReferenceBackground


def trace(diagnostics: bool | None = None, ipopt_log: str | None = None, ipopt_print_level: int | None = None) -> _core.Capture:
    """Capture native spans and events, and optionally an Ipopt log, inside a ``with`` block.

    Parameters
    ----------
    diagnostics : bool, optional
        Record detailed observations as well as work spans (default: no).
    ipopt_log : str, optional
        Absolute path of a file receiving every Ipopt run in the block (default: none).
        Ignored when ``EPCSAFT_IPOPT_OPTIONS_FILE`` is set to a nonempty path; in that
        case the options file's own ``output_file`` setting governs logging.
    ipopt_print_level : int, optional
        Ipopt journal level of that file (J_MAIN is capped at 5). Default: 12 when the
        ``epcsaft`` logger is enabled for DEBUG, else 5 (one summary line per iteration).

    Returns
    -------
    capture : Capture
        Context manager; read ``spans``, ``events`` and ``trace`` after it closes.

    Notes
    -----
    Capture is diagnostic and changes derivative work (ALG-TERMINATION); the
    ``epcsaft`` logger itself never opens one.
    """
    if ipopt_print_level is None:
        ipopt_print_level = 12 if _log.isEnabledFor(logging.DEBUG) else 5
    return _core.Capture(bool(diagnostics), ipopt_log or "", ipopt_print_level)


def provenance() -> tuple[Path, str] | tuple[str, bool] | tuple[str, str]:
    """Identify the installed Engine and the source used by its editable build.

    Returns
    -------
    identity : tuple
        For an editable install, the Git commit string and a Boolean stating
        whether ``engine/`` has no uncommitted or untracked files. For a local
        wheel that still exists, its ``Path`` and the SHA-256 digest of its
        current bytes. For a remote archive with a recorded SHA-256 digest,
        its URL string and that digest. Otherwise, ``conda:<version>`` when
        a matching conda package record exists, or ``installed:<version>``
        for other installs, paired with the SHA-256 digest of the UTF-8
        distribution RECORD text or the native extension bytes if absent.

    Raises
    ------
    importlib.metadata.PackageNotFoundError
        The ``epcsaft`` distribution metadata is unavailable.
    subprocess.CalledProcessError
        Git cannot read the editable checkout's commit or working tree.

    Notes
    -----
    Native edits require an explicit editable rebuild. Direct URL data
    comes from ``direct_url.json``. Malformed JSON and file read errors propagate.
    """
    import hashlib
    import json
    import subprocess
    from importlib import metadata
    from urllib.parse import urlparse
    from urllib.request import url2pathname
    dist = metadata.distribution("epcsaft")
    direct = json.loads(dist.read_text("direct_url.json") or "{}")
    if direct.get("dir_info", {}).get("editable"):
        git = ["git", "-C", str(Path(__file__).resolve().parents[2])]
        commit, changes = (subprocess.run([*git, *args], capture_output=True, text=True, check=True).stdout
                           for args in (["rev-parse", "HEAD"], ["status", "--porcelain", "--", "."]))
        return commit.strip(), not changes
    url = direct.get("url", "")
    if url.startswith("file:"):
        path = Path(url2pathname(urlparse(url).path)).resolve()
        if path.suffix == ".whl" and path.is_file():
            return path, hashlib.sha256(path.read_bytes()).hexdigest()
    elif url:
        archive_info = direct.get("archive_info")
        hashes = archive_info.get("hashes") if isinstance(archive_info, dict) else None
        archive_sha256 = hashes.get("sha256") if isinstance(hashes, dict) else None
        if isinstance(archive_sha256, str) and archive_sha256:
            return url, archive_sha256

    record = dist.read_text("RECORD")
    content = record.encode("utf-8") if record is not None else Path(_core.__file__).read_bytes()
    conda_record = (Path(sys.prefix) / "conda-meta").glob(f"epcsaft-{__version__}-*.json")
    origin = "conda" if next(conda_record, None) is not None else "installed"
    return f"{origin}:{__version__}", hashlib.sha256(content).hexdigest()

__all__ = (
    "planar_interface",
    "ActiveParameter",
    "Activity",
    "Convergence",
    "ConvergenceError",
    "DeclarationError",
    "IonicReferenceBackground",
    "DenseDensityActions",
    "DensePressureActions",
    "ThermodynamicFactor",
    "DensityActionDirection",
    "DensityBranch",
    "DensityDiagnosticRequest",
    "DensityDiagnostics",
    "DensityPathologyReport",
    "EosError",
    "DensityStructureError",
    "DerivativeOrder",
    "GAS_CONSTANT_J_PER_MOL_K",
    "IdealCorrelation",
    "IdealDIPPR107",
    "IdealOscillatorSum",
    "IdealScaledPolynomial",
    "IdealInterval",
    "IdealNASA7",
    "IdealNASA9",
    "IdealPolynomial",
    "IdealShomate",
    "Mixture",
    "DomainWarning",
    "OutsideDomain",
    "ParameterActionDirection",
    "ParameterError",
    "ParameterFamily",
    "Parameters",
    "PressureActionDirection",
    "PropertyActionBatch",
    "PropertyActionDiagnostics",
    "PropertyActionResult",
    "PropertyActionStatus",
    "PropertyObservable",
    "Pure",
    "MixingProperties",
    "MixingQuantity",
    "MixingStatus",
    "SechenovStatus",
    "OsmoticPressureStatus",
    "Reference",
    "SolventActivity",
    "State",
    "StateBatch", "Superancillary",
    "StatePoint",
    "StatePointError",
    "StateStatus",
    "DensityPressureClosure",
    "DensityPressureWitness",
    "LogFugacityTerms",
    "VirialCoefficientActions",
    "VirialCoefficients",
    "VirialParameterColumn",
    "VirialParameterStatus",
    "Stop",
    "WorkLimit",
    "ThermochemistryPacket",
    "ThermochemistryRecord",
    "ThermochemistryStatus",
    "FormationReference",
    "CaloricBasis",
    "CaloricQuantity",
    "ReactionThermochemistry",
    "reaction_thermochemistry_density",
    "association_schemes",
    "polymers",
    "find_packets",
    "installed_packet_root",
    "provenance",
    "tolerances",
    "trace",
)
