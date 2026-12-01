"""Dissolution constants from pitzer.dat in phreeqpython 1.6.2.

Appelo (2015), doi:10.1016/j.apgeochem.2014.11.007, gives the PHREEQC
coefficient convention in Table 2. Activities use a common molality
infinite-dilution ion standard and the pure-liquid water standard.
"""
import csv
import math
from pathlib import Path

from epcsaft.equilibrium import ReactionLogPolynomial, ReactionReference, ReferenceSourceBasis
from tests.native_inputs import HALITE_P, HALITE_T

LN10 = math.log(10)
REFERENCE = ReactionReference(ReferenceSourceBasis.CommonMolalityInfiniteDilution, HALITE_P)


def ln_k(coefficients: tuple[float, float, float, float, float, float], temperature: float) -> float:
    a1, a2, a3, a4, a5, a6 = coefficients
    return LN10 * (a1 + a2 * temperature + a3 / temperature + a4 * math.log10(temperature)
                   + a5 / temperature**2 + a6 * temperature**2)


def dissolution_law(coefficients: tuple[float, float, float, float, float, float],
                    temperature_interval: tuple[float, float]) -> ReactionLogPolynomial:
    a1, a2, a3, a4, a5, a6 = coefficients
    return ReactionLogPolynomial(
        LN10 * a1 + a4 * math.log(HALITE_T), LN10 * a3, a4, LN10 * a2,
        HALITE_T, *temperature_interval, "molality-infinite-dilution", LN10 * a5, LN10 * a6,
    )


def phreeqc_rows(case: str) -> list[dict[str, str]]:
    with Path(__file__).with_name("phreeqc_solid_liquid.csv").open() as stream:
        return [row for row in csv.DictReader(stream) if row["case"] == case]
