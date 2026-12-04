"""Input declarations for a fixed-pressure lithium carbonate, water and CO2 flash."""

from pathlib import Path
import json
from math import log, radians, sin

from epcsaft import Mixture, Parameters, equilibrium as eq

HERE = Path(__file__).parent
W, LI, C, GAS, B, H, OH, NA, K, CL = (
    "water",
    "lithium-cation",
    "carbonate-anion",
    "carbon-dioxide",
    "bicarbonate-anion",
    "hydronium-cation",
    "hydroxide-anion",
    "sodium-cation",
    "potassium-cation",
    "chloride-anion",
)
SOLID_VOLUME = (
    8.35884 * 4.97375 * 6.19377 * sin(radians(114.789)) * 1e-30 * 6.02214076e23 / 4
)


def case(
    temperature,
    pressure,
    *,
    co2=3.0,
    carbonate=2.0,
    nacl=0.0,
    kcl=0.0,
    reactive=True,
    dry_gas=False,
    interaction=None,
    extended_temperature=False,
):
    """Feed amounts in mol per kg initial water, pressure in Pa and temperature in K."""
    feed = {LI: 2 * carbonate, C: carbonate}
    ratios = {LI: 2.0, C: 1.0}
    reactions = []
    if reactive:
        feed[GAS] = co2
        ratios.update({GAS: 1.0, B: 1.0, OH: 1.0, H: 2.0})
        for row in json.loads((HERE / "reactions.json").read_text()):
            law = row["correlation"]
            if extended_temperature and row["name"] == "R2":
                # Amine reaction_constant_manifest.csv, Edwards via Baygi, raw x scale.
                law = dict(
                    a=231.465 - 36.7816 * log(313.15),
                    b=-12092.10,
                    c=-36.7816,
                    d=0.0,
                    reference_temperature=313.15,
                    temperature_min=273.15,
                    temperature_max=498.15,
                    standard_state_id="aqueous-mole-fraction-infinite-dilution-water-v1",
                )
                row["reference"]["source_basis"] = "RawMoleFractionInfiniteDilution"
            reactions.append(
                eq.Reaction(
                    row["stoichiometry"],
                    name=row["name"],
                    correlation=eq.ReactionLogPolynomial(
                        *(
                            law[k]
                            for k in (
                                "a",
                                "b",
                                "c",
                                "d",
                                "reference_temperature",
                                "temperature_min",
                                "temperature_max",
                                "standard_state_id",
                            )
                        )
                    ),
                    reference=eq.ReactionReference(
                        getattr(
                            eq.ReferenceSourceBasis, row["reference"]["source_basis"]
                        ),
                        None,
                    ),
                )
            )
    for cation, molality in ((NA, nacl), (K, kcl)):
        if molality:
            feed[cation] = molality
            ratios[cation] = 1.0
            feed[CL] = feed.get(CL, 0.0) + molality
            ratios[CL] = ratios.get(CL, 0.0) + 1.0
    species = [W, *ratios]
    document = json.loads((HERE / "parameters.json").read_text())
    if interaction is not None:
        pair = next(
            pair
            for pair in document["pairs"]
            if {pair["component_id_a"], pair["component_id_b"]} == {LI, B}
        )
        pair["coefficients"][0]["value"]["magnitude"] = interaction
    params = Parameters.from_mapping(document, components=species)
    phases = [eq.Phase("L", kind="liquid", support=species)]
    if reactive:
        phases.append(
            eq.Phase("V", kind="vapor", support=[GAS] if dry_gas else [W, GAS])
        )
    solid = eq.Solid(
        "Li2CO3",
        formula={LI: 2.0, C: 1.0},
        amount=eq.Free(),
        molar_volume_m3_per_mol=SOLID_VOLUME,
        reference=eq.ReactionReference(
            eq.ReferenceSourceBasis.CommonMolalityInfiniteDilution, 101325.0
        ),
        correlation=eq.ReactionLogPolynomial(
            -8.405220544566362,
            503.0941627432669,
            0.0,
            0.0,
            343.15,
            283.15,
            368.15 if extended_temperature else 363.15,
            "molality-infinite-dilution",
        ),
    )
    problem = eq.Problem(
        T=temperature,
        P=pressure,
        phases=phases,
        solids=[solid],
        reactions=reactions,
        feed=eq.Molalities(feed, solvent=(W,), solvent_mass_kg=1.0),
        neutral_reference=eq.NeutralReference(
            solvent=W, solute_molality_ratios=ratios, standard_molality_mol_per_kg=1.0
        ),
    )
    return Mixture(params), problem
