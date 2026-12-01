"""Regenerate phreeqc_solid_liquid.csv from an unpacked phreeqpython 1.6.2 wheel.

python phreeqc_solid_liquid.py /path/to/unpacked-wheel/phreeqpython > phreeqc_solid_liquid.csv
"""
import csv
import hashlib
from pathlib import Path
from runpy import run_path
import sys

DATABASE_SHA256 = "eb5051704fad461c4e5325721afc7b9025fad7c2906f72ed48ae182aa2c1a5c9"


def main(package: Path) -> None:
    database = package / "database" / "pitzer.dat"
    assert hashlib.sha256(database.read_bytes()).hexdigest() == DATABASE_SHA256
    phreeqc = run_path(str(package / "viphreeqc.py"))["VIPhreeqc"]
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("case", "package", "database", "database_sha256", "temperature_K", "pressure_atm",
                     "NaCl_feed_mol_per_kg", "CaCO3_feed_mol", "Na2SO4_feed_mol_per_kg",
                     "pH_MacInnes", "ionic_strength_mol_per_kg", "Ca_mol_per_kg",
                     "CO2_mol_per_kg", "Na2SO4_mol_per_kg", "calcite_SI", "mirabilite_SI", "thenardite_SI",
                     "log10_K_calcite", "log10_K_water", "log10_K_carbonate_hydrolysis",
                     "log10_K_mirabilite", "log10_K_thenardite"))

    for salt in (0, 1):
        engine = phreeqc()
        engine.load_database(str(database))
        engine.run_string(f"""
PITZER
    -macinnes true
SOLUTION 1
    temp 25
    pressure 1
    units mol/kgw
    -water 1
    Na {salt}
    Cl {salt}
EQUILIBRIUM_PHASES 1
    Calcite 0 0.001
SELECTED_OUTPUT
    -reset false
    -high_precision true
    -pH true
    -ionic_strength true
    -molalities Ca+2 CO2
    -saturation_indices Calcite
USER_PUNCH
    -headings log10_K_calcite log10_K_water log10_K_carbonate_hydrolysis
    -start
    10 PUNCH LK_PHASE("Calcite"), LK_SPECIES("OH-"), LK_SPECIES("OH-") + LK_SPECIES("HCO3-")
    -end
END
""")
        ph, strength, ca, co2, si, k_calcite, k_water, k_hydrolysis = engine.get_selected_output_array()[-1]
        writer.writerow(("calcite", "phreeqpython 1.6.2", "pitzer.dat", DATABASE_SHA256, 298.15, 1, salt, 0.001, "",
                         ph, strength, ca, co2, "", si, "", "", k_calcite, k_water, k_hydrolysis, "", ""))

    for temperature in (20, 25, 30, 35, 40):
        engine = phreeqc()
        engine.load_database(str(database))
        engine.run_string(f"""
SOLUTION 1
    temp {temperature}
    pressure 1
    units mol/kgw
    -water 1
    Na 8
    S(6) 4
EQUILIBRIUM_PHASES 1
    Mirabilite 0 0
    Thenardite 0 0
SELECTED_OUTPUT
    -reset false
    -high_precision true
    -ionic_strength true
    -totals S(6)
    -saturation_indices Mirabilite Thenardite
USER_PUNCH
    -headings log10_K_mirabilite log10_K_thenardite
    -start
    10 PUNCH LK_PHASE("Mirabilite"), LK_PHASE("Thenardite")
    -end
END
""")
        strength, sulfate, mirabilite, thenardite, k_mirabilite, k_thenardite = engine.get_selected_output_array()[-1]
        writer.writerow(("sodium-sulfate", "phreeqpython 1.6.2", "pitzer.dat", DATABASE_SHA256, temperature + 273.15, 1, 0, "", 4,
                         "", strength, "", "", sulfate, "", mirabilite, thenardite, "", "", "", k_mirabilite, k_thenardite))


if __name__ == "__main__":
    main(Path(sys.argv[1]))
