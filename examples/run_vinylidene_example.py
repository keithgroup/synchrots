#!/usr/bin/env python3
"""
Example: vinylidene -> acetylene (H2C=C: -> HC#CH, 1,2-H shift), ROHF and
PBE with 6-31G*, STO-3G projection, from MinPop -symmetry reports.
Shows n_TS, its sigma/pi split, the imbalance measures and the bond-order-only
Hammond test (no energies are used).

Run from the repository root:
    python examples/run_vinylidene_example.py
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import synchrots

DATA = Path(__file__).resolve().parent / "data" / "vinylidene"

for method in ("rohf", "pbe"):
    res = synchrots.analyse_reaction(DATA / f"{method}_R.out", DATA / f"{method}_TS.out",
                                DATA / f"{method}_P.out")
    print(f"================ {method.upper()}/6-31G* -> STO-3G   atoms {res['labels']}")
    synchrots.summary(res)
    print(synchrots.bond_table(res["bonding"], res["labels"]).to_string(index=False))
    print(synchrots.class_table(res["classes"], res["labels"]).to_string(index=False))
    print()

# ---- Pauling (geometry-only) bond orders on the same three structures --------
# No symmetry resolution exists for a distance-based bond order; the generic
# matrix path gives n_TS, forming/breaking, imbalance and the Hammond flag.
R, T, P, lab = synchrots.load_three(DATA / "R.xyz", DATA / "TS.xyz", DATA / "P.xyz", kind="pauling")
res = synchrots.analyse_matrices(R, T, P, lab)
print("================ Pauling bond orders from the geometries")
synchrots.summary(res)
print(synchrots.bond_table(res["bonding"], lab).to_string(index=False))
