#!/usr/bin/env python3
"""
Example: the same SN2 model reaction (OH- + CH3F -> CH3OH + F-) analyzed from
MinPop reports instead of Gaussian logs, with the symmetry-resolved n_TS.

The three files in examples/data/minpop/ were produced with
    minpop-rohf -xyz sn2_X.xyz -charge -1 -basis "6-31+G*" -symmetry
on the geometries of the Gaussian logs in examples/data/ (STO-3G projection,
Gaussian MBS convention). Atom order: O1 H2 C3 H4 H5 H6 F7.

Run from the repository root:
    python examples/run_minpop_example.py
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import synchrots

DATA = Path(__file__).resolve().parent / "data" / "minpop"


def main():
    np.set_printoptions(precision=4, suppress=True, linewidth=140)

    # ---- 1. the three MinPop reports (auto-detected) ---------------------
    res = synchrots.analyze_reaction(DATA / "sn2_R.out", DATA / "sn2_TS.out", DATA / "sn2_P.out")
    print("source:", res["source"], "  labels:", res["labels"], "\n")

    # ---- 2. scalar summary, now with n_TS by symmetry class --------------
    synchrots.summary(res)

    # ---- 3. bonding channel per bond (as before) --------------------------
    print("\n--- bonding contributions -------------------------------------")
    print(synchrots.bond_table(res["bonding"], res["labels"]).to_string(index=False))

    # ---- 4. symmetry-resolved contributions per bond ----------------------
    c = res["classes"]
    print("\n--- n_TS by symmetry class, per bond --------------------------")
    print(synchrots.class_table(c, res["labels"]).to_string(index=False))

    # ---- 5. antibonding channel -------------------------------------------
    print("\n--- antibonding contributions ---------------------------------")
    print(synchrots.antibonding_table(res["anti"], res["BO_R"], res["BO_TS"],
                                 res["BO_P"], res["labels"]).to_string(index=False))

    # ---- 6. identities -------------------------------------------------------
    d = res["bonding"]
    print("\n--- checks ----------------------------------------------------")
    print(f"sum over classes == n_TS    : "
          f"{np.isclose(sum(c['n_class'].values()), d['n_ts'])}   "
          f"({' + '.join(f'{c['n_class'][k]:+.4f}' for k in c['classes'])} = {d['n_ts']:.4f})")
    print(f"sigma+pi+delta+phi == B_TS  : max|residual| = {c['residual']:.1e}")
    print(f"sum(contrib) == n_TS        : {np.isclose(d['contrib'].sum(), d['n_ts'])}")

    # ---- 7. low-level access --------------------------------------------------
    print("\n--- low-level access ------------------------------------------")
    rep = synchrots.load_minpop(DATA / "sn2_TS.out")
    print(f"bond orders           : {rep['bo'].shape}, O1-C3 = {rep['bo'][0, 2]:.4f}")
    print(f"sigma O1-C3 / pi O1-C3: {rep['classes']['sigma'][0, 2]:.4f} / {rep['classes']['pi'][0, 2]:.4f}")
    print(f"Mulliken charges      : {rep['charges']}")


if __name__ == "__main__":
    main()
