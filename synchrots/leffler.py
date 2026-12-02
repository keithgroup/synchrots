"""
Leffler coefficient from Marcus theory, and its comparison with bond-order
progress. Kept apart from the bond-order analysis on purpose: everything in
synchrots.decompose works without energies; this module is for the case where
reaction energies and barriers are available (for example DLPNO-CCSD(T) on
Transition1x) and one wants the energy-based transition-state position.

Equations
---------
Marcus relation between barrier, reaction energy and intrinsic barrier:

    dE_act = dE0 + dE/2 + dE^2 / (16 dE0)                           (1)

Given dE and dE_act, (1) is a quadratic in dE0:

    dE0^2 - (dE_act - dE/2) dE0 + dE^2 / 16 = 0                      (2)
    dE0 = [ (dE_act - dE/2) +/- sqrt((dE_act - dE/2)^2 - dE^2/4) ] / 2

The physical root is the one in the normal region, |dE| <= 4 dE0 (the larger
root when both are positive). The Leffler coefficient is the slope of the
barrier with respect to the reaction energy at fixed intrinsic barrier,

    alpha = d(dE_act)/d(dE) = 1/2 + dE / (8 dE0)                     (3)

which is also the position of the parabola crossing along the reaction
coordinate: 0 reactant-like, 1 product-like. alpha = 1/2 for a thermoneutral
reaction; alpha < 1/2 for exothermic (early TS), > 1/2 for endothermic (late).
Outside the normal region (|dE| > 4 dE0, the Marcus inverted region) alpha
leaves [0, 1] and the single-reaction estimate is not meaningful.

Comparison with bond orders
---------------------------
n_TS and the channel progresses from synchrots.imbalance() are positions on the
same 0-to-1 scale, so alpha can be set against them: the channel closest to
alpha is the one the energy follows, the others carry the deviation. This is
the piece the bond-order-only Hammond flag cannot supply.
"""

import numpy as np

HARTREE_KCAL = 627.5094740631
EV_KCAL = 23.060547830619


def _to_kcal(x, unit):
    f = {"kcal": 1.0, "kcal/mol": 1.0, "hartree": HARTREE_KCAL, "eh": HARTREE_KCAL,
         "ev": EV_KCAL, "kj": 1.0 / 4.184, "kj/mol": 1.0 / 4.184}[unit.lower()]
    return np.asarray(x, dtype=float) * f


def intrinsic_barrier(dE, dE_act, unit="kcal"):
    """
    Marcus intrinsic barrier dE0 from eq. (2), in kcal/mol. Vectorised.
    Returns (dE0, region) with region 'normal', 'inverted' or 'none'
    (no real root: dE_act below what any parabola pair allows).
    """
    dE, dEa = _to_kcal(dE, unit), _to_kcal(dE_act, unit)
    b = dEa - dE / 2.0
    disc = b * b - dE * dE / 4.0
    dE0 = np.full_like(dE, np.nan)
    region = np.full(dE.shape, "none", dtype=object)
    ok = disc >= 0
    r1 = (b + np.sqrt(np.where(ok, disc, 0.0))) / 2.0
    r2 = (b - np.sqrt(np.where(ok, disc, 0.0))) / 2.0
    big, small = np.maximum(r1, r2), np.minimum(r1, r2)
    normal = ok & (big > 0) & (np.abs(dE) <= 4.0 * big)
    inverted = ok & ~normal & (big > 0)
    dE0 = np.where(normal, big, np.where(inverted, big, np.nan))
    region[normal] = "normal"
    region[inverted] = "inverted"
    if dE0.ndim == 0:
        return float(dE0), str(region)
    return dE0, region


def leffler_alpha(dE, dE_act, unit="kcal"):
    """
    Leffler coefficient alpha = 1/2 + dE/(8 dE0) from eq. (3). Vectorised.

    Parameters
    ----------
    dE      : reaction energy E_P - E_R (or free energy), any unit
    dE_act  : barrier E_TS - E_R in the same unit
    unit    : 'kcal' (default), 'hartree', 'ev', 'kj'

    Returns dict with alpha (clipped to [0, 1]), alpha_raw, dE0 (kcal/mol),
    region, and dE, dE_act in kcal/mol. alpha is NaN where no barrier exists
    (dE_act <= 0 or dE_act < dE) or the Marcus relation has no real root.
    """
    dEk, dEak = _to_kcal(dE, unit), _to_kcal(dE_act, unit)
    dE0, region = intrinsic_barrier(dEk, dEak, unit="kcal")
    dE0a = np.asarray(dE0, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        raw = 0.5 + dEk / (8.0 * dE0a)
    bad = (dEak <= 0) | (dEak < dEk) | ~np.isfinite(raw)
    raw = np.where(bad, np.nan, raw)
    alpha = np.clip(raw, 0.0, 1.0)
    out = {"alpha": alpha, "alpha_raw": raw, "dE0_kcal": dE0a, "region": region,
           "dE_kcal": dEk, "dE_act_kcal": dEak}
    if np.ndim(dEk) == 0:
        out = {k: (float(v) if isinstance(v, np.ndarray) and v.ndim == 0 else v)
               for k, v in out.items()}
    return out


def compare_with_alpha(res, alpha, tol=0.10):
    """
    Set the energy-based position alpha against the bond-order positions of an
    analyse_reaction()/analyse_matrices() result.

    Returns dict with
      alpha, n_ts, deviation = n_ts - alpha
      channels      {name: own progress} from imbalance()
      controlling   channel closest to alpha (the one the energy follows)
      deviating     channel farthest from alpha
      verdict       'n_TS consistent with alpha' if |deviation| <= tol, else
                    'n_TS later than alpha' / 'n_TS earlier than alpha'
    """
    im = res["imbalance"]
    chan = {"forming": im["n_forming_own"], "breaking": im["n_breaking_own"]}
    chan.update({k: v for k, v in im["class_own"].items() if np.isfinite(v)})
    chan = {k: v for k, v in chan.items() if np.isfinite(v)}
    n_ts = im["n_ts"]
    if not np.isfinite(alpha):
        return {"alpha": alpha, "n_ts": n_ts, "deviation": np.nan, "channels": chan,
                "controlling": None, "deviating": None, "verdict": "alpha undefined"}
    dev = n_ts - alpha
    if abs(dev) <= tol:
        verdict = "n_TS consistent with alpha"
    else:
        verdict = "n_TS later than alpha" if dev > 0 else "n_TS earlier than alpha"
    ctrl = min(chan, key=lambda k: abs(chan[k] - alpha)) if chan else None
    devi = max(chan, key=lambda k: abs(chan[k] - alpha)) if chan else None
    return {"alpha": float(alpha), "n_ts": n_ts, "deviation": float(dev), "channels": chan,
            "controlling": ctrl, "deviating": devi, "verdict": verdict}


def alpha_table(dE, dE_act, ids=None, unit="kcal"):
    """
    DataFrame of alpha for a set of reactions (e.g. Transition1x with
    DLPNO-CCSD(T) energies): id, dE, dE_act, dE0, region, alpha.
    """
    import pandas as pd
    r = leffler_alpha(np.asarray(dE, float), np.asarray(dE_act, float), unit=unit)
    n = len(np.atleast_1d(r["alpha"]))
    return pd.DataFrame({"id": ids if ids is not None else np.arange(n),
                         "dE_kcal": np.atleast_1d(r["dE_kcal"]),
                         "dE_act_kcal": np.atleast_1d(r["dE_act_kcal"]),
                         "dE0_kcal": np.atleast_1d(r["dE0_kcal"]),
                         "region": np.atleast_1d(r["region"]),
                         "alpha": np.atleast_1d(r["alpha"])})


# ---------------------------------------------------------------------------
# Energetics tables
# ---------------------------------------------------------------------------
def leffler_from_csv(path, method=None, direction="forward", drop_flagged=True,
                     unit="ev", tol_region=True):
    """
    Leffler coefficients for every reaction and method in an energetics table
    such as examples/data/energetics/example_energetics_eV.csv (columns: rxn, method,
    reaction_energy_eV, forward_barrier_eV, reverse_barrier_eV,
    barrier_top_point, flag).

    Parameters
    ----------
    method       : one method name, a list, or None for all methods
    direction    : 'forward' (R -> P: dE, forward barrier) or 'reverse'
                   (P -> R: -dE, reverse barrier). The Marcus intrinsic barrier
                   is the same for both and alpha_reverse = 1 - alpha_forward.
    drop_flagged : drop rows whose flag is not 'ok' (TS not the path maximum)
    unit         : unit of the energy columns (default 'ev')

    Returns a DataFrame with rxn, method, dE_kcal, dE_act_kcal, dE0_kcal,
    region, alpha (NaN outside the normal region or without a barrier),
    direction and the original flag.
    """
    import pandas as pd
    df = pd.read_csv(path)
    if method is not None:
        methods = [method] if isinstance(method, str) else list(method)
        df = df[df["method"].isin(methods)]
    if drop_flagged and "flag" in df:
        df = df[df["flag"].astype(str).str.lower() == "ok"]
    if direction == "forward":
        dE, dEa = df["reaction_energy_eV"].to_numpy(), df["forward_barrier_eV"].to_numpy()
    elif direction == "reverse":
        dE, dEa = -df["reaction_energy_eV"].to_numpy(), df["reverse_barrier_eV"].to_numpy()
    else:
        raise ValueError("direction must be 'forward' or 'reverse'")
    r = leffler_alpha(dE, dEa, unit=unit)
    alpha = np.where(np.atleast_1d(r["region"]) == "normal", np.atleast_1d(r["alpha"]), np.nan) \
        if tol_region else np.atleast_1d(r["alpha"])
    out = pd.DataFrame({"rxn": df["rxn"].to_numpy(), "method": df["method"].to_numpy(),
                        "dE_kcal": np.atleast_1d(r["dE_kcal"]),
                        "dE_act_kcal": np.atleast_1d(r["dE_act_kcal"]),
                        "dE0_kcal": np.atleast_1d(r["dE0_kcal"]),
                        "region": np.atleast_1d(r["region"]),
                        "alpha": alpha, "direction": direction})
    if "flag" in df:
        out["flag"] = df["flag"].to_numpy()
    return out.reset_index(drop=True)


def alpha_pivot(df_alpha):
    """Reactions x methods table of alpha from leffler_from_csv() output."""
    return df_alpha.pivot_table(index="rxn", columns="method", values="alpha")


def main():
    import argparse
    ap = argparse.ArgumentParser(description="Leffler coefficient from Marcus theory for an "
                                             "energetics table.")
    ap.add_argument("csv", help="energetics table (see examples/data/energetics)")
    ap.add_argument("-m", "--method", action="append", default=None,
                    help="method name(s) to keep (repeatable); default all")
    ap.add_argument("-d", "--direction", choices=["forward", "reverse"], default="forward")
    ap.add_argument("--keep-flagged", action="store_true", help="keep TS_NOT_MAX rows")
    ap.add_argument("--unit", default="ev")
    ap.add_argument("-o", "--out", default=None, help="write the long table as CSV")
    ap.add_argument("--pivot", default=None, help="write the reactions x methods alpha table as CSV")
    a = ap.parse_args()
    df = leffler_from_csv(a.csv, method=a.method, direction=a.direction,
                          drop_flagged=not a.keep_flagged, unit=a.unit)
    ok = df["alpha"].notna()
    undefined = df.loc[~ok, "region"].value_counts().to_dict()
    print(f"{len(df)} rows, {df['rxn'].nunique()} reactions, {df['method'].nunique()} methods; "
          f"alpha defined for {ok.sum()} rows" + (f", undefined: {undefined}" if undefined else ""))
    print(df.loc[ok].groupby("method")["alpha"].describe()[["count", "mean", "std", "min", "max"]]
          .round(3).to_string())
    if a.out:
        df.to_csv(a.out, index=False); print(f"wrote {a.out}")
    if a.pivot:
        alpha_pivot(df).to_csv(a.pivot); print(f"wrote {a.pivot}")


if __name__ == "__main__":
    main()
