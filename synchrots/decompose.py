"""n_TS decomposition into per-bond bonding and antibonding contributions."""

import numpy as np


def _off(M):
    M = np.asarray(M, dtype=float).copy()
    np.fill_diagonal(M, 0.0)
    return M


def _mneg(x):
    return np.maximum(-np.asarray(x, dtype=float), 0.0)


_CANONICAL = ("sigma", "pi", "delta", "phi")


def class_order(cls):
    """Class names of a {class: matrix} dict: sigma, pi, delta, phi first (MinPop),
    then any other classes (LOBSTER pair types, orbital shells, ...) in their own order."""
    return [c for c in _CANONICAL if c in cls] + [c for c in cls if c not in _CANONICAL]


# --------------------------------------------------------------------------
# bonding channel
# --------------------------------------------------------------------------
def bonding(BO_R, BO_TS, BO_P, eps=1e-12):
    """
    Decompose the global progress n_TS into additive per-element contributions.

    Returns dict with:
      n_ts                  global progress
      contrib   (N,N)       additive contributions; sum == n_ts
      weight    (N,N)       weight shares; sum == 1
      ratio     (N,N)       per-element ratio, NaN where the weight is negligible
      dT, dP    (N,N)       TS and product difference matrices
      per_atom  (N,)        row sums of contrib
      forming / breaking    contributions of dP > 0 and dP < 0 elements
      w_forming / w_breaking  their weight shares
    """
    dT, dP = _off(BO_TS) - _off(BO_R), _off(BO_P) - _off(BO_R)
    W = dP * dP
    tot = float(W.sum())
    if tot <= 0:
        raise ValueError("B_P equals B_R: no reaction direction")

    contrib = (dT * dP) / tot
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(W > eps * tot, dT / dP, np.nan)

    fwd, rev = dP > 0, dP < 0
    return {"n_ts": float(contrib.sum()), "contrib": contrib, "weight": W / tot,
            "ratio": ratio, "dT": dT, "dP": dP,
            "per_atom": contrib.sum(axis=1),
            "forming": float(contrib[fwd].sum()),
            "breaking": float(contrib[rev].sum()),
            "w_forming": float((W / tot)[fwd].sum()),
            "w_breaking": float((W / tot)[rev].sum())}


def bond_table(res, labels=None, min_weight=1e-3):
    """
    Per-unique-pair bonding table (pandas DataFrame). Values are doubled so the
    'contrib' column sums to n_ts.
    """
    import pandas as pd
    C, W, Rt = res["contrib"], res["weight"], res["ratio"]
    n = C.shape[0]
    lab = labels or [str(i + 1) for i in range(n)]
    iu = np.triu_indices(n, 1)
    df = pd.DataFrame({
        "bond": [f"{lab[a]}-{lab[b]}" for a, b in zip(*iu)],
        "dP": res["dP"][iu], "dT": res["dT"][iu],
        "ratio": Rt[iu], "weight": 2 * W[iu], "contrib": 2 * C[iu],
    })
    df["kind"] = np.where(df["dP"] > 0, "forming",
                          np.where(df["dP"] < 0, "breaking", "spectator"))
    df = df[df["weight"] >= min_weight]
    return df.sort_values("weight", ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------
# antibonding channel
# --------------------------------------------------------------------------
def antibonding(BO_R, BO_TS, BO_P, n_ts=None, zero_tol=2e-2, min_anti=2e-2,
                w_frac=1e-2):
    """
    Quantify antibonding (negative) matrix elements across the triple.

    Returns dict with:
      a_excess              scalar index; > 0 means more antibonding character
                            at the TS than the straight R->P reference gives
      excess    (N,N)       additive contributions; sum == a_excess
      m_R/m_TS/m_P (N,N)    antibonding magnitudes per state
      a_R/a_TS/a_P          their totals, on the sum|dP| scale
      crossing  (N,N)       interpolated zero-crossing progress; NaN if no
                            sign change
      crossed_early (N,N)   antibonding at the TS and earlier than the reference
      classes               pair lists per pattern
      patterns              the same as boolean masks
      a_progress            secondary index inside the antibonding channel
      n_ts                  value used for the reference
    """
    R, T, P = _off(BO_R), _off(BO_TS), _off(BO_P)
    dT, dP = T - R, P - R
    denom_w = float((dP * dP).sum())
    if denom_w <= 0:
        raise ValueError("B_P equals B_R: no reaction direction")
    n = float((dT * dP).sum() / denom_w) if n_ts is None else float(n_ts)

    scale = float(np.abs(dP).sum())
    lin = R + n * dP
    mR, mT, mP, mL = _mneg(R), _mneg(T), _mneg(P), _mneg(lin)
    excess = (mT - mL) / scale

    with np.errstate(divide="ignore", invalid="ignore"):
        x0 = np.where(np.sign(R) * np.sign(P) < 0, -R / dP, np.nan)
    crossed_early = (mT > min_anti) & np.isfinite(x0) & (n > x0) & (mL <= mT)

    W = dP * dP
    quiet = W <= w_frac * max(W.max(), 1e-300)
    anti_R, anti_P, anti_T = mR > min_anti, mP > min_anti, mT > min_anti
    near0_R, near0_P = np.abs(R) <= zero_tol, np.abs(P) <= zero_tol

    patterns = {
        "becomes_antibonding": (~anti_R) & anti_P,
        "loses_antibonding": anti_R & (~anti_P),
        "persistent_antibonding": anti_R & anti_P,
        "transient_antibonding": near0_R & near0_P & anti_T & quiet,
        "transient_any": (~anti_R) & (~anti_P) & anti_T,
    }
    classes = {k: [tuple(int(x) for x in t) for t in np.argwhere(np.triu(v, 1))]
               for k, v in patterns.items()}

    dmP, dmT = mP - mR, mT - mR
    dm_denom = float((dmP * dmP).sum())
    a_prog = float((dmT * dmP).sum() / dm_denom) if dm_denom > 0 else np.nan

    return {"n_ts": n, "a_excess": float(excess.sum()), "excess": excess,
            "m_R": mR, "m_TS": mT, "m_P": mP,
            "a_R": float(mR.sum() / scale), "a_TS": float(mT.sum() / scale),
            "a_P": float(mP.sum() / scale),
            "crossing": x0, "crossed_early": crossed_early,
            "classes": classes, "patterns": patterns,
            "a_progress": a_prog, "scale": scale}


def antibonding_table(res, BO_R=None, BO_TS=None, BO_P=None, labels=None,
                      min_abs=1e-4):
    """
    Per-unique-pair antibonding table (pandas DataFrame). Values are doubled so
    the 'excess' column sums to a_excess.
    """
    import pandas as pd
    E = res["excess"]
    n = E.shape[0]
    lab = labels or [str(i + 1) for i in range(n)]
    iu = np.triu_indices(n, 1)

    label = np.full((n, n), "", dtype=object)
    for name in ("persistent_antibonding", "loses_antibonding",
                 "becomes_antibonding", "transient_any",
                 "transient_antibonding"):
        label[res["patterns"][name]] = name

    d = {"bond": [f"{lab[a]}-{lab[b]}" for a, b in zip(*iu)],
         "class": label[iu], "excess": 2 * E[iu],
         "m_R": res["m_R"][iu], "m_TS": res["m_TS"][iu], "m_P": res["m_P"][iu],
         "crossing": res["crossing"][iu],
         "crossed_early": res["crossed_early"][iu]}
    if BO_R is not None:
        d["BO_R"] = _off(BO_R)[iu]
        d["BO_TS"] = _off(BO_TS)[iu]
        d["BO_P"] = _off(BO_P)[iu]
    df = pd.DataFrame(d)
    df = df[(df["excess"].abs() >= min_abs) | (df["class"] != "")]
    return df.sort_values("excess", key=np.abs,
                          ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------
# symmetry-resolved bonding channel (MinPop -symmetry output)
# --------------------------------------------------------------------------
def bonding_by_class(BO_R, BO_TS, BO_P, cls_R, cls_TS, cls_P=None, eps=1e-12):
    """
    Split n_TS into symmetry-class contributions.

    n_TS = sum_ij dT_ij dP_ij / sum_ij dP_ij^2, with dT = B_TS - B_R and
    dP = B_P - B_R. MinPop gives B = B_sigma + B_pi + B_delta + B_phi at every
    geometry, so dT = sum_c dT_c and

        n_TS = sum_c n_TS,c,     n_TS,c = sum_ij dT_c,ij dP_ij / sum_ij dP_ij^2.

    The weights are the total product change dP (the reaction direction) for
    every class, which is what makes the split additive: each class is asked
    how far its share of the TS change has moved along the reaction direction.

    Also returned, per class, is the class's own progress
    n_c,own = sum dT_c dP_c / sum dP_c^2, where dP_c = P_c - R_c. It answers
    "how far along is the sigma channel toward its own product", is not
    additive, and is NaN for a class with no product change.

    Parameters
    ----------
    BO_R, BO_TS, BO_P : total bond-order matrices
    cls_R, cls_TS     : dicts {'sigma','pi','delta','phi'} -> (N,N) at R and TS;
                        any other additive split works the same way (the LOBSTER
                        reader gives {'adsorbate','interface','lattice'})
    cls_P             : same at P; needed for n_c,own only

    Returns dict with
      n_ts            total, identical to bonding()['n_ts']
      n_class         {cls: n_TS,c}; sums to n_ts
      share           {cls: n_TS,c / n_ts}
      contrib         {cls: (N,N) additive contributions; each sums to n_TS,c}
      dT_class        {cls: (N,N)}
      own_progress    {cls: n_c,own or NaN}
      residual        |sum_c B_c - B| at the TS, a parse / consistency check
    """
    dT, dP = _off(BO_TS) - _off(BO_R), _off(BO_P) - _off(BO_R)
    tot = float((dP * dP).sum())
    if tot <= 0:
        raise ValueError("B_P equals B_R: no reaction direction")
    classes = class_order(cls_TS)
    n_class, contrib, dT_class, own = {}, {}, {}, {}
    for c in classes:
        dTc = _off(cls_TS[c]) - _off(cls_R[c])
        dT_class[c] = dTc
        contrib[c] = dTc * dP / tot
        n_class[c] = float(contrib[c].sum())
        if cls_P is not None:
            dPc = _off(cls_P[c]) - _off(cls_R[c])
            den = float((dPc * dPc).sum())
            own[c] = float((dTc * dPc).sum() / den) if den > eps * tot else np.nan
        else:
            own[c] = np.nan
    n_ts = float((dT * dP).sum() / tot)
    resid = float(np.abs(sum(_off(cls_TS[c]) for c in classes) - _off(BO_TS)).max())
    return {"n_ts": n_ts, "n_class": n_class,
            "share": {c: n_class[c] / n_ts if abs(n_ts) > eps else np.nan for c in classes},
            "contrib": contrib, "dT_class": dT_class, "own_progress": own,
            "residual": resid, "classes": classes}


def class_table(res_cls, labels=None, min_abs=1e-3):
    """
    Per-unique-pair table of the symmetry-resolved contributions (DataFrame).
    Columns sigma/pi/delta/phi each sum to n_TS,c; 'total' sums to n_TS.
    Values are doubled (unique pairs) like bond_table.
    """
    import pandas as pd
    classes = res_cls["classes"]
    n = res_cls["contrib"][classes[0]].shape[0]
    lab = labels or [str(i + 1) for i in range(n)]
    iu = np.triu_indices(n, 1)
    d = {"bond": [f"{lab[a]}-{lab[b]}" for a, b in zip(*iu)]}
    for c in classes:
        d[c] = 2 * res_cls["contrib"][c][iu]
    df = pd.DataFrame(d)
    df["total"] = df[classes].sum(axis=1)
    df = df[df["total"].abs() >= min_abs]
    return df.sort_values("total", key=np.abs, ascending=False).reset_index(drop=True)


# --------------------------------------------------------------------------
# transition-state imbalance and the bond-order Hammond test
# --------------------------------------------------------------------------
def imbalance(BO_R, BO_TS, BO_P, cls=None, min_weight=1e-2):
    """
    How unequally the bonds progress at the TS.

    Per bond, progress r_ij = dT_ij / dP_ij and weight w_ij = dP_ij^2 / sum dP^2;
    n_TS = sum w r is their weighted mean. Returned:

      spread         sqrt(sum w (r - n_TS)^2): 0 for a synchronous TS (every bond
                     at the same fraction of its change), large when some bonds
                     are nearly done while others have barely started
      n_forming_own  progress of the forming set on its own change,
                     sum_{dP>0} dT dP / sum_{dP>0} dP^2
      n_breaking_own same for the breaking set
      asynchronicity n_breaking_own - n_forming_own; > 0: bond breaking runs
                     ahead of bond forming (dissociative TS), < 0 associative
      leading / lagging  the significant bonds (weight >= min_weight) with
                     the highest / lowest progress: (i, j, r, w)
      class_own      {cls: own-channel progress} when class matrices are given
                     (cls = (cls_R, cls_TS, cls_P)); NaN for a class with no
                     product change
      bonds          list of (i, j, r, w) for all significant bonds
    """
    R, T, P = _off(BO_R), _off(BO_TS), _off(BO_P)
    dT, dP = T - R, P - R
    tot = float((dP * dP).sum())
    if tot <= 0:
        raise ValueError("B_P equals B_R: no reaction direction")
    W = dP * dP / tot
    n_ts = float((dT * dP).sum() / tot)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(W > 0, dT / dP, np.nan)
    mask = W >= min_weight
    spread = float(np.sqrt(np.nansum(W * (r - n_ts) ** 2)))

    def own(sel):
        den = float((dP[sel] * dP[sel]).sum())
        return float((dT[sel] * dP[sel]).sum() / den) if den > 0 else np.nan

    n_form, n_break = own(dP > 0), own(dP < 0)
    iu = np.triu_indices(R.shape[0], 1)
    bonds = [(int(i), int(j), float(r[i, j]), float(2 * W[i, j]))
             for i, j in zip(*iu) if mask[i, j]]
    bonds.sort(key=lambda b: -b[2])
    class_own = {}
    if cls is not None:
        cR, cT, cP = cls
        for c in cT:
            dTc, dPc = _off(cT[c]) - _off(cR[c]), _off(cP[c]) - _off(cR[c])
            den = float((dPc * dPc).sum())
            class_own[c] = float((dTc * dPc).sum() / den) if den > 1e-12 * tot else np.nan
    return {"n_ts": n_ts, "spread": spread, "ratio": r, "weight": W,
            "n_forming_own": n_form, "n_breaking_own": n_break,
            "asynchronicity": n_break - n_form,
            "leading": bonds[0] if bonds else None,
            "lagging": bonds[-1] if bonds else None,
            "bonds": bonds, "class_own": class_own}


def hammond_bond_order(im, tol=0.10):
    """
    Energy-free Hammond test from the bond-order imbalance.

    Hammond's postulate, stated in bond orders, says the transition state has
    one position along the R -> P coordinate: every bonding change should have
    progressed by the same fraction, and that fraction is n_TS. The channels
    measured by imbalance() (forming set, breaking set, and the symmetry
    classes when present) test this directly:

      channels     {name: own progress}
      range        max - min over the channels
      violation    lower bound on how far Hammond is broken for at least one
                   channel: the postulate can hold for at most one position,
                   and the channel farthest from it is off by >= range / 2
      verdict      'synchronous' (range <= tol): n_TS is a well-defined
                   Hammond position, the postulate can hold;
                   'imbalanced' otherwise: no single position exists, the
                   postulate is violated for every channel but at most one
      early / late the channel with the smallest / largest progress
      spread       the per-bond weighted spread from imbalance()

    Which channel the energy follows cannot be decided from bond orders; the
    test says whether a violation is forced and how large it must be.
    """
    chan = {"forming": im["n_forming_own"], "breaking": im["n_breaking_own"]}
    chan.update({k: v for k, v in im["class_own"].items() if np.isfinite(v)})
    chan = {k: v for k, v in chan.items() if np.isfinite(v)}
    if not chan:
        return {"channels": {}, "range": np.nan, "violation": np.nan,
                "verdict": "undetermined", "early": None, "late": None,
                "spread": im["spread"], "n_ts": im["n_ts"]}
    lo, hi = min(chan, key=chan.get), max(chan, key=chan.get)
    rng = chan[hi] - chan[lo]
    verdict = "synchronous" if rng <= tol and im["spread"] <= tol else "imbalanced"
    return {"channels": chan, "range": float(rng), "violation": float(rng / 2.0),
            "verdict": verdict, "early": lo, "late": hi,
            "spread": im["spread"], "n_ts": im["n_ts"]}


def imbalance_report(res, tol=0.10):
    """Text report of imbalance() and hammond_bond_order() for an analyze_reaction() result."""
    im, hb = res.get("imbalance"), res.get("hammond")
    if im is None:
        return "no imbalance analysis available"
    lab = res["labels"]
    lines = [f"n_TS                 : {im['n_ts']:.2f}",
             f"per-bond spread      : {im['spread']:.2f}   (0 = every bond at the same progress)",
             "channel progress     : " + "  ".join(f"{k} {v:.2f}" for k, v in hb["channels"].items()),
             f"asynchronicity       : {im['asynchronicity']:+.2f}   (breaking minus forming)"]
    if im["leading"] and im["lagging"]:
        i, j, r, w = im["leading"]; k, l, r2, w2 = im["lagging"]
        lines.append(f"leading bond         : {lab[i]}-{lab[j]} at {r:.2f} (weight {w:.2f});  "
                     f"lagging bond: {lab[k]}-{lab[l]} at {r2:.2f} (weight {w2:.2f})")
    if hb["verdict"] == "synchronous":
        lines.append(f"Hammond              : synchronous; n_TS = {im['n_ts']:.2f} is a single "
                     f"transition-state position and the postulate can hold.")
    elif hb["verdict"] == "imbalanced":
        lines.append(f"Hammond              : imbalanced; channels span {hb['range']:.2f} "
                     f"({hb['early']} {hb['channels'][hb['early']]:.2f} to {hb['late']} "
                     f"{hb['channels'][hb['late']]:.2f}). No single TS position exists; the "
                     f"postulate is violated by at least {hb['violation']:.2f} for every channel "
                     f"but at most one. n_TS = {im['n_ts']:.2f} is their weighted mean, not a "
                     f"Hammond position.")
    return "\n".join(lines)


def analyze_by_class(cls_R, cls_TS, cls_P, min_change=1e-6, **kw):
    """
    Run the complete analysis on each symmetry class as a reaction of its own:
    bonding() (its own n_TS, forming/breaking split, per-bond contributions),
    antibonding(), imbalance() and hammond_bond_order(), all from the class
    matrices B_c at R, TS and P.

    The class's own n_TS here equals own_progress in bonding_by_class(); its
    forming/breaking split, asynchronicity, leading and lagging bonds are the
    class-internal versions of the total-matrix quantities. A class with no
    product change (sum dP_c^2 < min_change) is skipped.

    Returns {cls: {'bonding', 'anti', 'imbalance', 'hammond'}}.
    """
    out = {}
    for c in class_order(cls_TS):
        R, T, P = _off(cls_R[c]), _off(cls_TS[c]), _off(cls_P[c])
        if float(((P - R) ** 2).sum()) < min_change:
            continue
        dec = bonding(R, T, P)
        im = imbalance(R, T, P)
        out[c] = {"bonding": dec,
                  "anti": antibonding(R, T, P, n_ts=dec["n_ts"], **kw),
                  "imbalance": im,
                  "hammond": hammond_bond_order(im)}
    return out


def class_summary(res, labels=None):
    """Print the per-class analysis (analyze_by_class) in the style of summary()."""
    lab = labels or res["labels"]
    for c, r in res.get("class_analysis", {}).items():
        d, a, im, hb = r["bonding"], r["anti"], r["imbalance"], r["hammond"]
        print(f"--- {c} channel as its own reaction -----------------------------")
        print(f"n_TS,{c:<5s} (own) : {d['n_ts']:.4f}   forming {d['forming']:.4f} "
              f"(weight {d['w_forming']:.3f})   breaking {d['breaking']:.4f} "
              f"(weight {d['w_breaking']:.3f})")
        asyn = (f"{im['asynchronicity']:+.3f}" if np.isfinite(im['asynchronicity'])
                else "n/a (one set only)")
        print(f"asynchronicity    : {asyn}   spread {im['spread']:.3f}   "
              f"Hammond {hb['verdict']}" + (f" (channels span {hb['range']:.2f})"
                                            if hb['verdict'] == 'imbalanced' else ""))
        if im["leading"] and im["lagging"]:
            i, j, r1, w1 = im["leading"]; k, l, r2, w2 = im["lagging"]
            print(f"leading / lagging : {lab[i]}-{lab[j]} {r1:.2f}  /  {lab[k]}-{lab[l]} {r2:.2f}")
        print(f"a_excess          : {a['a_excess']:+.4f}")


def analyze_matrices(BO_R, BO_TS, BO_P, labels=None, cls=None, **kw):
    """
    The full analysis on three bond-order matrices from any source (Pauling,
    Wiberg, Mayer, ReaxFF, a saved matrix, ...). Same return dict as
    analyze_reaction(); `cls=(cls_R, cls_TS, cls_P)` adds the symmetry split
    when class matrices exist (MinPop only).
    """
    BO_R, BO_TS, BO_P = (np.asarray(m, dtype=float) for m in (BO_R, BO_TS, BO_P))
    shapes = {BO_R.shape[0], BO_TS.shape[0], BO_P.shape[0]}
    if len(shapes) != 1:
        raise ValueError(f"atom-count mismatch across R/TS/P: {sorted(shapes)}")
    lab = labels or [str(i + 1) for i in range(BO_R.shape[0])]
    dec = bonding(BO_R, BO_TS, BO_P)
    anti = antibonding(BO_R, BO_TS, BO_P, n_ts=dec["n_ts"], **kw)
    out = {"labels": lab, "BO_R": BO_R, "BO_TS": BO_TS, "BO_P": BO_P,
           "bonding": dec, "anti": anti, "source": "matrices", "classes": None,
           "class_analysis": {}}
    if cls is not None:
        out["classes"] = bonding_by_class(BO_R, BO_TS, BO_P, cls[0], cls[1], cls[2])
        out["class_analysis"] = analyze_by_class(cls[0], cls[1], cls[2], **kw)
    out["imbalance"] = imbalance(BO_R, BO_TS, BO_P, cls=cls)
    out["hammond"] = hammond_bond_order(out["imbalance"])
    return out


def analyze_files(path_R, path_TS, path_P, kind="matrix", labels=None, **kw):
    """
    analyze_matrices() on files of one source kind: 'matrix' (npy/csv/json/h5),
    'pauling' (xyz), 'wiberg' / 'mayer' (Gaussian output), 'reaxff' (LAMMPS
    bonds file), 'lobster' (LOBSTER directories; `kw` goes to the reader:
    index, select, scale, ...). Other reader keyword arguments are not taken
    here; call synchrots.sources.load_three() and analyze_matrices() for that.
    """
    from .sources import load_three
    if kind == "lobster":
        return analyze_reaction(path_R, path_TS, path_P, labels=labels, lobster=kw)
    R, T, P, lab = load_three(path_R, path_TS, path_P, kind=kind)
    res = analyze_matrices(R, T, P, labels=labels or lab)
    res["source"] = kind
    return res


# --------------------------------------------------------------------------
# convenience
# --------------------------------------------------------------------------
def analyze_reaction(path_R, path_TS, path_P, factor=2.0, labels=None, lobster=None, min_dp=0.0, **kw):
    """
    Parse three outputs (Gaussian logs, MinPop reports or LOBSTER directories,
    auto-detected) and run both channels. With MinPop -symmetry reports the
    symmetry-resolved bonding split is included under 'classes'; with LOBSTER
    directories the pair-type split (adsorbate / interface / lattice) is.

    lobster : keyword arguments for synchrots.lobster.read_lobster_dir
              (index='icobi'|'icoop'|'icohp', select, scale, sum_translations,
              min_abs); used when the paths are LOBSTER directories
    min_dp  : noise floor: pairs with |B_P - B_R| below it are held at their
              reactant value and drop out of n_TS (synchrots.lobster.noise_floor);
              the result carries the bookkeeping under 'noise'

    Returns dict with keys: labels, BO_R, BO_TS, BO_P, bonding, anti,
    source ('gaussian' | 'minpop' | 'lobster'), and classes (or None).
    """
    from .gaussian import load_bond_orders, read_output
    from .minpop import is_minpop_output, load_minpop
    from .lobster import is_lobster_dir, read_lobster_dir, noise_floor

    paths = (path_R, path_TS, path_P)
    lob = [is_lobster_dir(p) for p in paths]
    if any(lob) and not all(lob):
        raise ValueError("mixing LOBSTER directories with other files in one reaction")
    cls = None
    extra = {}
    if all(lob):
        reps = [read_lobster_dir(p, **(lobster or {})) for p in paths]
        BO_R, BO_TS, BO_P = (r["bo"] for r in reps)
        lab = reps[0]["labels"]
        for r, p in zip(reps[1:], paths[1:]):
            if r["labels"] != lab:
                raise ValueError(f"{p}: atoms differ from {path_R}; every image needs the same POSCAR species "
                                 f"order and counts")
        cls = tuple(r["classes"] for r in reps)
        source = "lobster"
        extra = {"lobster": reps, "orbital_classes": (tuple(r["orbital_classes"] for r in reps)
                                                      if all(r["orbital_classes"] for r in reps) else None)}
    else:
        minpop = [is_minpop_output(read_output(p)) for p in paths]
        if any(minpop) and not all(minpop):
            raise ValueError("mixing Gaussian and MinPop files in one reaction")
        if all(minpop):
            reps = [load_minpop(p, factor=factor) for p in paths]
            BO_R, BO_TS, BO_P = (r["bo"] for r in reps)
            lab = reps[0]["labels"]
            if all(r["classes"] is not None for r in reps):
                cls = tuple(r["classes"] for r in reps)
            source = "minpop"
        else:
            BO_R, lab, _ = load_bond_orders(path_R, factor=factor)
            BO_TS, _, _ = load_bond_orders(path_TS, factor=factor)
            BO_P, _, _ = load_bond_orders(path_P, factor=factor)
            source = "gaussian"

    noise = None
    if min_dp and min_dp > 0:
        mats, cls_list, noise = noise_floor([BO_R, BO_TS, BO_P], min_dp, list(cls) if cls else None)
        BO_R, BO_TS, BO_P = mats
        cls = tuple(cls_list) if cls_list else cls
    res = analyze_matrices(BO_R, BO_TS, BO_P, labels=labels or lab, cls=cls, **kw)
    res["source"] = source
    res["noise"] = noise
    res.update(extra)
    return res


decompose = bonding   # backwards-compatible alias


def summary(res):
    """Print the scalar results of analyze_reaction()."""
    d, a = res["bonding"], res["anti"]
    print(f"atoms            : {len(res['labels'])}")
    print(f"n_TS             : {d['n_ts']:.4f}")
    print(f"  forming        : {d['forming']:.4f}  (weight {d['w_forming']:.3f})")
    print(f"  breaking       : {d['breaking']:.4f}  (weight {d['w_breaking']:.3f})")
    if res.get("classes"):
        c = res["classes"]
        parts = "  ".join(f"{k}: {c['n_class'][k]:+.4f}" for k in c["classes"])
        by = "symmetry" if "sigma" in c["classes"] else "class   "
        print(f"n_TS by {by} : {parts}")
        print(f"  (sum {sum(c['n_class'].values()):.4f}; own-channel progress "
              + "  ".join(f"{k}: {c['own_progress'][k]:.3f}" for k in c["classes"]
                          if np.isfinite(c["own_progress"][k])) + ")")
    if res.get("noise") and res["noise"]["min_dp"] > 0:
        from .lobster import noise_floor_line
        print("noise floor      : " + noise_floor_line(res["noise"]))
    print(f"a_excess         : {a['a_excess']:+.4f}")
    print(f"  antibonding R  : {a['a_R']:.4f}")
    print(f"  antibonding TS : {a['a_TS']:.4f}")
    print(f"  antibonding P  : {a['a_P']:.4f}")
    hits = {k: v for k, v in a["classes"].items() if v}
    if hits:
        print("antibonding classes:")
        for k, v in hits.items():
            names = [f"{res['labels'][i]}-{res['labels'][j]}" for i, j in v]
            print(f"  {k:24s} {names}")
    if res.get("imbalance") is not None:
        print("--- imbalance / Hammond (bond orders only) -----------------------")
        print(imbalance_report(res))
    if res.get("class_analysis"):
        class_summary(res)


# Earlier releases spelled these names "analyse_..."; the old names keep working.
analyse_by_class = analyze_by_class
analyse_matrices = analyze_matrices
analyse_files = analyze_files
analyse_reaction = analyze_reaction
