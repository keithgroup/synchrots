"""n_TS decomposition into per-bond bonding and antibonding contributions."""

import numpy as np


def _off(M):
    M = np.asarray(M, dtype=float).copy()
    np.fill_diagonal(M, 0.0)
    return M


def _mneg(x):
    return np.maximum(-np.asarray(x, dtype=float), 0.0)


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
    cls_R, cls_TS     : dicts {'sigma','pi','delta','phi'} -> (N,N) at R and TS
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
    classes = [c for c in ("sigma", "pi", "delta", "phi") if c in cls_TS]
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

      spread         sqrt(sum w (r - n_TS)^2): 0 when the bonds are in step (every bond
                     at the same fraction of its change), large when some bonds
                     are nearly done while others have barely started
      n_forming_own  progress of the forming set on its own change,
                     sum_{dP>0} dT dP / sum_{dP>0} dP^2
      n_breaking_own same for the breaking set
      fb_imbalance   n_breaking_own - n_forming_own, the forming-breaking
                     imbalance; > 0: bond breaking runs ahead of bond forming
                     (dissociative TS), < 0 associative. Releases before 0.16
                     called this 'asynchronicity'; that key is kept with the
                     same value. Since Moyano, Pericas and Valenti (J. Org.
                     Chem. 1989, 54, 573) "asynchronicity" names the scatter
                     of the per-bond progress (see 'mpv')
      leading / lagging  the significant bonds (weight >= min_weight) with
                     the highest / lowest progress: (i, j, r, w)
      class_own      {cls: own-channel progress} when class matrices are given
                     (cls = (cls_R, cls_TS, cls_P)); NaN for a class with no
                     product change
      class_form_own / class_break_own
                     {cls: progress of the forming / breaking pairs of that
                     class on their own change}; for a sigmatropic shift the
                     sigma pair is the forming against the breaking sigma bond
      mpv            the two measures of Moyano, Pericas and Valenti (1989)
                     over the significant bonds, for comparison:
                     'advancement' (plain mean of the per-bond progress),
                     'asynchronicity' (A = sum |r_i - r_av| / r_av / (2n - 2),
                     0 when all bonds are in step) and 'n_bonds'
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
    # sum w (r - n_TS)^2 = sum (dT - n_TS dP)^2 / sum dP^2. Written this way it also counts a pair whose
    # bond order moves at the TS and returns (dP = 0), so the value does not jump when a tiny dP rounds
    # to zero, as it does in bond orders stored to a few decimals.
    spread = float(np.sqrt(((dT - n_ts * dP) ** 2).sum() / tot))

    def own(sel):
        den = float((dP[sel] * dP[sel]).sum())
        return float((dT[sel] * dP[sel]).sum() / den) if den > 0 else np.nan

    n_form, n_break = own(dP > 0), own(dP < 0)
    iu = np.triu_indices(R.shape[0], 1)
    bonds = [(int(i), int(j), float(r[i, j]), float(2 * W[i, j]))
             for i, j in zip(*iu) if mask[i, j]]
    bonds.sort(key=lambda b: -b[2])
    class_own, class_form, class_break = {}, {}, {}
    if cls is not None:
        cR, cT, cP = cls
        for c in cT:
            dTc, dPc = _off(cT[c]) - _off(cR[c]), _off(cP[c]) - _off(cR[c])
            den = float((dPc * dPc).sum())
            class_own[c] = float((dTc * dPc).sum() / den) if den > 1e-12 * tot else np.nan
            for store, sel in ((class_form, dPc > 0), (class_break, dPc < 0)):
                d2 = float((dPc[sel] * dPc[sel]).sum())
                # a set that carries under 1% of the total change is noise
                store[c] = float((dTc[sel] * dPc[sel]).sum() / d2) if d2 > min_weight * tot else np.nan
    return {"n_ts": n_ts, "spread": spread, "ratio": r, "weight": W,
            "n_forming_own": n_form, "n_breaking_own": n_break,
            "fb_imbalance": n_break - n_form,
            "asynchronicity": n_break - n_form,       # name used before 0.16
            "leading": bonds[0] if bonds else None,
            "lagging": bonds[-1] if bonds else None,
            "bonds": bonds, "class_own": class_own,
            "class_form_own": class_form, "class_break_own": class_break,
            "mpv": mpv_measures([b[2] for b in bonds])}


def mpv_measures(progress):
    """
    The transition-state measures of Moyano, Pericas and Valenti (J. Org. Chem.
    1989, 54, 573) from a list of per-bond progress values (their dB_i):

      advancement     dB_av, the plain average (their degree of advancement)
      asynchronicity  A = [1 / (2n - 2)] sum_i |dB_i - dB_av| / dB_av (their
                      absolute asynchronicity): 0 when all bonds are in step
      n_bonds         n

    The 1989 paper applies them to the bonds "directly involved", chosen by
    hand. imbalance() passes the bonds that carry at least min_weight of the
    total change. n_TS differs from the advancement by its weights.
    """
    r = np.asarray([x for x in progress if np.isfinite(x)], float)
    n = len(r)
    if n == 0:
        return {"advancement": np.nan, "asynchronicity": np.nan, "n_bonds": 0}
    av = float(r.mean())
    A = float(np.abs(r - av).sum() / av / (2 * n - 2)) if n > 1 and abs(av) > 1e-12 else np.nan
    return {"advancement": av, "asynchronicity": A, "n_bonds": n}


def same_species(BO_R, BO_P, elements=None, tol=0.02, bond=0.25):
    """
    True when reactant and product are the same species with the atoms relabeled.

    Two conditions. The sorted bond orders agree within tol. The bond graphs
    (pairs with a bond order of at least `bond`) are alike after color
    refinement: every atom starts with its element (with `elements`) and takes
    on the colors of its neighbors, round after round, and the two structures
    must end with the same colors. Sorted bond orders alone are not enough:
    CH3 + C2H6 and CH4 + C2H5 hold nearly the same list of bond orders.
    """
    R, P = _off(BO_R), _off(BO_P)
    n = R.shape[0]
    iu = np.triu_indices(n, 1)
    if np.abs(np.sort(R[iu]) - np.sort(P[iu])).max() > tol:
        return False

    def colors(B):
        col = [str(elements[i]) if elements is not None else "" for i in range(n)]
        nb = [[j for j in range(n) if j != i and B[i, j] >= bond] for i in range(n)]
        for _ in range(n):
            col = [col[i] + "(" + ",".join(sorted(col[j] for j in nb[i])) + ")" for i in range(n)]
            ids = {c: k for k, c in enumerate(sorted(set(col)))}
            new = [f"{str(elements[i]) if elements is not None else ''}{ids[c]}" for i, c in enumerate(col)]
            # the ids depend on the structure, so compare the full strings of this round
            yield sorted(col)
            col = new

    return all(a == b for a, b in zip(colors(R), colors(P)))


def identity_check(BO_R, BO_TS, BO_P, tol=0.02, tol_n=0.03, elements=None):
    """
    Symmetry test for an identity reaction.

    A reaction is taken as an identity reaction when reactant and product are
    the same species with the atoms relabeled (same_species: the same sorted
    bond orders within tol and the same bond graph, element by element when
    `elements` is given). A symmetric transition state then sits at n_TS = 0.5, and the
    forming and breaking progress add to 1. A larger deviation means the
    structure given as the TS is not the symmetric saddle point: one of a
    mirror pair of saddle points, a path point next to the TS, or a wrong
    structure.

    Returns {'identity', 'n_ts', 'sum', 'ok', 'message'}; 'ok' is None when
    the reaction is not an identity reaction.
    """
    R, T, P = _off(BO_R), _off(BO_TS), _off(BO_P)
    ident = same_species(R, P, elements=elements, tol=tol)
    dT, dP = T - R, P - R
    tot = float((dP * dP).sum())
    n = float((dT * dP).sum() / tot) if tot > 0 else np.nan

    def own(sel):
        den = float((dP[sel] * dP[sel]).sum())
        return float((dT[sel] * dP[sel]).sum() / den) if den > 0 else np.nan

    total = own(dP > 0) + own(dP < 0)
    if not ident or not np.isfinite(n):
        return {"identity": False, "n_ts": n, "sum": total, "ok": None, "message": None}
    ok = abs(n - 0.5) <= tol_n and (not np.isfinite(total) or abs(total - 1.0) <= 2 * tol_n)
    msg = None if ok else (
        f"Identity reaction (reactant and product are the same species), but the transition "
        f"state is not symmetric: n_TS = {n:.2f} where 0.50 is expected, and forming plus breaking "
        f"progress = {total:.2f} where 1.00 is expected. Two causes are possible. The reaction "
        f"is stepwise at this level: the structure is one of two mirror-image saddle points with an "
        f"intermediate between them, and its n_TS belongs to one step. Or the structure labelled TS "
        f"is not the saddle point. An IRC from it and an optimization of the symmetric midpoint tell "
        f"the two apart.")
    return {"identity": True, "n_ts": n, "sum": total, "ok": bool(ok), "message": msg}


def hammond_bond_order(im, tol=0.10):
    """
    Balance test: do all bonding channels sit at the same progress?

    The channels measured by imbalance() (forming set, breaking set, and the
    symmetry classes when present) each have their own progress. The test
    compares them, and it uses no energies:

      channels     {name: own progress}
      range        max - min over the channels
      half_range   range / 2: whatever single position is chosen, at least
                   one channel is this far from it ('violation' is the same
                   number under the name used before 0.16)
      verdict      'balanced' (range <= tol and per-bond spread <= tol): one
                   position, n_TS, describes every channel and bond;
                   'imbalanced' otherwise
      reason       why the verdict is 'imbalanced': 'channels' (range > tol,
                   the channels disagree) or 'bonds' (range <= tol but
                   spread > tol: the channels agree, individual bonds do
                   not); None for a balanced verdict
      tol          the tolerance used
      early / late the channel with the smallest / largest progress
      spread       the per-bond weighted spread from imbalance()

    Balance and the Hammond postulate are separate questions. The postulate
    relates the position of the transition state to the reaction energy, so
    testing it needs energies: compare n_TS with the Leffler alpha
    (synchrots.leffler.compare_with_alpha). An imbalanced transition state
    can still have n_TS equal to alpha, and many do.

    Releases before 0.16 called the balanced verdict 'synchronous'.
    """
    chan = {"forming": im["n_forming_own"], "breaking": im["n_breaking_own"]}
    chan.update({k: v for k, v in im["class_own"].items() if np.isfinite(v)})
    chan = {k: v for k, v in chan.items() if np.isfinite(v)}
    if not chan:
        return {"channels": {}, "range": np.nan, "violation": np.nan, "half_range": np.nan,
                "verdict": "undetermined", "reason": None, "tol": tol, "early": None, "late": None,
                "spread": im["spread"], "n_ts": im["n_ts"]}
    lo, hi = min(chan, key=chan.get), max(chan, key=chan.get)
    rng = chan[hi] - chan[lo]
    verdict = "balanced" if rng <= tol and im["spread"] <= tol else "imbalanced"
    reason = None if verdict == "balanced" else "channels" if rng > tol else "bonds"
    return {"channels": chan, "range": float(rng), "violation": float(rng / 2.0),
            "half_range": float(rng / 2.0),
            "verdict": verdict, "reason": reason, "tol": tol, "early": lo, "late": hi,
            "spread": im["spread"], "n_ts": im["n_ts"]}


balance_test = hammond_bond_order   # the name that says what it tests


def imbalance_report(res, tol=0.10):
    """Text report of imbalance() and the balance test for an analyze_reaction() result."""
    im, hb = res.get("imbalance"), res.get("hammond")
    if im is None:
        return "no imbalance analysis available"
    lab = res["labels"]
    fb = im.get("fb_imbalance", im.get("asynchronicity"))
    lines = [f"n_TS                 : {im['n_ts']:.2f}",
             f"per-bond spread      : {im['spread']:.2f}   (0 = every bond at the same progress)",
             "channel progress     : " + "  ".join(f"{k} {v:.2f}" for k, v in hb["channels"].items()),
             f"f/b imbalance        : {fb:+.2f}   (breaking minus forming progress)"]
    if im["leading"] and im["lagging"]:
        i, j, r, w = im["leading"]; k, l, r2, w2 = im["lagging"]
        lines.append(f"leading bond         : {lab[i]}-{lab[j]} at {r:.2f} (weight {w:.2f});  "
                     f"lagging bond: {lab[k]}-{lab[l]} at {r2:.2f} (weight {w2:.2f})")
    if hb["verdict"] in ("balanced", "synchronous"):
        lines.append(f"balance              : balanced; the channels agree within {hb['range']:.2f}, so "
                     f"n_TS = {im['n_ts']:.2f} is one position that every channel shares.")
    elif hb.get("reason", "channels") == "bonds" and im["leading"] and im["lagging"]:
        # the channels agree; the imbalance is between individual bonds
        i, j, r, _ = im["leading"]; k, l, r2, _ = im["lagging"]
        lines.append(f"balance              : imbalanced; the channels agree (they span {hb['range']:.2f}) "
                     f"but the bonds do not: per-bond spread {im['spread']:.2f}, from {lab[k]}-{lab[l]} at "
                     f"{r2:.2f} to {lab[i]}-{lab[j]} at {r:.2f}. n_TS = {im['n_ts']:.2f} is their weighted "
                     f"mean, not a position that every bond shares.")
    elif hb["verdict"] == "imbalanced":
        lines.append(f"balance              : imbalanced; channels span {hb['range']:.2f} "
                     f"({hb['early']} {hb['channels'][hb['early']]:.2f} to {hb['late']} "
                     f"{hb['channels'][hb['late']]:.2f}). n_TS = {im['n_ts']:.2f} is their weighted "
                     f"mean; at least one channel is {hb['range'] / 2:.2f} away from any single position.")
    lines.append("Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the "
                 "Leffler alpha (synchrots.leffler).")
    mp = im.get("mpv")
    if mp and mp["n_bonds"] > 1 and np.isfinite(mp["asynchronicity"]):
        lines.append(f"1989 measures        : degree of advancement {mp['advancement']:.2f}, absolute "
                     f"asynchronicity {mp['asynchronicity']:.2f} (Moyano, Pericas, Valenti; "
                     f"{mp['n_bonds']} bonds)")
    return "\n".join(lines)


def analyze_by_class(cls_R, cls_TS, cls_P, min_change=1e-6, **kw):
    """
    Run the complete analysis on each symmetry class as a reaction of its own:
    bonding() (its own n_TS, forming/breaking split, per-bond contributions),
    antibonding(), imbalance() and hammond_bond_order(), all from the class
    matrices B_c at R, TS and P.

    The class's own n_TS here equals own_progress in bonding_by_class(); its
    forming/breaking split, forming-breaking imbalance, leading and lagging bonds are the
    class-internal versions of the total-matrix quantities. A class with no
    product change (sum dP_c^2 < min_change) is skipped.

    Returns {cls: {'bonding', 'anti', 'imbalance', 'hammond'}}.
    """
    out = {}
    for c in ("sigma", "pi", "delta", "phi"):
        if c not in cls_TS:
            continue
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
        asyn = (f"{im['fb_imbalance']:+.3f}" if np.isfinite(im['fb_imbalance'])
                else "n/a (one set only)")
        print(f"f/b imbalance     : {asyn}   spread {im['spread']:.3f}   "
              f"{hb['verdict']}" + (f" (channels agree within {hb['range']:.2f}; bonds differ)"
                                            if hb.get('reason') == 'bonds' else
                                            f" (channels span {hb['range']:.2f})"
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
    bonds file). Reader keyword arguments go through `kw` is not supported
    here; call synchrots.sources.load_three() and analyze_matrices() for that.
    """
    from .sources import load_three
    R, T, P, lab = load_three(path_R, path_TS, path_P, kind=kind)
    res = analyze_matrices(R, T, P, labels=labels or lab)
    res["source"] = kind
    return res


# --------------------------------------------------------------------------
# convenience
# --------------------------------------------------------------------------
def analyze_reaction(path_R, path_TS, path_P, factor=2.0, labels=None, **kw):
    """
    Parse three outputs (Gaussian logs or MinPop reports, auto-detected) and
    run both channels. With MinPop -symmetry reports the symmetry-resolved
    bonding split is included under 'classes'.

    Returns dict with keys: labels, BO_R, BO_TS, BO_P, bonding, anti,
    source ('gaussian' | 'minpop'), and classes (or None).
    """
    from .gaussian import load_bond_orders, read_output
    from .minpop import is_minpop_output, load_minpop

    paths = (path_R, path_TS, path_P)
    minpop = [is_minpop_output(read_output(p)) for p in paths]
    if any(minpop) and not all(minpop):
        raise ValueError("mixing Gaussian and MinPop files in one reaction")

    cls = None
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

    res = analyze_matrices(BO_R, BO_TS, BO_P, labels=labels or lab, cls=cls, **kw)
    res["source"] = source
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
        print(f"n_TS by symmetry : {parts}")
        print(f"  (sum {sum(c['n_class'].values()):.4f}; own-channel progress "
              + "  ".join(f"{k}: {c['own_progress'][k]:.3f}" for k in c["classes"]
                          if np.isfinite(c["own_progress"][k])) + ")")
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
        print("--- balance of the transition state (bond orders only) -----------")
        print(imbalance_report(res))
    if res.get("class_analysis"):
        class_summary(res)


# Earlier releases spelled these names "analyse_..."; the old names keep working.
analyse_by_class = analyze_by_class
analyse_matrices = analyze_matrices
analyse_files = analyze_files
analyse_reaction = analyze_reaction
