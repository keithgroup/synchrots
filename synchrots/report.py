"""
Interactive HTML report of a reaction pathway.

    synchrots-report R.out TS.out P.out -o report.html
    synchrots-report p00.out p01.out ... p12.out --ts 6 --xyz p00.xyz ... -o report.html

The files are MinPop reports or Gaussian outputs in path order: the first is
the reactant, the last the product, and --ts gives the position of the
transition state (default: the middle file). The report is one self-contained
HTML file (no network access needed) with three linked views driven by one
slider:

  1. the pathway in 3D, played forwards and backwards, with every bond drawn
     at a width set by its bond order and colored as forming or breaking;
  2. a bond-order correlation diagram: bond order against the path points;
  3. a progress map: progress of the forming bonds against progress of the
     breaking bonds (or sigma against pi), with the synchronous diagonal.

Every number comes from synchrots.analyze_matrices on the same matrices; the
report computes nothing of its own beyond applying the n_TS formulas to each
path point in place of the transition state. With three files only, the
motion between R, TS and P is a linear interpolation and the page says so.
"""

import json
import re
from pathlib import Path

import numpy as np

from .decompose import analyze_matrices, bonding, identity_check, imbalance, imbalance_report
from .gaussian import load_bond_orders, parse_geometry, read_output
from .minpop import is_minpop_output, load_minpop

__all__ = ["build_report", "build_report_from_matrices", "rebuild_report", "write_report", "main"]


# ---------------------------------------------------------------------------
# input
# ---------------------------------------------------------------------------
def _read_xyz(path):
    lines = Path(path).read_text().strip().splitlines()
    n = int(lines[0].split()[0])
    sym, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        sym.append(p[0].capitalize())
        xyz.append([float(v) for v in p[1:4]])
    if len(sym) != n:
        raise ValueError(f"{path}: {n} atoms declared, {len(sym)} found")
    return sym, np.array(xyz)


_E_PATTERNS = (r"SCF Done:\s+E\([^)]*\)\s*=\s*(-?\d+\.\d+)",          # Gaussian
               r"converged SCF energy\s*=\s*(-?\d+\.\d+)",            # PySCF / MinPop
               r"SCF energy\s*[:=]\s*(-?\d+\.\d+)")                   # MinPop report line


def _scf_energy(text):
    """Last SCF energy printed in an output (hartree), or None."""
    for pat in _E_PATTERNS:
        hits = re.findall(pat, text)
        if hits:
            return float(hits[-1])
    return None


def _mbs_charges(text):
    """Charges of the last 'MBS Mulliken charges' block of a Gaussian output."""
    lines = text.splitlines()
    hits = [i for i, ln in enumerate(lines) if "MBS Mulliken charges" in ln and "Sum of" not in ln]
    if not hits:
        return None
    q = []
    for ln in lines[hits[-1] + 1:]:
        t = ln.split()
        if len(t) >= 3 and t[0].isdigit() and re.fullmatch(r"[A-Za-z]{1,2}", t[1]):
            q.append(float(t[2]))
        elif q:
            break
    return np.array(q) if q else None


def _natural_charges(text):
    """Natural charges from the last total-density NBO 'Summary of Natural
    Population Analysis' (an open shell prints alpha- and beta-spin summaries
    after it, whose 'charges' are half-populations).

    A closed-shell ROHF run in Gaussian gives NBO the alpha density only, so
    the printed charge is Z minus half the population. The true charge is
    then the printed charge minus the printed total population."""
    from .sources import _nbo_half_density, _total_density_hits
    lines = text.splitlines()
    hits = [i for i, ln in enumerate(lines) if "Summary of Natural Population Analysis" in ln]
    if not hits:
        return None
    hits = _total_density_hits(lines, hits)
    half = _nbo_half_density(lines, hits[-1])
    q = []
    for ln in lines[hits[-1] + 1:]:
        m = re.match(r"^\s*([A-Z][a-z]?)\s+(\d+)\s+(-?\d+\.\d+)((?:\s+-?\d+\.\d+)+)\s*$", ln)
        if m:
            charge, total = float(m.group(3)), float(m.group(4).split()[-1])
            q.append(charge - total if half else charge)
        elif q:
            break
    return np.array(q) if q else None


KINDS = ("auto", "minpop", "gaussian", "nao", "mayer", "pauling", "reaxff", "matrix")


def _load_point(path, factor, kind="auto"):
    """One path point: bond orders and, where the file has them, the sigma/pi
    matrices, geometry, SCF energy and atomic charges."""
    from .sources import (_H_WIBERG, load_matrix, mayer_from_gaussian, pauling_from_xyz,
                          reaxff_from_lammps, wiberg_from_gaussian)
    ext = Path(path).suffix.lower()
    blank = {"classes": None, "symbols": None, "xyz": None, "energy": None, "charges": None}
    if kind == "pauling" or (kind == "auto" and ext == ".xyz"):
        M, labels = pauling_from_xyz(path)           # bond orders from the geometry itself
        sym, xyz = _read_xyz(path)
        return dict(blank, bo=np.asarray(M, float), labels=list(labels), symbols=sym, xyz=xyz,
                    kind="Pauling bond orders (from the geometries)")
    if kind == "reaxff":
        M, _ = reaxff_from_lammps(path)
        return dict(blank, bo=np.asarray(M, float), labels=[str(i + 1) for i in range(M.shape[0])],
                    kind="ReaxFF bond orders (LAMMPS)")
    if kind == "matrix" or (kind == "auto" and ext in (".npy", ".npz", ".csv", ".json", ".h5", ".hdf5", ".dat")):
        M = np.asarray(load_matrix(path), float)
        M = M - np.diag(np.diag(M))
        return {"bo": M, "labels": [str(i + 1) for i in range(M.shape[0])], "classes": None,
                "symbols": None, "xyz": None, "energy": None, "charges": None, "kind": "saved matrices"}
    text = read_output(path)
    classes = charges = None
    if kind == "auto":
        kind = ("minpop" if is_minpop_output(text) else
                "gaussian" if "MBS Condensed to atoms" in text else
                "nao" if _H_WIBERG.search(text) else None)
        if kind is None:
            # no bond orders in this file: build_report falls back to Pauling bond orders
            _, sym, xyz = parse_geometry(text)
            return dict(blank, bo=None, labels=None, symbols=sym, xyz=xyz, energy=_scf_energy(text), kind=None)
    if kind == "minpop":
        r = load_minpop(path, factor=factor)
        bo, labels, classes, charges = r["bo"], r["labels"], r["classes"], r["charges"]
        name = "MinPop reports"
    elif kind == "gaussian":
        bo, labels, _ = load_bond_orders(path, factor=factor)
        charges = _mbs_charges(text)
        name = "Gaussian minimal-basis (MBS) populations"
    elif kind == "mayer":
        bo, _ = mayer_from_gaussian(text)
        if bo is None:
            raise ValueError(f"{path}: no 'Atomic Valencies and Mayer Atomic Bond Orders' block found")
        _, sym0, _ = parse_geometry(text)
        labels = [f"{a}{i + 1}" for i, a in enumerate(sym0)] if sym0 else [str(i + 1) for i in range(len(bo))]
        charges = _mbs_charges(text)
        name = "Gaussian output (Mayer bond orders)"
    elif kind == "nao":
        bo, labels = wiberg_from_gaussian(text)
        if bo is None:
            raise ValueError(f"{path}: no 'Wiberg bond index matrix in the NAO basis' found")
        charges = _natural_charges(text)
        name = "NBO output (Wiberg bond indices in the NAO basis, natural charges)"
    else:
        raise ValueError(f"unknown kind {kind!r}; choose from {KINDS}")
    _, sym, xyz = parse_geometry(text)
    if charges is not None and len(charges) != len(labels):
        charges = None
    return {"bo": np.asarray(bo, float), "labels": list(labels), "classes": classes,
            "symbols": sym, "xyz": xyz, "energy": _scf_energy(text), "charges": charges, "kind": name}


def _kabsch(P, Q, rounds=4, tol=1.0):
    """
    Rotate and translate P onto Q (both (N,3)); returns the moved P. The fit is
    repeated on the atoms that stay within `tol` Angstrom, so a fragment that
    arrives or leaves does not drag the rest of the molecule out of register.
    """
    P, Q = np.asarray(P, float), np.asarray(Q, float)
    use = np.ones(len(P), bool)
    out = P
    for _ in range(rounds):
        cp, cq = P[use].mean(0), Q[use].mean(0)
        U, _, Vt = np.linalg.svd((P[use] - cp).T @ (Q[use] - cq))
        d = np.sign(np.linalg.det(U @ Vt))
        R = U @ np.diag([1.0, 1.0, d]) @ Vt
        out = (P - cp) @ R + cq
        new = np.linalg.norm(out - Q, axis=1) < tol
        if new.sum() < max(4, len(P) // 3) or np.array_equal(new, use):
            break
        use = new
    return out


def _order_warnings(names, symbols, bos, xyzs=None, jump=3.0):
    """
    Look for signs that the atoms are not numbered the same way in every path
    point. Two checks between neighboring points:

      - Bond orders. If exchanging two atoms of the same element in the later
        point makes its bond-order matrix agree much better with the earlier
        one, the two files most likely number those atoms differently. This is
        the check that matters: with a different numbering the bond orders are
        compared between the wrong pairs and the analysis is wrong.
      - Geometry (when coordinates are given). Atoms that move more than `jump`
        Angstrom in one step, after the two structures are superimposed. That
        is a discontinuity in the path (another conformer or orientation, or a
        fragment arriving), not by itself a numbering problem.

    Returns a list of sentences.
    """
    out, gaps = [], []
    sym = list(symbols)
    N = len(sym)
    for k in range(len(bos) - 1):
        B0, B1 = np.asarray(bos[k], float), np.array(bos[k + 1], float)
        swaps = []
        for _ in range(8):
            D = B0 - B1
            base = float((D ** 2).sum())
            rows = np.sqrt((D ** 2).sum(1))
            cand = [i for i in range(N) if rows[i] > 0.3]
            best = None
            for a in range(len(cand)):
                for b in range(a + 1, len(cand)):
                    i, j = cand[a], cand[b]
                    if sym[i] != sym[j]:
                        continue
                    q = np.arange(N); q[i], q[j] = j, i
                    gain = base - float(((B0 - B1[np.ix_(q, q)]) ** 2).sum())
                    if gain > 0.3 and gain > 0.5 * base * (rows[i] ** 2 + rows[j] ** 2) / max((rows ** 2).sum(), 1e-12) \
                            and (best is None or gain > best[0]):
                        best = (gain, i, j, q)
            if best is None:
                break
            swaps.append((best[1], best[2]))
            B1 = B1[np.ix_(best[3], best[3])]
        if swaps:
            pairs = ", ".join(f"{sym[i]}{i + 1} and {sym[j]}{j + 1}" for i, j in swaps[:6])
            more = f" and {len(swaps) - 6} more pairs" if len(swaps) > 6 else ""
            out.append(f"Atom numbering: between {names[k]} and {names[k + 1]}, the bond orders agree much better "
                       f"when {pairs}{more} are exchanged. These files probably number those atoms differently, "
                       f"so their bond orders are compared between the wrong pairs. Renumber the atoms so that "
                       f"every file uses the same order, then rerun. (A reaction that only trades places "
                       f"between equivalent atoms can also trigger this note.)")
        if xyzs is not None:
            d = np.linalg.norm(np.asarray(xyzs[k + 1]) - np.asarray(xyzs[k]), axis=1)
            if d.max() > jump:
                i = int(d.argmax())
                gaps.append(f"{names[k]} and {names[k + 1]} ({int((d > jump).sum())} atoms, up to {d[i]:.1f} \u00c5 for "
                            f"{sym[i]}{i + 1})")
    if gaps:
        out.append(f"Discontinuity: atoms move more than {jump:g} \u00c5 in one step between " + "; ".join(gaps) +
                   ". Those structures are not neighboring points of one path (another conformer or orientation, "
                   "or a fragment arriving), so the 3D view cuts from one to the other instead of gliding. The "
                   "bond-order analysis is unaffected as long as the atom numbering is the same.")
    return out


def _segment_cuts(xyzs, symbols, samples=6):
    """
    For each pair of neighboring points, True when a straight-line interpolation
    between them would push atoms through each other (a contact much shorter
    than at either end) or move an atom by more than 2.5 Angstrom. The page shows
    such a step as a cut instead of a glide.
    """
    cuts = []
    n = len(symbols)
    iu = np.triu_indices(n, 1)
    def dmin(X):
        D = np.linalg.norm(X[:, None, :] - X[None, :, :], axis=-1)[iu]
        return D
    for k in range(len(xyzs) - 1):
        A, B = np.asarray(xyzs[k]), np.asarray(xyzs[k + 1])
        if np.linalg.norm(B - A, axis=1).max() > 2.5:
            cuts.append(True); continue
        dA, dB = dmin(A), dmin(B)
        floor = 0.75 * np.minimum(dA, dB)
        bad = False
        for u in np.linspace(0, 1, samples + 2)[1:-1]:
            dm = dmin(A + u * (B - A))
            if np.any((dm < floor) & (dm < 1.6)):
                bad = True; break
        cuts.append(bad)
    return cuts


def _num(x):
    """float or None (JSON has no NaN)."""
    if x is None:
        return None
    x = float(x)
    return x if np.isfinite(x) else None


def _mat(M):
    return [[round(float(v), 5) for v in row] for row in np.asarray(M)]


# ---------------------------------------------------------------------------
# analysis of the pathway
# ---------------------------------------------------------------------------
def build_report(outputs, xyz=None, ts=None, title=None, factor=2.0, min_weight=1e-2,
                 kind="auto", energies=None, energy_label=None, scf_energy=True, charges=None,
                 sigma_unit=None, pi_unit=0.5, track=None, names=None):
    """
    Build the report from path-ordered files. Returns the HTML text.

    Three ways to use it:
      (i)   three files, R, TS and P. The SCF energy printed in each file is
            used for the optional energy layer.
      (ii)  the same, plus refined energies (`energies`): for example
            DLPNO-CCSD(T), a composite method or another functional.
      (iii) either of these for a whole pathway: more than three files in
            path order, with `ts` naming the optimized saddle point.

    outputs    : files in path order, reactant first, product last
    kind       : 'auto' (detect), 'minpop' (MinPop report), 'gaussian'
                 (Gaussian MBS populations), 'nao' (NBO output: Wiberg indices
                 in the NAO basis, natural charges), 'mayer' (Gaussian output
                 with the Mayer bond-order block), 'pauling' (.xyz geometries),
                 'reaxff' (LAMMPS fix reaxff/bonds files) or 'matrix' (saved
                 bond-order matrices, for IAO or any other scheme)
    xyz        : optional .xyz files, one per output; by default the geometry
                 printed in each output is used
    ts         : index of the optimized transition state in `outputs`
                 (default: the middle). Never chosen from the energies.
    energies   : refined energies in hartree: one per output, or three (R, TS, P)
    energy_label : name of the refined method, shown on the page
    scf_energy : read the SCF energy from each output (default True)
    charges    : atomic charges per output, list of (N,) arrays, when the
                 files do not carry them (for example with kind='matrix')
    min_weight : smallest share of the total product change for a bond to
                 count as reacting
    track      : bonds to show when the page opens, as 'C1-H4' labels or (i, j)
                 atom numbers counted from 1 (default: the bonds that change
                 most). The reader can change the selection on the page.
    names      : a short name for each path point (default: R, TS, P and
                 the point numbers)
    sigma_unit, pi_unit : bond order drawn as one full line in the 3D view.
                 sigma_unit defaults to 0.6 for minimal-basis populations
                 (MinPop, Gaussian MBS) and to 1.0 for the other bond orders,
                 whose scale puts a single bond near 1.
    """
    outputs = [str(p) for p in outputs]
    if len(outputs) < 3:
        raise ValueError("need at least three files: reactant, transition state, product")
    pts = [_load_point(p, factor, kind) for p in outputs]
    syms0 = pts[0]["symbols"]
    for p, path in zip(pts[1:], outputs[1:]):
        if syms0 and p["symbols"] and list(p["symbols"]) != list(syms0):
            bad = [i + 1 for i, (a, b) in enumerate(zip(syms0, p["symbols"])) if a != b]
            raise ValueError(f"{path}: the elements are not in the same order as in {outputs[0]} "
                             f"(first difference at atom {bad[0] if bad else '?'}). Every file must list the "
                             f"atoms in the same order; the bond orders are compared pair by pair.")
    if xyz:
        if len(xyz) != len(outputs):
            raise ValueError("give one .xyz file per output")
        for p, x in zip(pts, xyz):
            p["symbols"], p["xyz"] = _read_xyz(x)
    extra = []
    missing = [Path(o).name for o, p in zip(outputs, pts) if p["bo"] is None]
    if missing:
        # No bond orders were given: default to Pauling bond orders from the geometries, for
        # every point, so that all points use the same definition.
        from . import pauling as _pb
        for o, p in zip(outputs, pts):
            if p["symbols"] is None or p["xyz"] is None:
                raise ValueError(f"{o}: no bond orders (MinPop report, Gaussian MBS section or NBO Wiberg "
                                 f"matrix) and no geometry found, so Pauling bond orders cannot be used "
                                 f"either. Give --kind, a geometry with --xyz, or a saved matrix "
                                 f"with --kind matrix.")
            sym = [str(a).capitalize() for a in p["symbols"]]
            M = np.asarray(_pb.bond_order_matrix(sym, [tuple(c) for c in p["xyz"]], full=True), float)
            p.update(bo=M - np.diag(np.diag(M)), labels=[f"{a}{i + 1}" for i, a in enumerate(sym)],
                     classes=None, charges=None, kind="Pauling bond orders (from the geometries)")
        some = len(missing) < len(outputs)
        extra.append("Bond orders: " + ("none were found in " + ", ".join(missing[:6])
                                       + (" and others" if len(missing) > 6 else "") if some
                                       else "the input files hold none") +
                     ", so Pauling bond orders from the geometries are used for every point. They follow "
                     "distances only; give outputs with MinPop, MBS, NBO or Mayer bond orders, or --kind, "
                     "for electronic bond orders.")
    if not scf_energy:
        for p in pts:
            p["energy"] = None
    if charges is not None:
        if len(charges) != len(outputs):
            raise ValueError("give one set of charges per output")
        for p, q in zip(pts, charges):
            p["charges"] = np.asarray(q, float)
    if sigma_unit is None:
        sigma_unit = 0.6 if pts[0]["kind"].startswith(("MinPop", "Gaussian minimal-basis")) else 1.0
    labels = pts[0]["labels"]
    if pts[0]["symbols"] and all(l.isdigit() for l in labels) and len(pts[0]["symbols"]) == len(labels):
        labels = [f"{s}{i + 1}" for i, s in enumerate(pts[0]["symbols"])]
    return build_report_from_matrices(labels, pts, ts=ts, symbols=pts[0]["symbols"], title=title,
                                      min_weight=min_weight, source=pts[0]["kind"],
                                      files=[Path(p).name for p in outputs],
                                      refined=energies, refined_label=energy_label,
                                      sigma_unit=sigma_unit, pi_unit=pi_unit, track=track, names=names,
                                      extra_warnings=extra)


def build_report_from_matrices(labels, points, ts=None, symbols=None, title=None, min_weight=1e-2,
                               source="bond-order matrices", files=None, note=None,
                               refined=None, refined_label=None, scf_label="SCF",
                               sigma_unit=0.6, pi_unit=0.5, track=None, names=None, extra_warnings=None):
    """
    Build the report from matrices already in memory (for other programs and
    plug-ins). Returns the HTML text.

    labels : atom labels, ['C1', 'C2', ...]
    points : path-ordered list of dicts, reactant first, product last, with
               'bo'      (N,N) bond-order matrix (required)
               'classes' {'sigma': (N,N), 'pi': (N,N), ...} or None
               'xyz'     (N,3) coordinates in Angstrom or None
               'energy'  SCF energy in hartree or None
               'charges' (N,) atomic charges or None
    ts     : index of the transition state in `points` (default: the middle)
    refined : refined energies in hartree, one per point or three (R, TS, P);
             they take the place of the SCF energies in the Leffler/Marcus
             layer. refined_label names the method.
    note   : one sentence shown under the 3D view (for example how the path
             points were made)
    sigma_unit, pi_unit : the bond order drawn as one full line in the 3D
             view. A sigma bond order of sigma_unit is one full line; every
             further pi_unit of pi bond order adds a line, so a double bond
             shows two lines and a triple bond three. Fractions are drawn as
             thinner, dashed lines. Without sigma/pi matrices the total bond
             order is divided by sigma_unit. This is a drawing convention; no
             number on the page depends on it.
    """
    pts = [dict(p) for p in points]
    n = len(pts)
    if n < 3:
        raise ValueError("need at least three path points: reactant, transition state, product")
    ts = n // 2 if ts is None else int(ts)
    if not 0 < ts < n - 1:
        raise ValueError("ts must lie strictly between the first and the last point")
    labels = list(labels)
    N = len(labels)
    for k, p in enumerate(pts):
        p["bo"] = np.asarray(p["bo"], float)
        if p["bo"].shape != (N, N):
            raise ValueError(f"point {k}: bond-order matrix is {p['bo'].shape}, expected ({N}, {N})")
        for key in ("classes", "xyz", "energy", "charges"):
            p.setdefault(key, None)
        if p["classes"] is not None:
            p["classes"] = {c: np.asarray(m, float) for c, m in p["classes"].items()}
    geom = all(p["xyz"] is not None and len(p["xyz"]) == N for p in pts)
    if geom:
        pts[0]["xyz"] = np.asarray(pts[0]["xyz"], float)
        for i in range(1, n):
            pts[i]["xyz"] = _kabsch(np.asarray(pts[i]["xyz"], float), pts[i - 1]["xyz"])
        c = np.mean([p["xyz"].mean(0) for p in pts], axis=0)
        for p in pts:
            p["xyz"] = p["xyz"] - c
    symbols = list(symbols) if symbols else [re.sub(r"\d", "", l) for l in labels]
    pnames = list(names) if names else ["R" if k == 0 else "TS" if k == ts else "P" if k == n - 1 else str(k)
                                        for k in range(n)]
    if len(pnames) != n:
        raise ValueError("give one name per path point")
    warnings = list(extra_warnings or []) + _order_warnings(pnames, symbols, [p["bo"] for p in pts],
                                                            [p["xyz"] for p in pts] if geom else None)
    cuts = _segment_cuts([p["xyz"] for p in pts], symbols) + [False] if geom else [False] * n
    tracked = []
    for item in (track or []):
        if isinstance(item, str):
            a, _, b = item.replace("\u2013", "-").partition("-")
            if a.strip() not in labels or b.strip() not in labels:
                raise ValueError(f"track: {item!r} does not name two atoms of {labels[:4]}...")
            i, j = labels.index(a.strip()), labels.index(b.strip())
        else:
            i, j = int(item[0]) - 1, int(item[1]) - 1
        tracked.append(sorted((i, j)))

    has_cls = all(p["classes"] is not None for p in pts)
    R, T, P = pts[0], pts[ts], pts[-1]
    cls = (R["classes"], T["classes"], P["classes"]) if has_cls else None
    res = analyze_matrices(R["bo"], T["bo"], P["bo"], labels=labels, cls=cls)
    b, im, hm = res["bonding"], res["imbalance"], res["hammond"]
    ident = identity_check(R["bo"], T["bo"], P["bo"], elements=R.get("symbols") or (list(symbols) if symbols else None))
    if ident["message"]:
        warnings.append(ident["message"])
    # the reverse reaction P -> R through the same transition state, from the same code
    rcls = (P["classes"], T["classes"], R["classes"]) if has_cls else None
    rres = analyze_matrices(P["bo"], T["bo"], R["bo"], labels=labels, cls=rcls)
    rim = rres["imbalance"]
    reverse = {"n_ts": _num(rres["bonding"]["n_ts"]),
               "n_forming_own": _num(rim.get("n_forming_own")), "n_breaking_own": _num(rim.get("n_breaking_own")),
               "fb_imbalance": _num(rim.get("fb_imbalance")),
               "asynchronicity": _num(rim.get("fb_imbalance")),          # name used before 0.16
               "channels": {k: _num(v) for k, v in (rres["hammond"].get("channels") or {}).items()},
               "verdict": rres["hammond"].get("verdict"), "reason": rres["hammond"].get("reason")}
    has_e = all(p["energy"] is not None for p in pts)
    has_q = all(p["charges"] is not None and len(p["charges"]) == N for p in pts)
    E2 = [None] * n                                   # refined energies, where given
    if refined is not None:
        refined = [float(x) for x in refined]
        if len(refined) == n:
            E2 = list(refined)
        elif len(refined) == 3:
            E2[0], E2[ts], E2[-1] = refined
        else:
            raise ValueError(f"refined energies: give {n} values (one per point) or 3 (R, TS, P)")
    K = 627.5095
    energy = None                                      # optional layer: Marcus / Leffler alpha
    if refined is not None or has_e:
        from .leffler import compare_with_alpha, leffler_alpha

        def marcus(eR, eT, eP, label):
            dE, dEa = (eP - eR) * K, (eT - eR) * K
            la = leffler_alpha(dE, dEa, unit="kcal")
            a = _num(la["alpha"])
            return {"label": label, "reaction": round(dE, 2), "barrier": round(dEa, 2),
                    "barrier_rev": round(dEa - dE, 2),          # E_TS - E_P: not the forward barrier
                    "dE0": _num(la["dE0_kcal"]), "alpha": a, "alpha_rev": None if a is None else 1.0 - a,
                    "region": str(la["region"]), "_alpha": la["alpha"]}

        sets = []
        if refined is not None:
            sets.append(marcus(E2[0], E2[ts], E2[-1], refined_label or "refined"))
        if has_e:
            sets.append(marcus(R["energy"], T["energy"], P["energy"], scf_label))
        main = sets[0]                                 # refined energies take precedence
        cmp_ = compare_with_alpha(res, main["_alpha"])
        for st in sets:
            st.pop("_alpha")
        energy = dict(main)
        energy.update({"controlling": cmp_["controlling"], "deviating": cmp_["deviating"],
                       "deviation": _num(cmp_["deviation"]), "verdict": cmp_["verdict"],
                       "scf_label": scf_label if has_e else None,
                       "refined_label": (refined_label or "refined") if refined is not None else None,
                       "sets": sets})

    # path coordinate: cumulative displacement of the aligned geometries, as a fraction of the total
    if geom and n > 3:
        step = [0.0] + [float(np.sqrt(((pts[k]["xyz"] - pts[k - 1]["xyz"]) ** 2).sum())) for k in range(1, n)]
        tot_s = sum(step)
        arc = [float(x) / tot_s for x in np.cumsum(step)] if tot_s > 0 else None
    else:
        arc = None
    # every path point through the same formulas, in place of the TS
    frames = []
    for k, p in enumerate(pts):
        bk = bonding(R["bo"], p["bo"], P["bo"])
        ck = (R["classes"], p["classes"], P["classes"]) if has_cls else None
        ik = imbalance(R["bo"], p["bo"], P["bo"], cls=ck)
        own = ik.get("class_own") or {}
        frames.append({
            "name": "R" if k == 0 else "TS" if k == ts else "P" if k == n - 1 else str(k),
            "tag": pnames[k], "cut": bool(cuts[k]),
            "xyz": _mat(p["xyz"]) if geom else None,
            "B": _mat(p["bo"]),
            "Bc": {c: _mat(p["classes"][c]) for c in ("sigma", "pi") if c in p["classes"]} if has_cls else None,
            "n": _num(bk["n_ts"]),
            "nf": _num(ik.get("n_forming_own")), "nb": _num(ik.get("n_breaking_own")),
            "ns": _num(own.get("sigma")), "np": _num(own.get("pi")),
            "sf": _num((ik.get("class_form_own") or {}).get("sigma")),
            "sb": _num((ik.get("class_break_own") or {}).get("sigma")),
            "pf": _num((ik.get("class_form_own") or {}).get("pi")),
            "pb": _num((ik.get("class_break_own") or {}).get("pi")),
            "s": None if arc is None else round(arc[k], 5),
            "E": round((p["energy"] - R["energy"]) * K, 2) if has_e else None,
            "E2": round((E2[k] - E2[0]) * K, 2) if E2[k] is not None else None,
            "q": [round(float(v), 4) for v in p["charges"]] if has_q else None,
        })

    bonds = []
    for i in range(N):
        for j in range(i + 1, N):
            w = 2.0 * float(b["weight"][i, j])      # both (i,j) and (j,i), as bond_table does
            if w < min_weight:
                continue
            dP = float(b["dP"][i, j])
            bonds.append({"i": i, "j": j, "label": f"{labels[i]}–{labels[j]}",
                          "kind": "forming" if dP > 0 else "breaking",
                          "dP": round(dP, 4), "dT": round(float(b["dT"][i, j]), 4),
                          "ratio": _num(b["ratio"][i, j]), "weight": round(w, 4),
                          "contrib": round(2.0 * float(b["contrib"][i, j]), 4)})
    bonds.sort(key=lambda d: -d["weight"])

    data = {
        "title": title or "Reaction pathway",
        "atoms": [{"sym": s, "label": l} for s, l in zip(symbols, labels)],
        "frames": frames, "ts": ts, "interpolated": n == 3, "geom": geom, "note": note,
        "bonds": bonds, "source": source, "has_cls": has_cls, "warnings": warnings, "track": tracked, "has_e": energy is not None, "has_q": has_q, "energy": energy,
        "units": {"sigma": float(sigma_unit), "pi": float(pi_unit)},
        "summary": {
            "n_ts": _num(b["n_ts"]), "forming": _num(b["forming"]), "breaking": _num(b["breaking"]),
            "w_forming": _num(b["w_forming"]), "w_breaking": _num(b["w_breaking"]),
            "n_forming_own": _num(im.get("n_forming_own")), "n_breaking_own": _num(im.get("n_breaking_own")),
            "fb_imbalance": _num(im.get("fb_imbalance")),
            "asynchronicity": _num(im.get("fb_imbalance")),             # name used before 0.16
            "spread": _num(im.get("spread")),
            "sigma_pair": {"forming": _num((im.get("class_form_own") or {}).get("sigma")),
                           "breaking": _num((im.get("class_break_own") or {}).get("sigma"))},
            "pi_pair": {"forming": _num((im.get("class_form_own") or {}).get("pi")),
                        "breaking": _num((im.get("class_break_own") or {}).get("pi"))},
            "mpv": {k: (int(v) if k == "n_bonds" else _num(v)) for k, v in (im.get("mpv") or {}).items()},
            "identity": {"is": ident["identity"], "ok": ident["ok"], "sum": _num(ident["sum"])},
            "min_bo": round(float(min(p["bo"][np.triu_indices(N, 1)].min() for p in pts)), 3),
            "verdict": hm.get("verdict"), "reason": hm.get("reason"), "tol": _num(hm.get("tol")),
            "range": _num(hm.get("range")),
            "early": hm.get("early"), "late": hm.get("late"),
            "channels": {k: _num(v) for k, v in (hm.get("channels") or {}).items()},
            "n_class": {k: _num(v) for k, v in (res["classes"]["n_class"].items() if res.get("classes") else [])},
            "reverse": reverse,
        },
        "report": imbalance_report(res),
        "files": files or [],
    }
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    return _TEMPLATE.replace("__TITLE__", _esc(data["title"])).replace("__DATA__", payload)


def rebuild_report(html, **kw):
    """
    Rebuild a report written by an earlier SynchroTS from the data it carries.

    Every report holds its bond orders, sigma and pi matrices, geometries, charges and energies, so
    the analysis and the page can be made again with the present code, without the calculation
    outputs. `html` is the text of the old report; keyword arguments override what it stored
    (title=, track=, min_weight=, ...). Returns the new HTML text.
    """
    from .export import report_data
    D = report_data(html)
    F = D["frames"]
    K = 627.5095
    labels = [a["label"] for a in D["atoms"]]
    pts = []
    for f in F:
        pts.append({"bo": np.asarray(f["B"], float),
                    "classes": {c: np.asarray(m, float) for c, m in f["Bc"].items()} if f.get("Bc") else None,
                    "xyz": np.asarray(f["xyz"], float) if f.get("xyz") is not None else None,
                    "energy": f["E"] / K if f.get("E") is not None else None,
                    "charges": f.get("q")})
    En = D.get("energy") or {}
    refined = None
    if any(f.get("E2") is not None for f in F):
        if all(f.get("E2") is not None for f in F):
            refined = [f["E2"] / K for f in F]
        else:
            refined = [F[0]["E2"] / K, F[D["ts"]]["E2"] / K, F[-1]["E2"] / K]
    args = dict(ts=D["ts"], symbols=[a["sym"] for a in D["atoms"]], title=D.get("title"),
                source=D.get("source", "bond-order matrices"), files=D.get("files"), note=D.get("note"),
                names=[f.get("tag") for f in F], refined=refined, refined_label=En.get("refined_label"),
                scf_label=En.get("scf_label") or "SCF",
                sigma_unit=(D.get("units") or {}).get("sigma", 1.0), pi_unit=(D.get("units") or {}).get("pi", 1.0),
                track=[f"{labels[i]}-{labels[j]}" for i, j in (D.get("track") or [])] or None)
    args.update(kw)
    return build_report_from_matrices(labels, pts, **args)


def _esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def write_report(outputs, out="report.html", export=None, **kw):
    """Write the HTML report; 'export' adds other formats next to it (see synchrots.export)."""
    html = build_report(outputs, **kw)
    Path(out).write_text(html, encoding="utf-8")
    if export:
        from .export import export_report
        export_report(html, str(Path(out).with_suffix("")), formats=export, html_name=Path(out).name)
    m = re.search(r'"warnings":(\[.*?\]),"track"', html)
    if m:
        import sys
        for w in json.loads(m.group(1)):
            print("warning: " + w, file=sys.stderr)
    return out


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(
        prog="synchrots-report",
        description="Interactive HTML report of a reaction pathway from bond orders: 3D pathway, "
                    "bond-order correlation diagram and progress map.")
    ap.add_argument("outputs", nargs="+",
                    help="MinPop reports or Gaussian outputs in path order: reactant first, product last")
    ap.add_argument("--ts", type=int, default=None,
                    help="position of the optimized transition state among the files, counted from 0 (default: the middle file)")
    ap.add_argument("--xyz", nargs="+", default=None,
                    help=".xyz geometries, one per output (default: the geometry printed in each output)")
    ap.add_argument("--title", default=None, help="title shown at the top of the report")
    ap.add_argument("--track", default=None,
                    help="bonds to show when the page opens, by atom labels: 'C1-H4,C2-H4' (default: the bonds "
                         "that change most; the reader can change the selection on the page)")
    ap.add_argument("--names", default=None,
                    help="comma-separated short names of the path points, one per file")
    ap.add_argument("--kind", choices=KINDS, default="auto",
                    help="what the files are: minpop (MinPop reports), gaussian (Gaussian MBS populations), "
                         "nao (NBO output: Wiberg indices in the NAO basis), mayer (Gaussian output with the "
                         "Mayer bond-order block), pauling (.xyz geometries; bond orders from distances), "
                         "reaxff (LAMMPS fix reaxff/bonds files; give --xyz for the 3D view), matrix (saved "
                         "bond-order matrices, for IAO or any other scheme); default: detect "
                         "(.xyz files are read as pauling)")
    ap.add_argument("--energies", default=None,
                    help="refined energies (DLPNO-CCSD(T), a composite method, another functional): text file "
                         "with one energy in hartree per output, or three values for R, TS and P")
    ap.add_argument("--energy-label", default=None, help="name of the refined method, shown on the page")
    ap.add_argument("--no-scf-energy", action="store_true",
                    help="do not read the SCF energy from the outputs")
    ap.add_argument("--charges", default=None,
                    help="text file of atomic charges, one line per output and one column per atom, for files "
                         "that carry no charges (for example --kind matrix)")
    ap.add_argument("--sigma-unit", type=float, default=None,
                    help="bond order drawn as one full line in the 3D view (default 0.6 for minimal-basis "
                         "populations, 1.0 for other bond orders)")
    ap.add_argument("--pi-unit", type=float, default=0.5,
                    help="pi bond order that adds one more line, for double and triple bonds (default 0.5)")
    ap.add_argument("--factor", type=float, default=2.0,
                    help="bond order = condensed off-diagonal element x factor (default 2)")
    ap.add_argument("--min-weight", type=float, default=1e-2,
                    help="smallest share of the total product change for a bond to count as reacting (default 0.01)")
    ap.add_argument("--export", default=None,
                    help="also write these formats next to the HTML file, comma-separated: pdf, md, xyz, csv, "
                         "json, or all. GitHub shows pdf and md; pdf and md need matplotlib")
    ap.add_argument("-o", "--out", default="report.html", help="HTML file to write (default report.html)")
    ap.add_argument("--rebuild", action="store_true",
                    help="the files given are reports written by an earlier SynchroTS: make each one again "
                         "with this version, from the data inside it, and write it in place (or to --out "
                         "for a single file). The calculation outputs are not needed")
    a = ap.parse_args(argv)
    if a.rebuild:
        from .export import export_report
        for f in a.outputs:
            html = rebuild_report(Path(f).read_text(encoding="utf-8"), **({"title": a.title} if a.title else {}))
            out = Path(a.out) if len(a.outputs) == 1 and a.out != "report.html" else Path(f)
            out.write_text(html, encoding="utf-8")
            if a.export:
                export_report(html, str(out.with_suffix("")), formats=a.export, html_name=out.name)
            print(f"rebuilt {out}")
        return
    energies = [float(x) for x in Path(a.energies).read_text().split()] if a.energies else None
    charges = np.loadtxt(a.charges, ndmin=2) if a.charges else None
    out = write_report(a.outputs, out=a.out, xyz=a.xyz, ts=a.ts, title=a.title,
                       factor=a.factor, min_weight=a.min_weight, energies=energies,
                       kind=a.kind, energy_label=a.energy_label, scf_energy=not a.no_scf_energy,
                       charges=charges, track=a.track.split(",") if a.track else None,
                       names=a.names.split(",") if a.names else None,
                       sigma_unit=a.sigma_unit, pi_unit=a.pi_unit, export=a.export)
    print(f"wrote {out}")


# ---------------------------------------------------------------------------
# page
# ---------------------------------------------------------------------------
_TEMPLATE = r"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<style>
:root{--bg:#fbfaf7;--card:#fff;--ink:#1d2330;--mute:#5d6675;--line:#dcd8cf;--form:#1f6fb5;--brk:#d9661a;
--spec:#9aa1ab;--anti:#7a4fb3;--accent:#1d2330}
*{box-sizing:border-box}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.5 system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif}
main{max-width:1180px;margin:0 auto;padding:22px 18px 60px}
h1{font-size:25px;margin:0 0 2px;font-weight:650;letter-spacing:-.01em}
h2{font-size:16px;margin:0 0 2px;font-weight:650}
.sub{color:var(--mute);font-size:13.5px;margin:0 0 10px}
.grid{display:grid;grid-template-columns:repeat(12,1fr);gap:14px}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:14px 16px;min-width:0}
.c12{grid-column:span 12}.c7{grid-column:span 7}.c5{grid-column:span 5}.c6{grid-column:span 6}
@media(max-width:900px){.c7,.c5,.c6{grid-column:span 12}}
.kpis{display:flex;flex-wrap:wrap;gap:10px 28px;align-items:flex-end;margin:10px 0 4px}
.kpi b{display:block;font-size:30px;font-weight:650;line-height:1.05;font-variant-numeric:tabular-nums}
.kpi span{font-size:12.5px;color:var(--mute)}
.verdict{margin:10px 0 0;padding:10px 12px;border-left:4px solid var(--accent);background:#f3f1ea;border-radius:0 6px 6px 0;font-size:14.5px}
.verdict.im{border-color:var(--brk)}.verdict.sy{border-color:var(--form)}
canvas{width:100%;height:380px;display:block;border-radius:8px;border:1px solid var(--line);background:#fff;touch-action:none;cursor:grab}
svg{width:100%;height:auto;display:block}
svg text{font:12.5px system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif;fill:var(--ink)}
.m{font-family:"STIX Two Math","Latin Modern Math","Cambria Math","Times New Roman",Times,serif;font-size:1.25em;white-space:nowrap}.m sub,.m sup{font-size:.76em;line-height:0}
svg .m{font-size:1.12em}svg tspan.m[font-size]{font-size:.8em}
#dirs table{width:auto;margin:6px 0 2px;font-size:14px}#dirs td,#dirs th{padding:3px 16px 3px 0;border-bottom:1px solid var(--line)}#dirs th{font-size:13px}#dirs td:first-child{color:var(--ink)}
.eq{font-size:14.5px;margin:8px 0 0}.eq table{width:auto;font-size:14.5px}.eq td,.eq th{border:0;padding:2px 14px 2px 0;text-align:right}.eq th{font-size:12.5px}.eq td:first-child,.eq th:first-child{text-align:left;color:var(--mute);font-size:12.5px}
svg .mute{fill:var(--mute)}svg .sm{font-size:11.5px}
.bar{position:sticky;bottom:0;z-index:5;background:rgba(251,250,247,.94);backdrop-filter:blur(4px);border-top:1px solid var(--line);
padding:8px 18px 10px;margin:14px -18px 0}
.ctl{display:flex;align-items:center;gap:12px;max-width:1180px;margin:0 auto}
button,select{font:inherit;border:1px solid var(--line);background:#fff;color:var(--ink);border-radius:7px;padding:5px 11px;cursor:pointer}
button:hover{border-color:#aaa}
input[type=range]{flex:1;accent-color:var(--ink);min-width:80px}
.where{font-variant-numeric:tabular-nums;min-width:150px;font-size:13.5px;color:var(--mute)}
.ticks{display:flex;justify-content:space-between;max-width:1180px;margin:0 auto;padding:0 162px 0 138px;font-size:12px;color:var(--mute)}
.key{display:flex;flex-wrap:wrap;gap:4px 16px;font-size:12.5px;color:var(--mute);margin-top:6px}
.key i{display:inline-block;width:22px;height:0;border-top:4px solid;vertical-align:middle;margin-right:5px}
.seg{display:inline-flex;border:1px solid var(--line);border-radius:7px;overflow:hidden}
.seg button{border:0;border-radius:0;padding:3px 10px;font-size:13px}.seg button.on{background:var(--ink);color:#fff}
.hd{display:flex;justify-content:space-between;align-items:flex-start;gap:10px;flex-wrap:wrap}
.segs{display:flex;flex-wrap:wrap;gap:8px 30px;align-items:center}.segl{display:inline-flex;align-items:center;gap:7px;font-size:12.5px;color:var(--mute);white-space:nowrap}
table{border-collapse:collapse;width:100%;font-size:13.5px;font-variant-numeric:tabular-nums}
th,td{text-align:right;padding:4px 8px;border-bottom:1px solid var(--line)}th:first-child,td:first-child{text-align:left}
th{font-weight:600;color:var(--mute);font-size:12.5px}
details{margin-top:8px}summary{cursor:pointer;color:var(--mute);font-size:13.5px}
pre{white-space:pre-wrap;font:12.5px/1.45 ui-monospace,Menlo,Consolas,monospace;background:#f3f1ea;padding:10px;border-radius:6px;margin:8px 0 0}
.note{font-size:12.5px;color:var(--mute);margin:6px 0 0}
.track{margin-top:14px;border-top:1px solid var(--line);padding-top:10px;font-size:13.5px;color:var(--mute)}.trh{display:flex;flex-wrap:wrap;gap:2px 12px;align-items:baseline}.trh b{color:var(--ink);font-size:15px}
#chips{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0}.chip{display:inline-flex;align-items:center;gap:5px;border:1px solid var(--line);border-radius:14px;padding:2px 9px 2px 6px;background:#fff;color:var(--ink);cursor:pointer;font-size:13px;user-select:none}
.chip i{width:10px;height:10px;border-radius:50%;display:inline-block}.chip small{color:var(--mute)}.chip.off{background:transparent;color:var(--mute)}.chip.off i{opacity:.35}.chip:hover{border-color:#888}
.trc{display:flex;flex-wrap:wrap;gap:6px 18px;align-items:center}.trc select,.v3 select{padding:1px 6px}.trc button,.v3 button{padding:1px 9px}
.spd{font-size:13px;color:var(--mute);white-space:nowrap}.spd select{padding:1px 6px}#prev,#next{padding:1px 10px}
.v3{display:flex;flex-wrap:wrap;gap:4px 12px;align-items:center;font-size:13px;color:var(--mute)}
#warn p{margin:10px 0 0;padding:9px 12px;border-left:4px solid #b7791f;background:#fdf6e3;border-radius:0 6px 6px 0;font-size:13.5px}#warn b{color:#8a5a00}
.pbar{display:flex;gap:10px;align-items:center;float:right;margin:2px 0 8px 16px;font-size:13.5px;color:var(--mute);position:relative}.grid{clear:both}
#pbtn{background:var(--ink);color:#fff;border-color:var(--ink);white-space:nowrap}
#popt{margin:0}#popt summary{padding:6px 0;white-space:nowrap}
.pgrid{display:flex;flex-direction:column;gap:8px;position:absolute;right:0;top:100%;z-index:20;width:min(540px,92vw);background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px 14px;box-shadow:0 8px 24px rgba(0,0,0,.12)}.pgrid span{display:flex;flex-wrap:wrap;gap:3px 14px;align-items:center}.pgrid b{color:var(--ink);font-weight:600;flex-basis:100%}
.pgrid textarea{font:inherit;width:100%;border:1px solid var(--line);border-radius:7px;padding:5px 8px}.pgrid select{padding:1px 6px}
#title:hover{outline:1px dashed var(--line);outline-offset:3px}#title:focus{outline:2px solid var(--form);outline-offset:3px}
#snap,#pnotes{display:none}
#copt{margin:0}#copt summary{padding:6px 0;white-space:nowrap}.crow{display:flex;flex-wrap:wrap;gap:4px 12px}.crow label{display:inline-flex;align-items:center;gap:4px}.pgrid input[type=color]{width:26px;height:22px;padding:0;border:1px solid var(--line);border-radius:5px;background:#fff;cursor:pointer}
.dl{display:flex;gap:6px;align-items:center;justify-content:flex-end;font-size:12.5px;color:var(--mute);margin:4px 0 0}.dl select,.dl input,.dl button{font-size:12.5px;padding:1px 7px}.dl input{width:62px;border:1px solid var(--line);border-radius:7px;font-family:inherit}.dl .msg{margin-right:auto}
#snap figure{margin:0;text-align:center;font-size:12px;color:var(--mute);break-inside:avoid}#snap img{width:100%;display:block;border-radius:6px}#snap figcaption b{color:var(--ink)}
@media print{
 *{-webkit-print-color-adjust:exact;print-color-adjust:exact}
 body{background:#fff;font-size:12.5px}main{max-width:none;padding:0}
 .pbar,.bar,.trc,.trh span,.v3,.seg,.dl,button,#mol,.chip.off,.chip input,.scr,#geomnote,.noprint,details:not([open]),details>summary{display:none!important}
 #title{outline:0!important;font-size:21px}h2{font-size:14.5px}
 #pnotes:not(:empty){display:block;margin:0 0 8px;font-size:12.5px;white-space:pre-wrap}
 .grid{display:block}.grid.two{display:grid;grid-template-columns:1fr 1fr;gap:6px 14px}.grid.two>.card{grid-column:auto}.grid.two>.c12,.grid.two>#s3d{grid-column:span 2}
 .card{border:0;border-top:1px solid var(--line);border-radius:0;padding:8px 0 10px;break-inside:avoid;page-break-inside:avoid}
 .card:first-child{border-top:0;padding-top:0}#s3d,.card.c12{break-inside:auto;page-break-inside:auto}#s3d h2,#s3d .hd{break-after:avoid}
 .kpi b{font-size:23px}.verdict,#warn p{font-size:12px;padding:6px 10px;margin-top:7px}
 #snap{display:grid;grid-template-columns:repeat(3,1fr);gap:6px 10px;margin-top:4px}#snap.one{grid-template-columns:minmax(0,62%);justify-content:center}
 .grid:not(.two) #smap svg,.grid:not(.two) #ecard svg{max-width:62%;margin:0 auto}.grid:not(.two) #sbars svg{max-width:70%}
 .grid:not(.two) #sbo svg,.grid:not(.two) #qcard svg{max-width:88%;margin:0 auto}
 .chip{border-color:var(--line);padding:1px 8px 1px 6px;font-size:12px}.track{margin-top:8px;padding-top:6px}
 pre{font-size:10.5px;break-inside:auto}.note{font-size:11px}
}
</style></head><body><main>
<div class="pbar">
 <button id="pbtn" type="button">Print / save as PDF</button>
 <details id="popt"><summary>Print layout</summary>
  <div class="pgrid">
   <span><b>Include</b>
    <label><input type="checkbox" data-sec="s3d" checked> structures</label>
    <label><input type="checkbox" data-sec="smap" checked> progress map</label>
    <label><input type="checkbox" data-sec="sbo" checked> bond orders</label>
    <label><input type="checkbox" data-sec="sbars" checked> shares</label>
    <label><input type="checkbox" data-sec="qcard" checked> charges</label>
    <label><input type="checkbox" data-sec="ecard" checked> energy</label>
    <label><input type="checkbox" id="ptbl"> bond table and text report</label>
    <label><input type="checkbox" id="pdirs" checked> forward/reverse table</label></span>
   <span><b>Structures</b>
    <label><input type="radio" name="psnap" value="rtp" checked> reactant, transition state, product</label>
    <label><input type="radio" name="psnap" value="all"> every path point</label>
    <label><input type="radio" name="psnap" value="cur"> the point on screen</label></span>
   <span><b>Page</b> <select id="porient"><option value="portrait">portrait</option><option value="landscape">landscape</option></select>
    <select id="pcols"><option value="1">one column</option><option value="2">two columns</option></select></span>
   <span class="pwide"><b>Note printed under the title</b><textarea id="pnote" rows="2" placeholder="method, basis set, anything the reader should know (optional)"></textarea></span>
   <span class="pwide">The page prints as it looks now: the bonds you track, the rotation and zoom of the 3D view, the labels, and the diagram modes. Click the title to edit it. In the print dialog choose "Save as PDF".</span>
  </div></details>
 <details id="copt"><summary>Colors</summary>
  <div class="pgrid">
   <span><b>Atoms</b><span id="catoms" class="crow"></span>
    <label>set <select id="cpre"><option value="default">SynchroTS</option><option value="jmol">Jmol</option><option value="gray">carbon light gray</option></select></label></span>
   <span><b>Bonds, lines and bars</b><span id="clines" class="crow"></span>
    <label>set <select id="lpre"><option value="default">SynchroTS</option><option value="oi">color-blind safe (Okabe-Ito)</option><option value="rb">red and blue</option></select></label></span>
   <span class="pwide"><button id="creset" type="button">Reset all colors</button> The colors apply to the page, to printed pages and to saved figures. This browser remembers them for other SynchroTS reports.</span>
  </div></details>
</div>
<h1 id="title" contenteditable="true" spellcheck="false" title="click to edit"></h1>
<p class="sub" id="subtitle"></p>
<p id="pnotes"></p>
<div class="grid">
 <section class="card c12">
  <div class="kpis" id="kpis"></div>
  <div id="dirs"></div>
  <p class="verdict" id="verdict"></p>
  <p class="verdict" id="everdict" style="display:none"></p>
  <p class="note" id="mpvnote"></p>
  <div id="warn"></div>
  <div class="track">
   <div class="trh"><b>Bonds to track</b><span>Tick the atom pairs to follow. The 3D view, the bond-order diagram, the bars and the charges show these.</span></div>
   <div id="chips"></div>
   <div class="trc">
    <span>Quick choice: weight of at least <select id="thr" aria-label="smallest weight"><option value="0.01">1%</option><option value="0.05">5%</option><option value="0.1">10%</option><option value="0.25">25%</option></select></span>
    <button id="tnone" type="button">Clear</button>
    <span>Add a pair: <select id="pa" aria-label="first atom"></select> <select id="pb" aria-label="second atom"></select> <button id="padd" type="button">Add</button></span>
    <label><input type="checkbox" id="focus"> fade everything else</label>
    <span id="focusn"></span>
   </div>
  </div>
 </section>
 <section class="card c7" id="s3d">
  <div class="hd"><div><h2>The pathway in 3D</h2><p class="sub"><span class="scr">Drag to rotate. </span>Bond width follows the bond order at the current point.</p></div>
   <div class="v3"><label>labels <select id="lab"><option value="tracked">tracked atoms</option><option value="heavy">no hydrogens</option><option value="all">all</option><option value="none">none</option></select></label>
    <label>background <select id="bg"><option value="#ffffff">white</option><option value="#e9ebee">light gray</option><option value="#8a8f98">gray</option><option value="#2b2e33">dark gray</option><option value="#000000">black</option></select></label>
    <label><input type="checkbox" id="ekey" checked> element key</label>
    <label><input type="checkbox" id="smooth" checked> glide between points</label>
    <button id="zin" type="button" aria-label="zoom in">+</button><button id="zout" type="button" aria-label="zoom out">−</button><button id="zfit" type="button">fit</button></div></div>
  <canvas id="mol"></canvas>
  <div id="snap"></div>
  <div class="key"><span><i style="border-color:var(--form)"></i>forming (bond order rises R to P)</span>
   <span><i style="border-color:var(--brk)"></i>breaking (bond order falls)</span>
   <span><i style="border-color:var(--spec)"></i>unchanged</span>
   <span><i style="border-color:var(--anti);border-top-style:dashed;border-top-width:2px"></i>antibonding (negative)</span></div>
  <p class="note" id="multnote"></p>
  <p class="note" id="geomnote"></p>
 </section>
 <section class="card c5" id="smap">
  <h2>Progress map</h2>
  <div class="hd"><p class="sub" id="mapsub"></p><div class="seg" id="mapseg"></div></div>
  <svg id="map" viewBox="0 0 420 400"></svg>
  <p class="note">On the diagonal, both sets of bonds are at the same fraction of their change (in step). The distance of the transition state from the diagonal is the imbalance between the two sets.</p>
  <p class="note" id="mapout"></p>
 </section>
 <section class="card c7" id="sbo">
  <div class="hd"><div><h2>Bond orders along the path</h2><p class="sub"><span id="bosub"></span> One line per bond. Colored lines carry the reaction; gray lines are bonds that stay as they are.</p></div>
   <div class="segs"><span class="segl">bond order <span class="seg" id="boseg"></span></span><span class="segl" id="xsegl">horizontal axis <span class="seg" id="xseg" title="horizontal axis of the three path plots"></span></span></div></div>
  <svg id="bo" viewBox="0 0 660 360"></svg>
 </section>
 <section class="card c5" id="sbars">
  <h2>Which bonds carry the progress</h2>
  <p class="sub"><span id="barsub"></span></p>
  <svg id="bars" viewBox="0 0 420 300"></svg>
  <details id="dtbl"><summary>Table and full text report</summary><div id="tbl"></div><pre id="rep"></pre></details>
 </section>
 <section class="card c7" id="qcard">
  <h2>Atomic charges along the path</h2>
  <p class="sub"><span id="qsub"></span> One line per atom of the tracked bonds (every atom when nothing is faded). <span class="qneg" style="color:#0f8a7e;font-weight:600">This color</span>: the atom gains electrons from reactant to product. <span class="qpos" style="color:#b0307a;font-weight:600">This color</span>: it loses electrons. Black: its charge changes along the way but returns. Gray: it stays within 0.03 e. The number is the change from R to P.</p>
  <svg id="qd" viewBox="0 0 660 330"></svg>
 </section>
 <section class="card c5" id="ecard">
  <h2>Energy along the path</h2><p class="sub"><span id="esub"></span> The bond-order analysis does not use it. The forward and reverse barriers differ by the reaction energy; the intrinsic barrier is the Marcus barrier the reaction would have at zero reaction energy, and it gives the Leffler α.</p>
  <svg id="en" viewBox="0 0 420 330"></svg>
  <div class="eq" id="eeq"></div>
 </section>
</div>
<p class="note" style="margin-top:14px">Made with SynchroTS (C. V. Mhatre, B. Zulueta, J. A. Keith), github.com/keithgroup/synchrots.</p>
<div class="bar"><div class="ctl">
 <button id="play" aria-label="play or pause">Play</button>
 <select id="mode" aria-label="playback"><option value="pp">back and forth</option><option value="f">forward</option><option value="b">backward</option></select>
 <label class="spd">speed <select id="speed" aria-label="playback speed"><option value="0.1">0.1×</option><option value="0.25">0.25×</option><option value="0.5">0.5×</option><option value="1" selected>1×</option><option value="2">2×</option><option value="4">4×</option></select></label>
 <button id="prev" type="button" aria-label="previous point">‹</button><button id="next" type="button" aria-label="next point">›</button>
 <input type="range" id="sl" min="0" max="1000" value="0" aria-label="position along the path">
 <span class="where" id="where"></span></div></div>
</main>
<script>
const D=__DATA__;
const $=id=>document.getElementById(id), NS="http://www.w3.org/2000/svg";
const css=n=>getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL={forming:css("--form"),breaking:css("--brk"),spec:css("--spec"),anti:css("--anti"),ink:css("--ink"),mute:css("--mute"),line:css("--line")};
const F=D.frames,NF=F.length,NA=D.atoms.length,S=D.summary;
const kc=v=>(v<0?"−":"")+Math.abs(v).toFixed(1);
const f2=x=>x==null?"n/a":x.toFixed(2), pct=x=>x==null?"n/a":Math.round(100*x)+"%";
/* a progress value is a ratio of bond-order changes: it passes 100% (or 0%) where a bond order passes its product (or reactant) value */
const OUT=x=>x!=null&&(x>1.005||x<-0.005);
const chDone=x=>x==null?"n/a":x>1.005?`past its product value (${pct(x)})`:x<-0.005?`behind its reactant value (${pct(x)})`:`${pct(x)} done`;
const tileDone=(x,what)=>x>1.005?what+" past their product value at the TS":x<-0.005?what+" behind their reactant value at the TS":what+" done at the TS";
/* ---- every atom pair: change R to P, weight in n_TS, share, progress; then the set of tracked bonds ---- */
const PAIR={},kindOf={},wOf={};
(function(){const R=F[0].B,T0=F[D.ts].B,P=F[NF-1].B;let norm=0;
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const d=P[i][j]-R[i][j];norm+=2*d*d}
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const dP=P[i][j]-R[i][j],dT=T0[i][j]-R[i][j],key=i+"-"+j;
  let mx=0;for(const f of F)mx=Math.max(mx,Math.abs(f.B[i][j]));if(mx<0.03&&Math.abs(dP)<0.01)continue;
  const kind=Math.abs(dP)<0.02?"same":dP>0?"forming":"breaking",w=norm>0?2*dP*dP/norm:0;
  PAIR[key]={i,j,key,label:D.atoms[i].label+"–"+D.atoms[j].label,kind,dP,dT,weight:w,contrib:norm>0?2*dT*dP/norm:0,ratio:Math.abs(dP)>1e-6?dT/dP:null,mx};
  kindOf[key]=kind;wOf[key]=w}})();
const CAND=Object.values(PAIR).filter(b=>b.weight>=0.005).sort((a,b)=>b.weight-a.weight).slice(0,40);
let thr=CAND.filter(b=>b.weight>=0.01).length>6?0.05:0.01,focus=NA>12,hov=null;
const tracked=new Set(D.track&&D.track.length?D.track.map(q=>q[0]+"-"+q[1]).filter(k=>PAIR[k]):CAND.filter(b=>b.weight>=thr).map(b=>b.key));
const picked=key=>tracked.has(key);
const shownBonds=()=>[...tracked].map(k=>PAIR[k]).filter(Boolean).sort((a,b)=>b.weight-a.weight);
const QC={neg:"#0f8a7e",pos:"#b0307a"};
const kcol=k=>k==="same"?COL.ink:COL[k];
let t=0,playing=false,dir=1,smooth=true;
/* ---- math: a small LaTeX subset (\Delta, greek, _{ }, ^{ }, \mathrm{ }, \ddagger) set in a math serif ---- */
const TX=String.raw,TEXSYM={Delta:"Δ",sigma:"σ",pi:"π",delta:"δ",phi:"φ",alpha:"α",ddagger:"‡",to:"→",cdot:"·",rightarrow:"→",pm:"±"};
function texParse(src){const out=[];let i=0;
 function grp(){if(src[i]==="{"){let d=1,j=i+1;while(j<src.length&&d){if(src[j]==="{")d++;else if(src[j]==="}")d--;j++}const g=src.slice(i+1,j-1);i=j;return g}
  if(src[i]==="\\"){const m=/^\\[a-zA-Z]+/.exec(src.slice(i));i+=m[0].length;return m[0]}return src[i++]}
 function run(str,lvl,rm){const save=[src,i];src=str;i=0;
  while(i<src.length){const c=src[i];
   if(c==="_"||c==="^"){i++;const g=grp(),s2=[src,i];run(g,c==="_"?"sub":"sup",rm);[src,i]=s2}
   else if(c==="\\"){const m=/^\\([a-zA-Z]+|[,;! ])/.exec(src.slice(i));i+=m[0].length;const nm=m[1];
    if(nm==="mathrm"||nm==="text"){const g=grp(),s2=[src,i];run(g,lvl,true);[src,i]=s2}
    else if(nm===","||nm===";"||nm===" ")out.push({t:" ",it:false,lvl});
    else if(TEXSYM[nm])out.push({t:TEXSYM[nm],it:!rm&&/^[a-z]/.test(nm)&&nm.length>2&&!["ddagger","to","cdot","rightarrow","pm"].includes(nm),lvl})}
   else if(c==="{"){const g=grp(),s2=[src,i];run(g,lvl,rm);[src,i]=s2}
   else if(c===" "&&!rm){i++}
   else{i++;out.push({t:c==="-"?"−":c,it:!rm&&/[A-Za-z]/.test(c),lvl})}}
  [src,i]=save}
 run(src,"",false);return out}
function tex(src){return'<span class="m">'+texParse(src).map(n=>{const e=n.t.replace(/&/g,"&amp;").replace(/</g,"&lt;"),x=n.it?`<i>${e}</i>`:e;return n.lvl?`<${n.lvl}>${x}</${n.lvl}>`:x}).join("")+"</span>"}
function texSvg(parent,attrs,src,tail){const t=el(parent,"text",attrs);let shift=0;
 texParse(src).forEach(n=>{const want=n.lvl==="sub"?0.28:n.lvl==="sup"?-0.42:0,a={class:"m"};
  if(n.it)a["font-style"]="italic";if(n.lvl)a["font-size"]="72%";if(want!==shift){a.dy=(want-shift).toFixed(2)+"em";shift=want}
  el(t,"tspan",a,n.t)});
 if(tail){const a={};if(shift){a.dy=(-shift).toFixed(2)+"em"}el(t,"tspan",a,tail)}return t}
/* every bare sigma, pi and alpha on the page is set as a math symbol */
function greek(root){const w=document.createTreeWalker(root,NodeFilter.SHOW_TEXT),todo=[];let n;
 while((n=w.nextNode())){if(!/[σπα]/.test(n.nodeValue))continue;const pe=n.parentElement;
  if(!pe||pe.closest(".m,script,style,pre,select"))continue;todo.push(n)}
 todo.forEach(n=>{const svg=n.parentElement.namespaceURI===NS,frag=document.createDocumentFragment();
  n.nodeValue.split(/([σπα])/).forEach(part=>{if(!part)return;
   if(/^[σπα]$/.test(part)){const e=svg?document.createElementNS(NS,"tspan"):document.createElement("span");
    e.setAttribute("class","m");if(svg)e.setAttribute("font-style","italic");else e.innerHTML="<i>"+part+"</i>";if(svg)e.textContent=part;frag.appendChild(e)}
   else frag.appendChild(svg&&n.parentElement.tagName==="text"?Object.assign(document.createElementNS(NS,"tspan"),{textContent:part}):document.createTextNode(part))});
  n.parentNode.replaceChild(frag,n)})}
function el(p,tag,a,txt){const e=document.createElementNS(NS,tag);for(const k in a)e.setAttribute(k,a[k]);if(txt!=null)e.textContent=txt;p.appendChild(e);return e}
function lerp(key,sub){const k=Math.min(NF-2,Math.floor(t));let u=t-k;if(key==="xyz"&&(F[k].cut||!smooth))u=u<0.5?0:1;const A=sub?F[k][key][sub]:F[k][key],B=sub?F[k+1][key][sub]:F[k+1][key];
 return A.map((r,i)=>r.map((v,j)=>v+(B[i][j]-v)*u))}
function lerps(key){const k=Math.min(NF-2,Math.floor(t)),u=t-k,a=F[k][key],b=F[k+1][key];return a==null||b==null?null:a+(b-a)*u}

/* ---- header ---- */
$("title").textContent=D.title;
$("subtitle").textContent=`${NA} atoms, ${NF} path points from ${D.source}. The transition-state analysis uses bond orders only`+(D.has_e?"; the energies enter only the separate energy layer.":"; no energies are used.");
(function(){
 const NTS=tex(TX`n_{\mathrm{TS}}`),NAME={forming:"forming",breaking:"breaking",sigma:"σ",pi:"π"};
 const k=[[f2(S.n_ts),NTS+": position of the transition state (0 = reactant, 1 = product)"]];
 if(S.n_forming_own!=null)k.push([pct(S.n_forming_own),tex(TX`n_{\mathrm{form}}`)+": "+tileDone(S.n_forming_own,"forming bonds")]);
 if(S.n_breaking_own!=null)k.push([pct(S.n_breaking_own),tex(TX`n_{\mathrm{break}}`)+": "+tileDone(S.n_breaking_own,"breaking bonds")]);
 const FB=S.fb_imbalance!=null?S.fb_imbalance:S.asynchronicity;
 if(FB!=null)k.push([(FB>0?"+":"−")+f2(Math.abs(FB)),"forming–breaking imbalance, "+tex(TX`n_{\mathrm{break}}-n_{\mathrm{form}}`)]);
 if(D.has_cls&&S.channels.sigma!=null)k.push([pct(S.channels.sigma)+" / "+pct(S.channels.pi),tex(TX`n_{\sigma}`)+" / "+tex(TX`n_{\pi}`)+": σ and π systems done at the TS"]);
 const En=D.energy;if(En&&En.alpha!=null)k.push([f2(En.alpha),"Leffler "+tex(TX`\alpha`)+` of the forward reaction, from ${En.label} energies`]);
 $("kpis").innerHTML=k.map(x=>`<div class="kpi"><b>${x[0]}</b><span>${x[1]}</span></div>`).join("");
 const v=$("verdict"),im=S.verdict==="imbalanced";v.classList.add(im?"im":"sy");
 const lead=D.bonds.filter(b=>b.ratio!=null).sort((a,b)=>b.ratio-a.ratio);
 let s=im&&(S.reason?S.reason==="bonds":S.range<=0.1)&&lead.length>1?`<b>Imbalanced transition state.</b> The channels agree (they differ by ${f2(S.range)}), but the individual bonds are not in step: they are between ${pct(lead[lead.length-1].ratio)} and ${pct(lead[0].ratio)} done, a per-bond spread of ${f2(S.spread)}. ${NTS} = ${f2(S.n_ts)} is their weighted mean, not a position that every bond shares.`
  :im?`<b>Imbalanced transition state.</b> The bonding changes are not in step: the ${NAME[S.late]||S.late} channel is ${chDone(S.channels[S.late])} while the ${NAME[S.early]||S.early} channel is ${chDone(S.channels[S.early])}. ${NTS} = ${f2(S.n_ts)} is a weighted mean of channels that differ by ${f2(S.range)}.`
  :`<b>Balanced transition state.</b> All bonding channels are at about the same fraction of their change (they differ by ${f2(S.range)}), so ${NTS} = ${f2(S.n_ts)} is one position that they share: ${S.n_ts<0.4?"early (reactant-like)":S.n_ts>0.6?"late (product-like)":"central"}.`;
 if(lead.length>1)s+=` Leading bond: ${lead[0].label} (${pct(lead[0].ratio)}). Lagging bond: ${lead[lead.length-1].label} (${pct(lead[lead.length-1].ratio)}).`;
 if(S.sigma_pair&&S.sigma_pair.forming!=null&&S.sigma_pair.breaking!=null)s+=` σ bonds: ${pct(S.sigma_pair.forming)} formed, ${pct(S.sigma_pair.breaking)} broken.`;
 if(S.pi_pair&&S.pi_pair.forming!=null&&S.pi_pair.breaking!=null)s+=` π bonds: ${pct(S.pi_pair.forming)} formed, ${pct(S.pi_pair.breaking)} broken.`;
 s+=` Balance says whether the bonds move together. It is not a test of Hammond's postulate`+(D.energy&&D.energy.alpha!=null?"; that test is in the energy layer below.":", which needs energies.");
 v.innerHTML=s;
 {const M=S.mpv,notes=[];
  if(M&&M.n_bonds>1&&M.asynchronicity!=null)notes.push(`Measures of Moyano, Pericàs and Valentí (1989) over the ${M.n_bonds} bonds with a weight of at least 1%: degree of advancement ${f2(M.advancement)} (plain average of the per-bond progress; ${NTS} is the weighted average) and absolute asynchronicity ${f2(M.asynchronicity)} (0 when all bonds are in step).`);
  if(S.min_bo!=null&&S.min_bo<-0.02)notes.push(`Negative bond orders (down to ${S.min_bo.toFixed(2)}) are antibonding interactions between the two atoms.`);
  notes.push("Progress values are ratios of bond-order changes, so they do not depend on the scale of the bond orders (a single bond need not be 1).");
  {const CH=[["nf","forming"],["nb","breaking"],["sf","σ forming"],["sb","σ breaking"],["pf","π forming"],["pb","π breaking"]],hit=[];
   CH.forEach(([k,nm])=>{let hiK=-1,loK=-1;F.forEach((f,i)=>{const v=f[k];if(v==null)return;if(v>1.02&&(hiK<0||v>F[hiK][k]))hiK=i;if(v<-0.02&&(loK<0||v<F[loK][k]))loK=i});
    const at=i=>i===D.ts?"the transition state":"path point "+F[i].name;
    if(hiK>=0)hit.push(`the ${nm} bonds reach ${pct(F[hiK][k])} at ${at(hiK)}`);if(loK>=0)hit.push(`the ${nm} bonds reach ${pct(F[loK][k])} at ${at(loK)}`)});
   if(hit.length)notes.push(`<b>Progress outside 0 to 100%.</b> Here ${hit.slice(0,4).join("; ")}. This is not an error. A bond order need not move steadily between its reactant and product values: where it passes the product value on the way (a broken bond that turns more antibonding than it is in the product, or a forming bond that is briefly stronger), its progress passes 100%, and where it first moves away from the product value its progress is below 0%. Read such a value as "past the product value" or "behind the reactant value", not as a percentage done.`)}
  $("mpvnote").innerHTML=notes.join(" ")}
  if(En){let e=`<b>Energy layer (${En.label}).</b> Forward barrier ${tex(TX`\Delta E^{\ddagger}_{\mathrm{f}}`)} = ${kc(En.barrier)}, reverse barrier ${tex(TX`\Delta E^{\ddagger}_{\mathrm{r}}`)} = ${kc(En.barrier_rev)} and reaction energy ${tex(TX`\Delta E_{\mathrm{rxn}}`)} = ${kc(En.reaction)} kcal/mol`+(En.dE0!=null?`; intrinsic barrier ${tex(TX`\Delta E^{\ddagger}_{0}`)} = ${kc(En.dE0)} kcal/mol. `:". ");
  if(En.alpha!=null){e+=`Marcus theory gives a Leffler ${tex(TX`\alpha`)} of ${f2(En.alpha)}, the position of the transition state on the energy scale. `+
    (Math.abs(En.deviation)<=0.1?`<b>Hammond–Leffler test: passed.</b> ${NTS} = ${f2(S.n_ts)} agrees with ${tex(TX`\alpha`)} (within 0.10).`:`<b>Hammond–Leffler test: not passed.</b> ${NTS} = ${f2(S.n_ts)} is ${En.deviation>0?"later":"earlier"} than ${tex(TX`\alpha`)} by ${f2(Math.abs(En.deviation))}.`)+
    (En.controlling?` The ${NAME[En.controlling]||En.controlling} channel (${pct(S.channels[En.controlling])}) is closest to ${tex(TX`\alpha`)}, so the energy follows it; the ${NAME[En.deviating]||En.deviating} channel (${pct(S.channels[En.deviating])}) is farthest.`:"")}
  else e+=`The Leffler ${tex(TX`\alpha`)} is not defined for these energies (${En.region==="none"?"no barrier above the product, or no Marcus root":En.region+" region"}).`;
  $("everdict").innerHTML=e;$("everdict").style.display="block"}
 {const Rv=S.reverse,En2=D.energy,cols=[[TX`n_{\mathrm{TS}}`,S.n_ts,Rv.n_ts],[TX`n_{\mathrm{form}}`,S.n_forming_own,Rv.n_forming_own],[TX`n_{\mathrm{break}}`,S.n_breaking_own,Rv.n_breaking_own]];
  if(D.has_cls&&S.channels.sigma!=null)cols.push([TX`n_{\sigma}`,S.channels.sigma,Rv.channels.sigma],[TX`n_{\pi}`,S.channels.pi,Rv.channels.pi]);
  if(En2&&En2.alpha!=null)cols.push([TX`\alpha`,En2.alpha,En2.alpha_rev]);
  $("dirs").innerHTML="<table><tr><th>direction</th>"+cols.map(c=>"<th>"+tex(c[0])+"</th>").join("")+"</tr>"+
   "<tr><td>forward, R → P</td>"+cols.map(c=>"<td>"+f2(c[1])+"</td>").join("")+"</tr>"+
   "<tr><td>reverse, P → R</td>"+cols.map(c=>"<td>"+f2(c[2])+"</td>").join("")+"</tr></table>"+
   `<p class="note">The reverse reaction passes through the same transition state, so its ${tex(TX`n_{\mathrm{TS}}`)} is one minus the forward value. The bonds that form in one direction break in the other: the reverse ${tex(TX`n_{\mathrm{form}}`)} is one minus the forward ${tex(TX`n_{\mathrm{break}}`)}, and the reverse ${tex(TX`n_{\mathrm{break}}`)} is one minus the forward ${tex(TX`n_{\mathrm{form}}`)}. The forming–breaking imbalance is the same in both directions. The tiles, the map and the bars show the forward direction.</p>`}
 $("rep").textContent=D.report;
 $("tbl").innerHTML=`<table><tr><th>bond A–B</th><th>kind</th><th>change R to P, ${tex(TX`\Delta B_{AB}`)}</th><th>done at TS, ${tex(TX`r_{AB}`)}</th><th>weight, ${tex(TX`w_{AB}`)}</th><th>share of ${NTS}, ${tex(TX`c_{AB}`)}</th></tr>`+
  D.bonds.map(b=>`<tr><td>${b.label}</td><td>${b.kind}</td><td>${b.dP>0?"+":""}${b.dP.toFixed(3)}</td><td>${pct(b.ratio)}</td><td>${b.weight.toFixed(3)}</td><td>${b.contrib.toFixed(3)}</td></tr>`).join("")+"</table>";
 $("geomnote").textContent=!D.geom?"No geometries were found in the files, so the 3D view is empty. Pass --xyz.":
  (F.some(f=>f.cut)?"Where two neighboring points are far apart, or a straight glide would push atoms through each other, the view cuts from one to the other. ":"")+(D.note?D.note:D.interpolated?"Only R, TS and P were computed. The motion between them is a straight-line interpolation of the geometries and bond orders, not a computed path.":
  "Geometries and bond orders are the computed path points; the motion between neighboring points is interpolated.");
})();

/* ---- 3D ---- */
let pscale=0,BG="#ffffff";const cv=$("mol"),cx=cv.getContext("2d");
const bgDark=()=>{const n=parseInt(BG.slice(1),16);return(0.299*(n>>16)+0.587*(n>>8&255)+0.114*(n&255))<120};
const CPK={H:"#f2f2f2",C:"#5b6068",N:"#3b62d6",O:"#e0382e",F:"#5fbf5f",Cl:"#3fae3f",Br:"#a2452b",I:"#7a3fa0",S:"#e3c22d",P:"#f08a2c",Si:"#c9a878",B:"#f2a8a8",Li:"#b98be0",Na:"#9b6fe0"};
const RAD={H:.30,C:.42,N:.41,O:.40,F:.38,Cl:.52,Br:.58,I:.66,S:.52,P:.52,Si:.55,Li:.55,Na:.62,K:.72,Mg:.58,Al:.58,Zn:.56,Cu:.56,Fe:.58,Pd:.62,Pt:.62};
let rot=[[1,0,0],[0,1,0],[0,0,1]];
function mm(a,b){return a.map((r,i)=>b[0].map((_,j)=>r[0]*b[0][j]+r[1]*b[1][j]+r[2]*b[2][j]))}
function rx(a){const c=Math.cos(a),s=Math.sin(a);return[[1,0,0],[0,c,-s],[0,s,c]]}
function ry(a){const c=Math.cos(a),s=Math.sin(a);return[[c,0,s],[0,1,0],[-s,0,c]]}
let zoom=1;const EXT=[],CEN=[];
if(D.geom){F.forEach(f=>{const c=[0,0,0];f.xyz.forEach(p=>{c[0]+=p[0]/NA;c[1]+=p[1]/NA;c[2]+=p[2]/NA});let e=0;
  f.xyz.forEach(p=>{e=Math.max(e,Math.hypot(p[0]-c[0],p[1]-c[1],p[2]-c[2]))});EXT.push(e+0.55);CEN.push(c)});
 /* start with the largest spread of the molecule in the screen plane */
 const pts=F[D.ts].xyz.map(p=>[p[0]-CEN[D.ts][0],p[1]-CEN[D.ts][1],p[2]-CEN[D.ts][2]]);let best=null;for(let a=0;a<12;a++)for(let b=0;b<12;b++){const R=mm(rx(a*Math.PI/12),ry(b*Math.PI/12));let s=0;
  for(const p of pts){const x=R[0][0]*p[0]+R[0][1]*p[1]+R[0][2]*p[2],y=R[1][0]*p[0]+R[1][1]*p[1]+R[1][2]*p[2];s+=x*x*1.3+y*y}
  if(!best||s>best[0])best=[s,R]}rot=best[1]}
function draw3d(){
 const dpr=pscale||window.devicePixelRatio||1,W=cv.clientWidth,H=cv.clientHeight;
 if(cv.width!==W*dpr||cv.height!==H*dpr){cv.width=W*dpr;cv.height=H*dpr}
 cx.setTransform(dpr,0,0,dpr,0,0);cx.clearRect(0,0,W,H);cx.fillStyle=BG;cx.fillRect(0,0,W,H);if(!D.geom)return;
 const dark=bgDark(),INK=dark?"#f4f4f4":COL.ink,HALO=dark?"rgba(0,0,0,.8)":"rgba(255,255,255,.88)",EDGE=dark?"rgba(255,255,255,.4)":"rgba(0,0,0,.35)";
 const kk=Math.min(NF-2,Math.floor(t)),uu=t-kk,ext=EXT[kk]+(EXT[kk+1]-EXT[kk])*uu,cen=CEN[kk].map((v,q)=>v+(CEN[kk+1][q]-v)*uu);
 const X=lerp("xyz").map(p=>[p[0]-cen[0],p[1]-cen[1],p[2]-cen[2]]),B=lerp("B"),sc=zoom*Math.min(W,H)/(2*ext);
 const P=X.map(p=>[W/2+sc*(rot[0][0]*p[0]+rot[0][1]*p[1]+rot[0][2]*p[2]),H/2-sc*(rot[1][0]*p[0]+rot[1][1]*p[1]+rot[1][2]*p[2]),rot[2][0]*p[0]+rot[2][1]*p[1]+rot[2][2]*p[2]]);
 const items=[];
 for(let i=0;i<NA;i++)items.push({z:P[i][2],a:i});
 const Bs=D.has_cls?lerp("Bc","sigma"):null,Bp=D.has_cls?lerp("Bc","pi"):null,inFocus=new Set();
 const labMode=$("lab").value;
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const b=B[i][j],key=i+"-"+j,pk=tracked.has(key),k=pk?kindOf[key]:null;
  if(pk){inFocus.add(i);inFocus.add(j)}
  if(Math.abs(b)<0.06&&!(k&&Math.abs(b)>=0.03))continue;if(b<0&&b>-0.06)continue;if(b<0&&!pk&&NA>12)continue;
  items.push({z:(P[i][2]+P[j][2])/2-0.01,i,j,b,k,pk,fr:strands(b,Bs?Bs[i][j]:null,Bp?Bp[i][j]:null)})}
 items.sort((p,q)=>p.z-q.z);
 for(const it of items){
  if(it.a!=null){const p=P[it.a],sym=D.atoms[it.a].sym,r=sc*(RAD[sym]||.48)*(1+0.035*p[2]),c=CPK[sym]||"#c58ad6";
   const g=cx.createRadialGradient(p[0]-r*.35,p[1]-r*.35,r*.1,p[0],p[1],r);g.addColorStop(0,"#fff");g.addColorStop(.25,c);g.addColorStop(1,shade(c,.55));
   cx.globalAlpha=focus&&!inFocus.has(it.a)?.28:1;cx.beginPath();cx.arc(p[0],p[1],r,0,7);cx.fillStyle=g;cx.fill();cx.lineWidth=1;cx.strokeStyle=EDGE;cx.stroke();cx.globalAlpha=1;
   if(labMode==="all"||(labMode==="tracked"&&inFocus.has(it.a))||(labMode==="heavy"&&sym!=="H")){cx.font="600 12px system-ui,sans-serif";cx.textAlign="center";cx.textBaseline="middle";
    cx.lineWidth=3;cx.strokeStyle=HALO;cx.strokeText(D.atoms[it.a].label,p[0],p[1]-r-9);cx.fillStyle=INK;cx.fillText(D.atoms[it.a].label,p[0],p[1]-r-9)}
  }else{const a=P[it.i],b=P[it.j],dim=focus&&!it.pk;cx.lineCap="round";
   if(it.b<0){cx.beginPath();cx.moveTo(a[0],a[1]);cx.lineTo(b[0],b[1]);cx.setLineDash([4,5]);cx.lineWidth=dim?1:2;cx.strokeStyle=COL.anti;cx.globalAlpha=dim?.25:1;cx.stroke()}
   else{const dx=b[0]-a[0],dy=b[1]-a[1],L=Math.hypot(dx,dy)||1,ux=-dy/L,uy=dx/L,m=it.fr.length,gap=sc*0.105,col=it.k?kcol(it.k):COL.spec;
    if(hov===it.i+"-"+it.j){cx.beginPath();cx.moveTo(a[0],a[1]);cx.lineTo(b[0],b[1]);cx.lineWidth=sc*0.062*m+12;cx.strokeStyle="rgba(255,210,63,.75)";cx.stroke()}
    it.fr.forEach((f,q)=>{const off=(q-(m-1)/2)*gap,w=Math.max(1.4,sc*0.062*Math.sqrt(f));
     cx.beginPath();cx.moveTo(a[0]+ux*off,a[1]+uy*off);cx.lineTo(b[0]+ux*off,b[1]+uy*off);
     cx.setLineDash(f<0.6?[w*1.6,w*1.9]:[]);cx.lineWidth=dim?1:w;cx.strokeStyle=dim?COL.spec:col;cx.globalAlpha=dim?.3:1;cx.stroke()})}
   cx.setLineDash([]);cx.globalAlpha=1;
   if(it.k&&it.b>=0&&!dim){cx.font="11.5px system-ui,sans-serif";cx.textAlign="center";cx.textBaseline="middle";
    const dx=b[0]-a[0],dy=b[1]-a[1],L=Math.hypot(dx,dy)||1,o=sc*0.105*(it.fr.length-1)/2+11,mx=(a[0]+b[0])/2-dy/L*o,my=(a[1]+b[1])/2+dx/L*o;
    cx.lineWidth=3;cx.strokeStyle=HALO;cx.strokeText(it.b.toFixed(2),mx,my);cx.fillStyle=dark?tint(kcol(it.k),.45):kcol(it.k);cx.fillText(it.b.toFixed(2),mx,my)}}
 }
 if($("ekey").checked){const seen=[];D.atoms.forEach(a=>{if(!seen.includes(a.sym))seen.push(a.sym)});
  seen.sort((a,b)=>(a==="C"?0:a==="H"?1:2)-(b==="C"?0:b==="H"?1:2)||a.localeCompare(b));
  let x=14;const y=16;cx.font="600 12px system-ui,sans-serif";cx.textAlign="left";cx.textBaseline="middle";
  seen.forEach(sy=>{const c=CPK[sy]||"#c58ad6",r=7,g=cx.createRadialGradient(x-2.4,y-2.4,.7,x,y,r);g.addColorStop(0,"#fff");g.addColorStop(.25,c);g.addColorStop(1,shade(c,.55));
   cx.beginPath();cx.arc(x,y,r,0,7);cx.fillStyle=g;cx.fill();cx.lineWidth=1;cx.strokeStyle=EDGE;cx.stroke();
   cx.fillStyle=INK;cx.fillText(sy,x+r+4,y+.5);x+=r+4+cx.measureText(sy).width+16})}
}
/* how many lines a bond gets: sigma first, then one more per pi unit; fractions are drawn thin and dashed */
function strands(b,sg,pi){const U=D.units,out=[];
 if(sg==null){let x=b/U.sigma;while(x>0.2&&out.length<3){out.push(Math.min(1,x));x-=1}}
 else{if(sg>0.2*U.sigma)out.push(Math.min(1,sg/U.sigma));let x=Math.max(0,pi)/U.pi;while(x>0.2&&out.length<3){out.push(Math.min(1,x));x-=1}}
 if(!out.length)out.push(Math.max(0.1,Math.min(1,b/U.sigma)));return out}
function tint(h,f){const n=parseInt(h.slice(1),16),m=v=>Math.round(v+(255-v)*f);return`rgb(${m(n>>16)},${m(n>>8&255)},${m(n&255)})`}
function shade(h,f){const n=parseInt(h.slice(1),16);return`rgb(${Math.round((n>>16)*f)},${Math.round((n>>8&255)*f)},${Math.round((n&255)*f)})`}
let drag=null;
cv.addEventListener("pointerdown",e=>{drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);cv.style.cursor="grabbing"});
cv.addEventListener("pointermove",e=>{if(!drag)return;const dx=e.clientX-drag[0],dy=e.clientY-drag[1];drag=[e.clientX,e.clientY];rot=mm(mm(ry(dx*.01),rx(dy*.01)),rot);draw3d()});
cv.addEventListener("pointerup",()=>{drag=null;cv.style.cursor="grab"});
$("lab").addEventListener("change",draw3d);
$("lab").value=NA>12?"tracked":"all";
$("ekey").addEventListener("change",draw3d);
$("bg").addEventListener("change",()=>{BG=$("bg").value;draw3d();try{localStorage.setItem("synchrots.background",BG)}catch(e){}});
try{const b=localStorage.getItem("synchrots.background");if(b&&[...$("bg").options].some(o=>o.value===b)){BG=b;$("bg").value=b}}catch(e){}
$("smooth").addEventListener("change",e=>{smooth=e.target.checked;draw3d()});
$("zin").addEventListener("click",()=>{zoom=Math.min(8,zoom*1.25);draw3d()});
$("zout").addEventListener("click",()=>{zoom=Math.max(.3,zoom/1.25);draw3d()});
$("zfit").addEventListener("click",()=>{zoom=1;draw3d()});
cv.addEventListener("wheel",e=>{e.preventDefault();zoom=Math.max(.3,Math.min(8,zoom*(e.deltaY<0?1.1:1/1.1)));draw3d()},{passive:false});

/* ---- bond-order diagram ---- */
let boMode="total";
function seg(id,opts,cur,cb){const s=$(id);s.innerHTML="";opts.forEach(o=>{const b=document.createElement("button");b.textContent=o[1];greek(b);if(o[0]===cur)b.className="on";b.onclick=()=>cb(o[0]);s.appendChild(b)})}
function boVal(k,i,j){return boMode==="total"?F[k].B[i][j]:F[k].Bc[boMode][i][j]}
function niceStep(r){const p=Math.pow(10,Math.floor(Math.log10(r/5))),m=r/5/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p}
/* x axis of the path plots: equally spaced points, path length, or the progress n */
const XS={k:F.map((_,k)=>k/(NF-1)),s:F.every(f=>f.s!=null)?F.map(f=>f.s):null,n:F.every((f,k)=>f.n!=null&&(k===0||f.n>F[k-1].n+1e-9))?F.map(f=>f.n):null};
let xMode=XS.s?"s":"k";
function xf(k){const a=XS[xMode]||XS.k,i=Math.max(0,Math.min(NF-2,Math.floor(k)));return a[i]+(a[i+1]-a[i])*(k-i)}
const XLAB={k:"reaction path (points equally spaced)",s:"reaction path (fraction of the total atomic displacement)",n:"progress n along the path"};
function xseg(){const o=[["k","points"]];if(XS.s)o.push(["s","path length"]);if(XS.n)o.push(["n","progress n"]);
 if(o.length>1)seg("xseg",o,xMode,m=>{xMode=m;drawBO();drawE();drawQ();cursor()});else $("xsegl").style.display="none"}
let boGeom=null;
function drawBO(){xseg();
 const sv=$("bo");sv.innerHTML="";const W=660,H=360,L=52,Rm=118,T=14,Bm=44,pw=W-L-Rm,ph=H-T-Bm;
 seg("boseg",D.has_cls?[["total","total"],["sigma","σ"],["pi","π"]]:[["total","total"]],boMode,m=>{boMode=m;drawBO();cursor()});
 const lines=[];
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const v=F.map((_,k)=>boVal(k,i,j)),k=tracked.has(i+"-"+j)?kindOf[i+"-"+j]:null,mx=Math.max(...v.map(Math.abs));
  if(tracked.has(i+"-"+j)?mx>=0.02:(!focus&&mx>=0.25))lines.push({i,j,v,k,label:D.atoms[i].label+"–"+D.atoms[j].label})}
 let lo=0,hi=0;lines.forEach(l=>l.v.forEach(x=>{lo=Math.min(lo,x);hi=Math.max(hi,x)}));const pad=(hi-lo)*.06||.1;hi+=pad;if(lo<0)lo-=pad;
 const X=k=>L+pw*xf(k),Y=v=>T+ph*(1-(v-lo)/(hi-lo));boGeom={X,T,ph};
 const st=niceStep(hi-lo);for(let v=Math.ceil(lo/st)*st;v<=hi+1e-9;v+=st){el(sv,"line",{x1:L,x2:L+pw,y1:Y(v),y2:Y(v),stroke:Math.abs(v)<1e-9?COL.mute:COL.line,"stroke-width":Math.abs(v)<1e-9?1:.7});
  el(sv,"text",{x:L-8,y:Y(v)+4,"text-anchor":"end",class:"sm"},(Math.abs(v)<1e-9?0:v).toFixed(st<1?1:0))}
 F.forEach((f,k)=>{const main=k===0||k===D.ts||k===NF-1;el(sv,"line",{x1:X(k),x2:X(k),y1:T,y2:T+ph,stroke:COL.line,"stroke-width":main?1:.5,"stroke-dasharray":main?"":"2 4"});
  if(main)el(sv,"text",{x:X(k),y:T+ph+18,"text-anchor":"middle","font-weight":600},f.name==="R"?"Reactant":f.name==="P"?"Product":"TS")});
 el(sv,"text",{x:L+pw/2,y:H-6,"text-anchor":"middle",class:"mute sm"},XLAB[xMode]);
 texSvg(sv,{x:16,y:T+ph/2,"text-anchor":"middle",transform:`rotate(-90 16 ${T+ph/2})`},boMode==="total"?TX`B_{AB}`:boMode==="sigma"?TX`B^{\sigma}_{AB}`:TX`B^{\pi}_{AB}`);
 const path=l=>l.v.map((v,k)=>(k?"L":"M")+X(k).toFixed(1)+" "+Y(v).toFixed(1)).join("");
 lines.filter(l=>!l.k).forEach(l=>el(sv,"path",{d:path(l),fill:"none",stroke:COL.spec,"stroke-width":1.4}));
 const main=lines.filter(l=>l.k);
 main.forEach(l=>{const on=hov===l.i+"-"+l.j,dimmed=hov!=null&&!on,c=kcol(l.k);
  el(sv,"path",{d:path(l),fill:"none",stroke:c,"stroke-width":on?4.2:2.6,"stroke-linejoin":"round",opacity:dimmed?.22:1});
  l.v.forEach((v,k)=>el(sv,"circle",{cx:X(k),cy:Y(v),r:k===D.ts?4.2:2.6,fill:k===D.ts?"#fff":c,stroke:c,"stroke-width":1.8,opacity:dimmed?.22:1}))});
 /* direct labels at the right end, pushed apart */
 const lab=lines.filter(l=>l.k||(NA<=12&&Math.max(...l.v.map(Math.abs))>=0.25)).map(l=>({l,y:Y(l.v[NF-1])})).sort((a,b)=>a.y-b.y);
 for(let p=0;p<6;p++)for(let q=1;q<lab.length;q++){const d=lab[q].y-lab[q-1].y;if(d<14){lab[q-1].y-=(14-d)/2;lab[q].y+=(14-d)/2}}
 for(let q=lab.length-1,m=T+ph-4;q>=0;q--){if(lab[q].y>m)lab[q].y=m;m=lab[q].y-14}
 lab.forEach(o=>{const c=o.l.k?kcol(o.l.k):COL.mute,ye=Y(o.l.v[NF-1]);el(sv,"path",{d:`M${L+pw+3} ${ye}L${L+pw+11} ${o.y}`,stroke:c,"stroke-width":.8,fill:"none"});
  el(sv,"text",{x:L+pw+14,y:o.y+4,fill:c,style:`fill:${c}`,"font-weight":o.l.k?600:400},o.l.label)});
 el(sv,"line",{id:"bocur",x1:0,x2:0,y1:T,y2:T+ph,stroke:COL.ink,"stroke-width":1.2,"stroke-dasharray":"4 3"});
}
/* ---- energy profile (only when energies were given) ---- */
function drawE(){
 if(!D.has_e){$("ecard").style.display="none";return}
 const sv=$("en");sv.innerHTML="";const wide=!D.has_q,W=wide?660:420,H=wide?260:330,L=52,Rm=24,T=34,Bm=40,pw=W-L-Rm,ph=H-T-Bm,En=D.energy;
 sv.setAttribute("viewBox",`0 0 ${W} ${H}`);sv.style.maxWidth=wide?"820px":"";
 const A=F.map(f=>f.E),B=F.map(f=>f.E2),hasA=A.every(v=>v!=null),hasB=B.some(v=>v!=null),all=A.concat(B).filter(v=>v!=null);
 let lo=Math.min(0,...all),hi=Math.max(0,...all);const pad=(hi-lo)*.08||1;lo-=pad;hi+=pad;
 const X=k=>L+pw*xf(k),Y=v=>T+ph*(1-(v-lo)/(hi-lo)),st=niceStep(hi-lo);eGeom={X,T,ph};
 for(let v=Math.ceil(lo/st)*st;v<=hi+1e-9;v+=st){el(sv,"line",{x1:L,x2:L+pw,y1:Y(v),y2:Y(v),stroke:Math.abs(v)<1e-9?COL.mute:COL.line,"stroke-width":Math.abs(v)<1e-9?1:.7});
  el(sv,"text",{x:L-8,y:Y(v)+4,"text-anchor":"end",class:"sm"},(Math.abs(v)<1e-9?0:v).toFixed(st<1?1:0))}
 F.forEach((f,k)=>{const main=k===0||k===D.ts||k===NF-1;if(main){el(sv,"line",{x1:X(k),x2:X(k),y1:T,y2:T+ph,stroke:COL.line});
  el(sv,"text",{x:X(k),y:T+ph+18,"text-anchor":"middle","font-weight":600},f.name==="R"?"Reactant":f.name==="P"?"Product":"TS")}});
 texSvg(sv,{x:16,y:T+ph/2,"text-anchor":"middle",transform:`rotate(-90 16 ${T+ph/2})`},TX`\Delta E`," (kcal/mol)");
 function series(V,col,w,name,dy){const idx=V.map((v,k)=>v!=null?k:-1).filter(k=>k>=0),sparse=idx.length<NF;
  el(sv,"path",{d:idx.map((k,q)=>(q?"L":"M")+X(k).toFixed(1)+" "+Y(V[k]).toFixed(1)).join(""),fill:"none",stroke:col,"stroke-width":w,"stroke-linejoin":"round","stroke-dasharray":sparse&&NF>3?"3 4":""});
  idx.forEach(k=>el(sv,"circle",{cx:X(k),cy:Y(V[k]),r:k===D.ts?4.2:2.8,fill:k===D.ts?"#fff":col,stroke:col,"stroke-width":1.8}));
  el(sv,"line",{x1:L+dy,x2:L+dy+22,y1:14,y2:14,stroke:col,"stroke-width":w+.6});el(sv,"text",{x:L+dy+28,y:18,"font-weight":600,style:`fill:${col}`},name)}
 if(hasB)series(B,COL.ink,2.2,En.refined_label,0);
 if(hasA)series(A,hasB?COL.spec:COL.ink,hasB?1.6:2.2,En.scf_label||"SCF",hasB?40+7.2*En.refined_label.length:0);
 const na=v=>v==null?"n/a":kc(v);
 $("eeq").innerHTML="<table><tr><th>kcal/mol</th>"+[TX`\Delta E^{\ddagger}_{\mathrm{f}}`,TX`\Delta E^{\ddagger}_{\mathrm{r}}`,TX`\Delta E_{\mathrm{rxn}}`,TX`\Delta E^{\ddagger}_{0}`,TX`\alpha_{\mathrm{f}}`,TX`\alpha_{\mathrm{r}}`].map(h=>"<th>"+tex(h)+"</th>").join("")+"</tr>"+
  En.sets.map(e=>`<tr><td>${e.label}</td><td>${kc(e.barrier)}</td><td>${kc(e.barrier_rev)}</td><td>${kc(e.reaction)}</td><td>${na(e.dE0)}</td><td>${f2(e.alpha)}</td><td>${f2(e.alpha_rev)}</td></tr>`).join("")+"</table>"+
  `<p class="note">${tex(TX`\Delta E^{\ddagger}_{\mathrm{f}}`)} forward barrier, ${tex(TX`\Delta E^{\ddagger}_{\mathrm{r}}`)} reverse barrier (${tex(TX`\Delta E^{\ddagger}_{\mathrm{f}}-\Delta E_{\mathrm{rxn}}`)}), ${tex(TX`\Delta E_{\mathrm{rxn}}`)} reaction energy, ${tex(TX`\Delta E^{\ddagger}_{0}`)} Marcus intrinsic barrier, ${tex(TX`\alpha_{\mathrm{f}}`)} and ${tex(TX`\alpha_{\mathrm{r}}=1-\alpha_{\mathrm{f}}`)} Leffler coefficients of the forward and reverse reactions.</p>`;
 
 el(sv,"line",{id:"ecur",x1:0,x2:0,y1:T,y2:T+ph,stroke:COL.ink,"stroke-width":1.2,"stroke-dasharray":"4 3"});
}
/* ---- charges along the path, drawn like the bond-order diagram ---- */
let qGeom=null;
function drawQ(){
 if(!D.has_q){$("qcard").style.display="none";return}
 const sv=$("qd");sv.innerHTML="";const W=660,H=330,L=52,Rm=118,T=14,Bm=44,pw=W-L-Rm,ph=H-T-Bm;
 const foc=new Set();shownBonds().forEach(b=>{foc.add(b.i);foc.add(b.j)});
 const lines=D.atoms.map((a,i)=>{const v=F.map(f=>f.q[i]),d=v[NF-1]-v[0],rng=Math.max(...v)-Math.min(...v);
  return{i,v,label:a.label,d,act:rng>=0.03}}).filter(l=>!focus||foc.has(l.i));
 const showLab=l=>foc.has(l.i)||NA<=12;
 let lo=0,hi=0;lines.forEach(l=>l.v.forEach(x=>{lo=Math.min(lo,x);hi=Math.max(hi,x)}));const pad=(hi-lo)*.07||.1;hi+=pad;lo-=pad;
 const X=k=>L+pw*xf(k),Y=v=>T+ph*(1-(v-lo)/(hi-lo));qGeom={X};
 const st=niceStep(hi-lo);for(let v=Math.ceil(lo/st)*st;v<=hi+1e-9;v+=st){el(sv,"line",{x1:L,x2:L+pw,y1:Y(v),y2:Y(v),stroke:Math.abs(v)<1e-9?COL.mute:COL.line,"stroke-width":Math.abs(v)<1e-9?1:.7});
  el(sv,"text",{x:L-8,y:Y(v)+4,"text-anchor":"end",class:"sm"},(Math.abs(v)<1e-9?"0":(v>0?"+":"")+v.toFixed(st<0.1?2:1)))}
 F.forEach((f,k)=>{const main=k===0||k===D.ts||k===NF-1;el(sv,"line",{x1:X(k),x2:X(k),y1:T,y2:T+ph,stroke:COL.line,"stroke-width":main?1:.5,"stroke-dasharray":main?"":"2 4"});
  if(main)el(sv,"text",{x:X(k),y:T+ph+18,"text-anchor":"middle","font-weight":600},f.name==="R"?"Reactant":f.name==="P"?"Product":"TS")});
 el(sv,"text",{x:L+pw/2,y:H-6,"text-anchor":"middle",class:"mute sm"},XLAB[xMode]);
 texSvg(sv,{x:16,y:T+ph/2,"text-anchor":"middle",transform:`rotate(-90 16 ${T+ph/2})`},TX`q_{A}`," (e)");
 const col=l=>!l.act?COL.spec:Math.abs(l.d)<0.01?COL.ink:l.d<0?QC.neg:QC.pos;
 const path=l=>l.v.map((v,k)=>(k?"L":"M")+X(k).toFixed(1)+" "+Y(v).toFixed(1)).join("");
 lines.filter(l=>!l.act).forEach(l=>el(sv,"path",{d:path(l),fill:"none",stroke:COL.spec,"stroke-width":1.4}));
 lines.filter(l=>l.act).forEach(l=>{el(sv,"path",{d:path(l),fill:"none",stroke:col(l),"stroke-width":2.6,"stroke-linejoin":"round"});
  l.v.forEach((v,k)=>el(sv,"circle",{cx:X(k),cy:Y(v),r:k===D.ts?4.2:2.6,fill:k===D.ts?"#fff":col(l),stroke:col(l),"stroke-width":1.8}))});
 const lab=lines.filter(showLab).map(l=>({l,y:Y(l.v[NF-1])})).sort((a,b)=>a.y-b.y);
 for(let p=0;p<8;p++)for(let q=1;q<lab.length;q++){const d=lab[q].y-lab[q-1].y;if(d<14){lab[q-1].y-=(14-d)/2;lab[q].y+=(14-d)/2}}
 lab.forEach(o=>{const c=o.l.act?col(o.l):COL.mute,ye=Y(o.l.v[NF-1]);el(sv,"path",{d:`M${L+pw+3} ${ye}L${L+pw+11} ${o.y}`,stroke:c,"stroke-width":.8,fill:"none"});
  el(sv,"text",{x:L+pw+14,y:o.y+4,style:`fill:${c}`,"font-weight":o.l.act?600:400},o.l.label+(!o.l.act?"":Math.abs(o.l.d)<0.01?" (returns)":` (${o.l.d>0?"+":"−"}${Math.abs(o.l.d).toFixed(2)})`))});
 el(sv,"line",{id:"qcur",x1:0,x2:0,y1:T,y2:T+ph,stroke:COL.ink,"stroke-width":1.2,"stroke-dasharray":"4 3"});
}
let eGeom=null;

/* ---- progress map ---- */
let mapMode=(S.n_forming_own!=null&&S.n_breaking_own!=null)?"fb":(D.has_cls&&S.channels.sigma!=null&&S.channels.pi!=null?"sp":"none");
let mapGeom=null;
function drawMap(){
 const sv=$("map");sv.innerHTML="";const opts=[];
 if(S.n_forming_own!=null&&S.n_breaking_own!=null)opts.push(["fb","forming / breaking"]);
 if(D.has_cls&&S.channels.sigma!=null&&S.channels.pi!=null)opts.push(["sp","σ / π"]);
 if(D.has_cls&&F[D.ts].sf!=null&&F[D.ts].sb!=null)opts.push(["ss","σ forming / σ breaking"]);
 if(D.has_cls&&F[D.ts].pf!=null&&F[D.ts].pb!=null)opts.push(["pp","π forming / π breaking"]);
 seg("mapseg",opts,mapMode,m=>{mapMode=m;drawMap();cursor()});
 if(mapMode==="none"){$("mapsub").textContent="";el(sv,"text",{x:210,y:190,"text-anchor":"middle",class:"mute"},"This reaction has only one set of bonds (all forming or all breaking),");
  el(sv,"text",{x:210,y:208,"text-anchor":"middle",class:"mute"},"so there is no second axis to plot against.");mapGeom=null;return}
 const MM={fb:{kx:"nf",ky:"nb",nx:"forming bonds",ny:"breaking bonds",tx:TX`n_{\mathrm{form}}`,ty:TX`n_{\mathrm{break}}`,sub:"How far the forming bonds are against how far the breaking bonds are.",up:"breaking runs ahead",upn:"(dissociative)",dn:"forming runs ahead",dnn:"(associative)"},
  sp:{kx:"ns",ky:"np",nx:"σ system",ny:"π system",tx:TX`n_{\sigma}`,ty:TX`n_{\pi}`,sub:"How far the σ system is against how far the π system is.",up:"π runs ahead",upn:"",dn:"σ runs ahead",dnn:""},
  ss:{kx:"sf",ky:"sb",nx:"forming σ bonds",ny:"breaking σ bonds",tx:TX`n_{\sigma,\mathrm{form}}`,ty:TX`n_{\sigma,\mathrm{break}}`,sub:"How far the forming σ bonds are against how far the breaking σ bonds are. For a sigmatropic shift this is the pair that tells a tight transition state from a loose one.",up:"σ breaking runs ahead",upn:"(loose)",dn:"σ forming runs ahead",dnn:"(tight)"},
  pp:{kx:"pf",ky:"pb",nx:"forming π bonds",ny:"breaking π bonds",tx:TX`n_{\pi,\mathrm{form}}`,ty:TX`n_{\pi,\mathrm{break}}`,sub:"How far the forming π bonds are against how far the breaking π bonds are.",up:"π breaking runs ahead",upn:"",dn:"π forming runs ahead",dnn:""}}[mapMode];
 const kx=MM.kx,ky=MM.ky,nx=MM.nx,ny=MM.ny;
 $("mapsub").textContent=MM.sub;
 const pts=F.map(f=>[f[kx],f[ky]]);let lo=-0.08,hi=1.08;pts.forEach(p=>p.forEach(v=>{if(v!=null){lo=Math.min(lo,v-.06);hi=Math.max(hi,v+.06)}}));
 const L=54,T=16,sz=318,X=v=>L+sz*(v-lo)/(hi-lo),Y=v=>T+sz*(1-(v-lo)/(hi-lo));mapGeom={X,Y,kx,ky};
 el(sv,"rect",{x:X(0),y:Y(1),width:X(1)-X(0),height:Y(0)-Y(1),fill:"#f6f5f0",stroke:COL.line});
 /* tinted corners: who runs ahead */
 el(sv,"path",{d:`M${X(0)} ${Y(0)}L${X(0)} ${Y(1)}L${X(1)} ${Y(1)}Z`,fill:mapMode==="sp"?COL.anti:COL.breaking,opacity:.07});
 el(sv,"path",{d:`M${X(0)} ${Y(0)}L${X(1)} ${Y(0)}L${X(1)} ${Y(1)}Z`,fill:COL.forming,opacity:.07});
 for(const v of[0,.25,.5,.75,1]){el(sv,"line",{x1:X(v),x2:X(v),y1:Y(0),y2:Y(1),stroke:COL.line,"stroke-width":.6});el(sv,"line",{x1:X(0),x2:X(1),y1:Y(v),y2:Y(v),stroke:COL.line,"stroke-width":.6});
  el(sv,"text",{x:X(v),y:Y(lo)+15>T+sz+15?T+sz+15:T+sz+15,"text-anchor":"middle",class:"sm"},Math.round(v*100)+"%");el(sv,"text",{x:L-7,y:Y(v)+4,"text-anchor":"end",class:"sm"},Math.round(v*100)+"%")}
 {const xs=pts.map(p=>p[0]).filter(v=>v!=null),ys=pts.map(p=>p[1]).filter(v=>v!=null),M=Math.max(...xs,...ys),m=Math.min(...xs,...ys),
   band=(x,y,w,h)=>el(sv,"rect",{x,y,width:w,height:h,fill:COL.mute,opacity:.1}),ex={x:X(lo),y:Y(hi),w:X(hi)-X(lo),h:Y(lo)-Y(hi)},say=[];
  if(Math.max(...ys)>1.02)band(ex.x,ex.y,ex.w,Y(1)-ex.y);if(Math.min(...ys)<-0.02)band(ex.x,Y(0),ex.w,ex.y+ex.h-Y(0));
  if(Math.max(...xs)>1.02)band(X(1),ex.y,ex.x+ex.w-X(1),ex.h);if(Math.min(...xs)<-0.02)band(ex.x,ex.y,X(0)-ex.x,ex.h);
  if(M>1.02)say.push(`above 100% (up to ${pct(M)}) a bond order has passed its product value`);
  if(m<-0.02)say.push(`below 0% (down to ${pct(m)}) it has moved away from the product value before turning toward it`);
  $("mapout").textContent=say.length?"Gray bands lie outside 0 to 100%: "+say.join("; ")+". This is not an error (see the note under the verdict).":""}
 el(sv,"line",{x1:X(0),y1:Y(0),x2:X(1),y2:Y(1),stroke:COL.mute,"stroke-width":1.2,"stroke-dasharray":"5 4"});
 el(sv,"text",{x:X(.5)+8,y:Y(.5)+16,class:"mute sm",transform:`rotate(-45 ${X(.5)+8} ${Y(.5)+16})`,"text-anchor":"middle"},"in step");
 el(sv,"text",{x:X(.03),y:Y(.93),class:"sm",style:`fill:${mapMode==="sp"?COL.anti:COL.breaking}`},MM.up);
 el(sv,"text",{x:X(.03),y:Y(.93)+14,class:"mute sm"},MM.upn);
 el(sv,"text",{x:X(.97),y:Y(.10),class:"sm","text-anchor":"end",style:`fill:${COL.forming}`},MM.dn);
 el(sv,"text",{x:X(.97),y:Y(.10)+14,class:"mute sm","text-anchor":"end"},MM.dnn);
 texSvg(sv,{x:L+sz/2,y:T+sz+36,"text-anchor":"middle"},MM.tx,": "+nx+", fraction of change done");
 texSvg(sv,{x:15,y:T+sz/2,"text-anchor":"middle",transform:`rotate(-90 15 ${T+sz/2})`},MM.ty,": "+ny+", fraction done");
 const ok=pts.map(p=>p[0]!=null&&p[1]!=null);
 el(sv,"path",{d:pts.map((p,k)=>ok[k]?(k&&ok[k-1]?"L":"M")+X(p[0]).toFixed(1)+" "+Y(p[1]).toFixed(1):"").join(""),fill:"none",stroke:COL.ink,"stroke-width":D.interpolated?1.3:2,"stroke-dasharray":D.interpolated?"2 4":""});
 pts.forEach((p,k)=>{if(!ok[k])return;const m=k===0||k===D.ts||k===NF-1;el(sv,"circle",{cx:X(p[0]),cy:Y(p[1]),r:k===D.ts?6.5:m?4.5:2.8,fill:k===D.ts?COL.ink:"#fff",stroke:COL.ink,"stroke-width":1.6});
  if(m){const halo={"paint-order":"stroke",stroke:"#fff","stroke-width":4,"stroke-linejoin":"round","font-weight":600};
   if(k===0)el(sv,"text",Object.assign({x:X(p[0])-9,y:Y(p[1])+4,"text-anchor":"end"},halo),"R");
   else if(k===NF-1)el(sv,"text",Object.assign({x:X(p[0])+9,y:Y(p[1])+4},halo),"P");
   else{const below=p[1]<p[0];el(sv,"text",Object.assign({x:X(p[0])+11,y:Y(p[1])+(below?20:-11)},halo),`TS (${pct(p[0])}, ${pct(p[1])})`)}}});
 el(sv,"circle",{id:"mapcur",r:5.5,fill:"#ffd23f",stroke:COL.ink,"stroke-width":1.6,cx:-20,cy:-20});
}

/* ---- contributions ---- */
function drawBars(){
 const sv=$("bars");sv.innerHTML="";const bs=shownBonds().slice(0,9),rh=30,L=86,W=420,Rm=118,pw=W-L-Rm,H=bs.length*rh+44;sv.setAttribute("viewBox",`0 0 ${W} ${H}`);
 const mx=Math.max(...bs.map(b=>Math.abs(b.contrib)),.05),lo=Math.min(0,...bs.map(b=>b.contrib)),X=v=>L+pw*(v-lo)/(mx-lo);
 el(sv,"line",{x1:X(0),x2:X(0),y1:6,y2:bs.length*rh+10,stroke:COL.mute});
 bs.forEach((b,r)=>{const y=12+r*rh,c=kcol(b.kind);el(sv,"text",{x:L-10,y:y+15,"text-anchor":"end","font-weight":600},b.label);
  el(sv,"rect",{x:Math.min(X(0),X(b.contrib)),y:y+2,width:Math.max(1.5,Math.abs(X(b.contrib)-X(0))),height:rh-12,fill:c,rx:2});
  el(sv,"text",{x:Math.max(X(0),X(b.contrib))+7,y:y+15,class:"sm"},b.contrib.toFixed(2)+(b.kind==="same"?"  (no net change)":OUT(b.ratio)?"  ("+pct(b.ratio)+(b.ratio>1?", past product)":", behind reactant)"):"  ("+pct(b.ratio)+" done)"))});
 texSvg(sv,{x:10,y:H-8,class:"sm"},TX`c_{AB}`,`: the bonds shown carry ${f2(shownBonds().reduce((a,b)=>a+b.contrib,0))} of ${f2(S.n_ts)}.`);
}

/* ---- playback ---- */
function cursor(){greek(document.body);
 if(boGeom)$("bocur").setAttribute("x1",boGeom.X(t)),$("bocur").setAttribute("x2",boGeom.X(t));
 if(eGeom&&D.has_e)$("ecur").setAttribute("x1",eGeom.X(t)),$("ecur").setAttribute("x2",eGeom.X(t));
 if(qGeom&&D.has_q)$("qcur").setAttribute("x1",qGeom.X(t)),$("qcur").setAttribute("x2",qGeom.X(t));
 if(mapGeom){const a=lerps(mapGeom.kx),b=lerps(mapGeom.ky);if(a!=null&&b!=null){$("mapcur").setAttribute("cx",mapGeom.X(a));$("mapcur").setAttribute("cy",mapGeom.Y(b))}}
 const k=Math.round(t),near=Math.abs(t-k)<.02?F[k].name:null,n=lerps("n");
 $("where").textContent=(near?(near==="R"?"Reactant":near==="P"?"Product":near==="TS"?"Transition state":"point "+near)+(F[k].tag&&F[k].tag!==near?" ("+F[k].tag+")":""):(t<D.ts?"R → TS":"TS → P"))+(n!=null?"   n = "+f2(n):"");
}
function setT(v,fromSlider){t=Math.max(0,Math.min(NF-1,v));if(!fromSlider)$("sl").value=Math.round(1000*t/(NF-1));draw3d();cursor()}
$("sl").addEventListener("input",e=>{playing=false;$("play").textContent="Play";setT(e.target.value/1000*(NF-1),true)});
let last=null;
function step(ts){if(!playing){last=null;return}if(last!=null){const m=$("mode").value,sp=(+$("speed").value)*(NF-1)/Math.max(3.2,0.55*NF),dt=Math.min(.05,(ts-last)/1000);
  if(m==="f")dir=1;if(m==="b")dir=-1;let v=t+dir*sp*dt;
  if(v>=NF-1){if(m==="pp"){v=NF-1;dir=-1}else v=0}else if(v<=0){if(m==="pp"){v=0;dir=1}else v=NF-1}setT(v)}last=ts;requestAnimationFrame(step)}
const hop=d=>{playing=false;$("play").textContent="Play";setT(Math.max(0,Math.min(NF-1,d>0?Math.floor(t+1e-6)+1:Math.ceil(t-1e-6)-1)))};
$("prev").addEventListener("click",()=>hop(-1));$("next").addEventListener("click",()=>hop(1));
$("play").addEventListener("click",()=>{playing=!playing;$("play").textContent=playing?"Pause":"Play";if(playing)requestAnimationFrame(step)});
window.addEventListener("resize",draw3d);
/* ---- colors: atoms by element, lines by meaning; remembered by the browser ---- */
const CPK0=Object.assign({},CPK),LINE0={forming:COL.forming,breaking:COL.breaking,spec:COL.spec,anti:COL.anti,neg:QC.neg,pos:QC.pos};
const LVAR={forming:"--form",breaking:"--brk",spec:"--spec",anti:"--anti"};
const LNAME={forming:"forming",breaking:"breaking",spec:"other bonds",anti:"antibonding",neg:"gains electrons",pos:"loses electrons"};
const APRE={default:CPK0,jmol:{H:"#ffffff",C:"#909090",N:"#3050f8",O:"#ff0d0d",F:"#90e050",Cl:"#1ff01f",Br:"#a62929",I:"#940094",S:"#ffff30",P:"#ff8000",Si:"#f0c8a0",B:"#ffb5b5",Li:"#cc80ff",Na:"#ab5cf2"},gray:Object.assign({},CPK0,{C:"#b9bdc4"})};
const LPRE={default:LINE0,oi:{forming:"#0072b2",breaking:"#d55e00",spec:"#999999",anti:"#cc79a7",neg:"#009e73",pos:"#cc79a7"},rb:{forming:"#1f4fd8",breaking:"#d62728",spec:"#9aa1ab",anti:"#7a4fb3",neg:"#1f4fd8",pos:"#d62728"}};
const ELS=[];D.atoms.forEach(a=>{if(!ELS.includes(a.sym))ELS.push(a.sym)});ELS.forEach(e=>{if(!CPK[e]){CPK[e]="#c58ad6";CPK0[e]="#c58ad6"}});
function lineSet(k,v){if(k==="neg"||k==="pos")QC[k]=v;else{COL[k]=v;document.documentElement.style.setProperty(LVAR[k],v)}}
function colApply(save){document.querySelectorAll(".qneg").forEach(e=>e.style.color=QC.neg);document.querySelectorAll(".qpos").forEach(e=>e.style.color=QC.pos);
 document.querySelectorAll("#catoms input").forEach(i=>i.value=CPK[i.dataset.k]);document.querySelectorAll("#clines input").forEach(i=>i.value=i.dataset.k in QC?QC[i.dataset.k]:COL[i.dataset.k]);
 refocus();drawMap();drawE();cursor();
 if(save)try{const a={},l={};ELS.forEach(e=>{if(CPK[e]!==CPK0[e])a[e]=CPK[e]});Object.keys(LINE0).forEach(k=>{const v=k in QC?QC[k]:COL[k];if(v!==LINE0[k])l[k]=v});
  localStorage.setItem("synchrots.colors",JSON.stringify({a,l}))}catch(e){}}
$("catoms").innerHTML=ELS.map(e=>`<label><input type="color" data-k="${e}" aria-label="color of ${e}">${e}</label>`).join("");
$("clines").innerHTML=Object.keys(LINE0).map(k=>`<label><input type="color" data-k="${k}" aria-label="color: ${LNAME[k]}">${LNAME[k]}</label>`).join("");
$("catoms").addEventListener("input",e=>{CPK[e.target.dataset.k]=e.target.value;colApply(true)});
$("clines").addEventListener("input",e=>{lineSet(e.target.dataset.k,e.target.value);colApply(true)});
$("cpre").addEventListener("change",()=>{const p=APRE[$("cpre").value];ELS.forEach(e=>{CPK[e]=p[e]||CPK0[e]});colApply(true)});
$("lpre").addEventListener("change",()=>{const p=LPRE[$("lpre").value];Object.keys(LINE0).forEach(k=>lineSet(k,p[k]));colApply(true)});
$("creset").addEventListener("click",()=>{BG="#ffffff";$("bg").value=BG;try{localStorage.removeItem("synchrots.background")}catch(e){}ELS.forEach(e=>{CPK[e]=CPK0[e]});Object.keys(LINE0).forEach(k=>lineSet(k,LINE0[k]));$("cpre").value="default";$("lpre").value="default";colApply(true)});
const colLoad=()=>{try{const o=JSON.parse(localStorage.getItem("synchrots.colors")||"null"),ok=v=>/^#[0-9a-f]{6}$/i.test(v);if(!o)return;
 Object.keys(o.a||{}).forEach(e=>{if(ok(o.a[e]))CPK[e]=o.a[e]});Object.keys(o.l||{}).forEach(k=>{if(k in LINE0&&ok(o.l[k]))lineSet(k,o.l[k])})}catch(e){}};
/* ---- one figure as a file: PNG or PDF at a chosen resolution, or SVG (vector) ---- */
const SVGCSS='text{font:12.5px system-ui,-apple-system,"Segoe UI",Helvetica,Arial,sans-serif;fill:'+COL.ink+'}.mute{fill:'+COL.mute+'}.sm{font-size:11.5px}'+
 '.m{font-family:"STIX Two Math","Latin Modern Math","Cambria Math","Times New Roman",Times,serif;font-size:1.12em;white-space:nowrap}tspan.m[font-size]{font-size:.8em}';
function svgText(sv){const c=sv.cloneNode(true),vb=sv.viewBox.baseVal,r=sv.getBoundingClientRect();
 c.setAttribute("xmlns",NS);c.setAttribute("width",r.width);c.setAttribute("height",r.height);
 const st=document.createElementNS(NS,"style");st.textContent=SVGCSS;c.insertBefore(st,c.firstChild);
 const bg=document.createElementNS(NS,"rect");bg.setAttribute("x",vb.x);bg.setAttribute("y",vb.y);bg.setAttribute("width",vb.width);bg.setAttribute("height",vb.height);bg.setAttribute("fill","#fff");c.insertBefore(bg,st.nextSibling);
 return{text:new XMLSerializer().serializeToString(c),w:r.width,h:r.height}}
/* the figure as pixels: w and h are the size on screen in CSS pixels (96 per inch), k the scale to the wanted resolution */
function figCanvas(elm,dpi){let k=dpi/96;const r=elm.getBoundingClientRect(),w=r.width,h=r.height;k=Math.min(k,12000/Math.max(w,h));
 const c=document.createElement("canvas");c.width=Math.round(w*k);c.height=Math.round(h*k);const g=c.getContext("2d");g.fillStyle="#fff";g.fillRect(0,0,c.width,c.height);
 if(elm.tagName.toLowerCase()==="canvas"){pscale=k;draw3d();g.drawImage(cv,0,0,c.width,c.height);pscale=0;draw3d();return Promise.resolve({c,w,h,dpi:96*k})}
 return new Promise((ok,bad)=>{const im=new Image();im.onload=()=>{g.drawImage(im,0,0,c.width,c.height);ok({c,w,h,dpi:96*k})};im.onerror=()=>bad(new Error("could not draw the figure"));
  im.src="data:image/svg+xml;charset=utf-8,"+encodeURIComponent(svgText(elm).text)})}
const CRCT=(()=>{const t=new Uint32Array(256);for(let n=0;n<256;n++){let c=n;for(let k=0;k<8;k++)c=c&1?0xEDB88320^(c>>>1):c>>>1;t[n]=c>>>0}return t})();
function crc32(b){let c=0xFFFFFFFF;for(let i=0;i<b.length;i++)c=CRCT[(c^b[i])&255]^(c>>>8);return(c^0xFFFFFFFF)>>>0}
/* write the resolution into the PNG (pHYs chunk), so that programs place it at the right physical size */
function pngDpi(buf,dpi){const b=new Uint8Array(buf),ppm=Math.round(dpi/0.0254),ch=new Uint8Array(21),dv=new DataView(ch.buffer);
 dv.setUint32(0,9);ch.set([112,72,89,115],4);dv.setUint32(8,ppm);dv.setUint32(12,ppm);ch[16]=1;dv.setUint32(17,crc32(ch.subarray(4,17)));
 const out=new Uint8Array(b.length+21);out.set(b.subarray(0,33));out.set(ch,33);out.set(b.subarray(33),54);return out}
async function deflate(u8){const cs=new CompressionStream("deflate"),w=cs.writable.getWriter();w.write(u8);w.close();return new Uint8Array(await new Response(cs.readable).arrayBuffer())}
/* a one-page PDF that holds the picture at its size on screen */
async function figPdf(o){const c=o.c,W=c.width,H=c.height,pw=(o.w*0.75).toFixed(2),ph=(o.h*0.75).toFixed(2);let data,filt;
 if(window.CompressionStream){const px=c.getContext("2d").getImageData(0,0,W,H).data,rgb=new Uint8Array(W*H*3);for(let i=0,j=0;i<px.length;i+=4){rgb[j++]=px[i];rgb[j++]=px[i+1];rgb[j++]=px[i+2]}
  data=await deflate(rgb);filt="/FlateDecode"}
 else{const s=atob(c.toDataURL("image/jpeg",.95).split(",")[1]);data=new Uint8Array(s.length);for(let i=0;i<s.length;i++)data[i]=s.charCodeAt(i);filt="/DCTDecode"}
 const enc=new TextEncoder(),parts=[],off=[];let n=0;const put=x=>{const u=typeof x==="string"?enc.encode(x):x;parts.push(u);n+=u.length};
 const obj=(i,body)=>{off[i]=n;put(i+" 0 obj\n"+body+"\nendobj\n")};
 put("%PDF-1.4\n%âãÏÓ\n");
 obj(1,"<< /Type /Catalog /Pages 2 0 R >>");obj(2,"<< /Type /Pages /Kids [3 0 R] /Count 1 >>");
 obj(3,`<< /Type /Page /Parent 2 0 R /MediaBox [0 0 ${pw} ${ph}] /Resources << /XObject << /Im0 5 0 R >> >> /Contents 4 0 R >>`);
 const cont=`q ${pw} 0 0 ${ph} 0 0 cm /Im0 Do Q`;obj(4,`<< /Length ${cont.length} >>\nstream\n${cont}\nendstream`);
 off[5]=n;put(`5 0 obj\n<< /Type /XObject /Subtype /Image /Width ${W} /Height ${H} /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter ${filt} /Length ${data.length} >>\nstream\n`);put(data);put("\nendstream\nendobj\n");
 obj(6,`<< /Title (${D.title.replace(/[^\x20-\x7e]/g,"?").replace(/([()\\])/g,"\\$1")}) /Creator (SynchroTS) >>`);
 const x=n;put("xref\n0 7\n0000000000 65535 f \n"+[1,2,3,4,5,6].map(i=>String(off[i]).padStart(10,"0")+" 00000 n \n").join("")+`trailer\n<< /Size 7 /Root 1 0 R /Info 6 0 R >>\nstartxref\n${x}\n%%EOF\n`);
 return new Blob(parts,{type:"application/pdf"})}
/* ---- an animated GIF of one figure along the path ---- */
function lzw(idx){const out=[];let cur=0,bits=0,size=9,next=258,dict=new Map();
 const emit=c=>{cur|=c<<bits;bits+=size;while(bits>=8){out.push(cur&255);cur>>>=8;bits-=8}};
 emit(256);let p=idx[0];
 for(let i=1;i<idx.length;i++){const k=idx[i],key=(p<<8)|k,v=dict.get(key);
  if(v!==undefined)p=v;else{emit(p);if(next<4096){dict.set(key,next++);if(next>(1<<size)&&size<12)size++}else{emit(256);dict=new Map();size=9;next=258}p=k}}
 emit(p);emit(257);if(bits>0)out.push(cur&255);return out}
function gifBuild(frames,W,H,delayCs){
 /* one palette for all frames: the 256 most common colors at 5 bits per channel, every pixel mapped to the nearest */
 const hist=new Uint32Array(32768);frames.forEach(px=>{for(let i=0;i<px.length;i+=8)hist[(px[i]>>3)<<10|(px[i+1]>>3)<<5|px[i+2]>>3]++});
 const bins=[];for(let b=0;b<32768;b++)if(hist[b])bins.push(b);bins.sort((a,b)=>hist[b]-hist[a]);
 const pal=bins.slice(0,256),ex=v=>v<<3|v>>2,pr=pal.map(b=>ex(b>>10)),pg=pal.map(b=>ex(b>>5&31)),pb=pal.map(b=>ex(b&31)),map=new Int16Array(32768).fill(-1);
 pal.forEach((b,i)=>map[b]=i);
 const near=b=>{const r=ex(b>>10),g=ex(b>>5&31),u=ex(b&31);let best=0,bd=1e9;for(let i=0;i<pal.length;i++){const d=(r-pr[i])**2+(g-pg[i])**2+(u-pb[i])**2;if(d<bd){bd=d;best=i}}return best};
 const out=[],w16=v=>out.push(v&255,v>>8&255),str=t=>{for(const c of t)out.push(c.charCodeAt(0))};
 str("GIF89a");w16(W);w16(H);out.push(0xF7,0,0);for(let i=0;i<256;i++)out.push(pr[i]||0,pg[i]||0,pb[i]||0);
 out.push(0x21,0xFF,11);str("NETSCAPE2.0");out.push(3,1,0,0,0);
 const chunks=[new Uint8Array(out)];
 frames.forEach(px=>{const idx=new Uint8Array(W*H);for(let i=0,j=0;j<idx.length;i+=4,j++){const b=(px[i]>>3)<<10|(px[i+1]>>3)<<5|px[i+2]>>3;let m=map[b];if(m<0)m=map[b]=near(b);idx[j]=m}
  const d=lzw(idx),o=[0x21,0xF9,4,4,delayCs&255,delayCs>>8&255,0,0,0x2C,0,0,0,0,W&255,W>>8&255,H&255,H>>8&255,0,8];
  for(let i=0;i<d.length;i+=255){const n=Math.min(255,d.length-i);o.push(n);for(let q=0;q<n;q++)o.push(d[i+q])}o.push(0);chunks.push(new Uint8Array(o))});
 chunks.push(new Uint8Array([0x3B]));return new Blob(chunks,{type:"image/gif"})}
/* the frames follow the playback bar: its direction (forward, backward, back and forth) and its speed */
async function figGif(id,dpi,say){const elm=$(id),keep=t,was=playing;playing=false;$("play").textContent="Play";
 const r=elm.getBoundingClientRect(),cap=Math.min(dpi,96*1000/Math.max(r.width,r.height)),speed=+$("speed").value||1,mode=$("mode").value;
 const secs=Math.max(3.2,0.55*NF)/speed,n=Math.max(NF,Math.min(90,Math.round(secs*12))),delay=Math.max(2,Math.round(100*secs/n));
 let ts=[];for(let i=0;i<n;i++)ts.push((NF-1)*i/(n-1));if(mode==="b")ts.reverse();if(mode==="pp")ts=ts.concat(ts.slice(1,-1).reverse());
 const frames=[];let W=0,H=0;
 try{for(let i=0;i<ts.length;i++){t=ts[i];draw3d();cursor();const o=await figCanvas(elm,cap);W=o.c.width;H=o.c.height;frames.push(o.c.getContext("2d").getImageData(0,0,W,H).data);
   if(i%4===0){say(`drawing frame ${i+1} of ${ts.length}`);await new Promise(q=>setTimeout(q))}}
  say("writing the GIF");await new Promise(q=>setTimeout(q,20));return{blob:gifBuild(frames,W,H,delay),px:[W,H],n:ts.length,dpi:cap,secs:ts.length*delay/100}}
 finally{t=keep;draw3d();cursor();if(was)$("play").click()}}
function saveBlob(blob,name){const a=document.createElement("a");a.href=URL.createObjectURL(blob);a.download=name;document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(a.href),4000)}
async function figSave(id,name,fmt,dpi,say){const elm=$(id),stem=($("title").textContent||"report").trim().replace(/[^A-Za-z0-9]+/g,"_").replace(/^_+|_+$/g,"").slice(0,60)+"_"+name;
 if(fmt==="gif"){const g=await figGif(id,dpi,say);saveBlob(g.blob,stem+".gif");return{name:stem+".gif",px:g.px,dpi:g.dpi,gif:g}}
 if(fmt==="svg"){saveBlob(new Blob([svgText(elm).text],{type:"image/svg+xml"}),stem+".svg");return{name:stem+".svg"}}
 const o=await figCanvas(elm,dpi);
 if(fmt==="pdf"){saveBlob(await figPdf(o),stem+".pdf");return{name:stem+".pdf",px:[o.c.width,o.c.height],dpi:o.dpi}}
 const blob=await new Promise(r=>o.c.toBlob(r,"image/png"));saveBlob(new Blob([pngDpi(await blob.arrayBuffer(),o.dpi)],{type:"image/png"}),stem+".png");
 return{name:stem+".png",px:[o.c.width,o.c.height],dpi:o.dpi}}
[["mol","structure"],["map","progress_map"],["bo","bond_orders"],["bars","shares"],["qd","charges"],["en","energy"]].forEach(([id,name])=>{const elm=$(id);if(!elm)return;
 const d=document.createElement("div");d.className="dl";const vec=id!=="mol";
 d.innerHTML=`<span class="msg"></span><span>save this figure</span><select aria-label="format"><option value="png">PNG</option><option value="pdf">PDF</option>${vec?'<option value="svg">SVG (vector)</option>':""}${id!=="bars"?'<option value="gif">GIF (animation)</option>':""}</select>`+
  `<label><input type="number" min="72" max="1200" step="1" value="300" aria-label="resolution in dpi"> dpi</label><button type="button">Save</button>`;
 elm.parentNode.insertBefore(d,elm.nextSibling);const sel=d.querySelector("select"),inp=d.querySelector("input"),msg=d.querySelector(".msg");
 sel.addEventListener("change",()=>{inp.disabled=sel.value==="svg"});
 d.querySelector("button").addEventListener("click",async()=>{const dpi=Math.max(72,Math.min(1200,+inp.value||300));inp.value=dpi;msg.textContent="";
  const btn=d.querySelector("button");btn.disabled=true;
  try{const r=await figSave(id,name,sel.value,dpi,x=>{msg.textContent=x});
   msg.textContent=r.gif?`${r.gif.n} frames, ${r.gif.secs.toFixed(1)} s, ${r.px[0]} × ${r.px[1]} px`+(Math.round(r.dpi)<dpi?" (animations are at most 1000 px wide)":""):
    r.px?`${r.px[0]} × ${r.px[1]} px at ${Math.round(r.dpi)} dpi`+(Math.round(r.dpi)<dpi?" (largest size the browser allows)":""):"saved"}
  catch(e){msg.textContent="Could not save: "+e.message}
  btn.disabled=false})});
/* ---- printing: the page as it is now, with still pictures of the 3D view ---- */
let pstyle=null,pkeep=null;
function printPrep(){if(pkeep)return;const mode=(document.querySelector('input[name=psnap]:checked')||{}).value||"rtp";
 pkeep={t,playing,open:$("dtbl").open};playing=false;hov=null;drawBO();$("play").textContent="Play";
 const box=$("snap");box.innerHTML="";box.className="";
 if(D.geom){const ks=mode==="cur"?[t]:mode==="all"?F.map((_,k)=>k):[0,D.ts,NF-1];if(ks.length===1)box.className="one";
  pscale=ks.length>6?2:3;if(ks.length>1){cv.style.width=Math.min(cv.clientWidth,400)+"px";cv.style.height="360px"}
  ks.forEach(k=>{t=k;draw3d();const kk=Math.round(k),f=F[Math.min(NF-1,kk)],whole=Math.abs(k-kk)<1e-6;
   const role=!whole?"Between points":kk===0?"Reactant":kk===NF-1?"Product":kk===D.ts?"Transition state":"Point "+(kk+1);
   const tag=whole&&f.tag&&!["R","TS","P",String(kk)].includes(f.tag)?" ("+f.tag+")":"";
   const fg=document.createElement("figure"),im=new Image();im.src=cv.toDataURL("image/png");im.alt=role+tag;
   const cap=document.createElement("figcaption");cap.innerHTML="<b>"+role+"</b>"+tag;fg.appendChild(im);fg.appendChild(cap);box.appendChild(fg)});
  pscale=0;cv.style.width="";cv.style.height=""}
 t=mode==="cur"?pkeep.t:D.ts;draw3d();cursor();
 document.querySelectorAll("#popt input[data-sec]").forEach(c=>{const el=$(c.dataset.sec);if(el)el.classList.toggle("noprint",!c.checked)});
 $("dirs").classList.toggle("noprint",!$("pdirs").checked);
 $("dtbl").open=$("ptbl").checked;
 $("pnotes").textContent=$("pnote").value.trim();
 document.querySelector(".grid").classList.toggle("two",$("pcols").value==="2");
 if(!pstyle){pstyle=document.createElement("style");document.head.appendChild(pstyle)}
 pstyle.textContent="@page{size:"+$("porient").value+";margin:12mm}"}
function printDone(){if(!pkeep)return;t=pkeep.t;$("dtbl").open=pkeep.open;pkeep=null;draw3d();cursor()}
window.addEventListener("beforeprint",printPrep);window.addEventListener("afterprint",printDone);
$("pbtn").addEventListener("click",()=>{printPrep();window.print();setTimeout(printDone,500)});
$("title").addEventListener("input",()=>{document.title=$("title").textContent});
$("title").addEventListener("keydown",e=>{if(e.key==="Enter"){e.preventDefault();$("title").blur()}});
if(!D.geom)document.querySelector('#popt input[data-sec=s3d]').parentNode.style.display="none";
/* report.html#print (optionally #print=landscape,two,all,table) prepares the page for a headless browser */
window.addEventListener("load",()=>{const h=decodeURIComponent(location.hash);if(!/^#print/.test(h))return;const o=h.split("=")[1]||"";
 if(/landscape/.test(o))$("porient").value="landscape";if(/two/.test(o))$("pcols").value="2";if(/table/.test(o))$("ptbl").checked=true;
 const m=/\b(all|cur|rtp)\b/.exec(o);if(m)document.querySelector('input[name=psnap][value='+m[1]+']').checked=true;printPrep()});
function chips(){const box=$("chips");box.innerHTML="";
 const list=CAND.slice();[...tracked].forEach(k=>{if(PAIR[k]&&!list.includes(PAIR[k]))list.push(PAIR[k])});
 list.forEach(b=>{const c=document.createElement("label");c.className="chip"+(tracked.has(b.key)?"":" off");
  c.innerHTML=`<input type="checkbox" ${tracked.has(b.key)?"checked":""}><i style="background:${kcol(b.kind)}"></i>${b.label} <small>${b.kind==="same"?"no net change":b.kind+", "+(100*b.weight).toFixed(b.weight<0.1?1:0)+"%"}</small>`;
  c.querySelector("input").addEventListener("change",e=>{e.target.checked?tracked.add(b.key):tracked.delete(b.key);refocus()});
  c.addEventListener("mouseenter",()=>{hov=b.key;drawBO();draw3d();cursor()});c.addEventListener("mouseleave",()=>{hov=null;drawBO();draw3d();cursor()});
  box.appendChild(c)});
 if(!list.length)box.textContent="No bond order changes between the reactant and the product."}
function refocus(){focus=$("focus").checked;const n=tracked.size,tot=CAND.filter(b=>b.weight>=0.01).length;
 $("focusn").textContent=`${n} tracked; ${tot} bonds carry 1% or more of the change.`;chips();drawBO();drawBars();drawQ();draw3d();cursor()}
$("focus").checked=focus;$("thr").value=String(thr);
$("focus").addEventListener("change",refocus);
$("thr").addEventListener("change",()=>{thr=+$("thr").value;tracked.clear();CAND.filter(b=>b.weight>=thr).forEach(b=>tracked.add(b.key));refocus()});
$("tnone").addEventListener("click",()=>{tracked.clear();refocus()});
["pa","pb"].forEach(id=>{$(id).innerHTML=D.atoms.map((a,i)=>`<option value="${i}">${a.label}</option>`).join("")});if(NA>1)$("pb").value="1";
$("padd").addEventListener("click",()=>{let i=+$("pa").value,j=+$("pb").value;if(i===j)return;if(i>j)[i,j]=[j,i];const key=i+"-"+j;
 if(!PAIR[key]){const R=F[0].B[i][j],P=F[NF-1].B[i][j];PAIR[key]={i,j,key,label:D.atoms[i].label+"–"+D.atoms[j].label,kind:"same",dP:P-R,dT:F[D.ts].B[i][j]-R,weight:0,contrib:0,ratio:null,mx:0};kindOf[key]="same";wOf[key]=0}
 tracked.add(key);refocus()});
$("warn").innerHTML=(D.warnings||[]).map(w=>{const k=w.indexOf(":");return`<p><b>${w.slice(0,k+1)}</b>${w.slice(k+1)}</p>`}).join("");
$("multnote").textContent=D.has_cls?`Lines per bond: one full line is a σ bond order of ${D.units.sigma}; each further ${D.units.pi} of π bond order adds a line, so double and triple bonds show two and three lines. A thin dashed line is a partial bond.`:`Lines per bond: one line for every ${D.units.sigma} of bond order, so double and triple bonds show two and three lines. A thin dashed line is a partial bond.`;
colLoad();chips();colApply(false);
if(!D.has_e&&D.has_q)$("qcard").className="card c12";if(D.has_e&&!D.has_q)$("ecard").className="card c12";setT(D.ts);
</script></body></html>
"""


if __name__ == "__main__":
    main()
