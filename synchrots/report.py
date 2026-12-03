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
     at a width set by its bond order and coloured as forming or breaking;
  2. a bond-order correlation diagram: bond order against the path points;
  3. a progress map: progress of the forming bonds against progress of the
     breaking bonds (or sigma against pi), with the synchronous diagonal.

Every number comes from synchrots.analyse_matrices on the same matrices; the
report computes nothing of its own beyond applying the n_TS formulas to each
path point in place of the transition state. With three files only, the
motion between R, TS and P is a linear interpolation and the page says so.
"""

import json
import re
from pathlib import Path

import numpy as np

from .decompose import analyse_matrices, bonding, imbalance, imbalance_report
from .gaussian import load_bond_orders, parse_geometry, read_output
from .minpop import is_minpop_output, load_minpop

__all__ = ["build_report", "build_report_from_matrices", "write_report", "main"]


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
    """Natural charges from the last NBO 'Summary of Natural Population Analysis'."""
    lines = text.splitlines()
    hits = [i for i, ln in enumerate(lines) if "Summary of Natural Population Analysis" in ln]
    if not hits:
        return None
    q = []
    for ln in lines[hits[-1] + 1:]:
        m = re.match(r"^\s*([A-Z][a-z]?)\s+(\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", ln)
        if m:
            q.append(float(m.group(3)))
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
            raise ValueError(f"{path}: no MinPop report, Gaussian MBS section or NBO Wiberg matrix found; "
                             f"give --kind, or save the bond-order matrix and use --kind matrix")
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


def _kabsch(P, Q):
    """Rotate and translate P onto Q (both (N,3)); returns the moved P."""
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    U, _, Vt = np.linalg.svd(Pc.T @ Qc)
    d = np.sign(np.linalg.det(U @ Vt))
    R = U @ np.diag([1.0, 1.0, d]) @ Vt
    return Pc @ R + Q.mean(0)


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
                 sigma_unit=None, pi_unit=0.5):
    """
    Build the report from path-ordered files. Returns the HTML text.

    Three ways to use it:
      (i)   three files, R, TS and P. The SCF energy printed in each file is
            used for the optional energy layer.
      (ii)  the same, plus refined energies (`energies`): for example
            DLPNO-CCSD(T), a composite method or another functional.
      (iii) either of these for a whole pathway: more than three files in
            path order, with `ts` naming the optimised saddle point.

    outputs    : files in path order, reactant first, product last
    kind       : 'auto' (detect), 'minpop' (MinPop report), 'gaussian'
                 (Gaussian MBS populations), 'nao' (NBO output: Wiberg indices
                 in the NAO basis, natural charges), 'mayer' (Gaussian output
                 with the Mayer bond-order block), 'pauling' (.xyz geometries),
                 'reaxff' (LAMMPS fix reaxff/bonds files) or 'matrix' (saved
                 bond-order matrices, for IAO or any other scheme)
    xyz        : optional .xyz files, one per output; by default the geometry
                 printed in each output is used
    ts         : index of the optimised transition state in `outputs`
                 (default: the middle). Never chosen from the energies.
    energies   : refined energies in hartree: one per output, or three (R, TS, P)
    energy_label : name of the refined method, shown on the page
    scf_energy : read the SCF energy from each output (default True)
    charges    : atomic charges per output, list of (N,) arrays, when the
                 files do not carry them (for example with kind='matrix')
    min_weight : smallest share of the total product change for a bond to
                 count as reacting
    sigma_unit, pi_unit : bond order drawn as one full line in the 3D view.
                 sigma_unit defaults to 0.6 for minimal-basis populations
                 (MinPop, Gaussian MBS) and to 1.0 for the other bond orders,
                 whose scale puts a single bond near 1.
    """
    outputs = [str(p) for p in outputs]
    if len(outputs) < 3:
        raise ValueError("need at least three files: reactant, transition state, product")
    pts = [_load_point(p, factor, kind) for p in outputs]
    if xyz:
        if len(xyz) != len(outputs):
            raise ValueError("give one .xyz file per output")
        for p, x in zip(pts, xyz):
            p["symbols"], p["xyz"] = _read_xyz(x)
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
                                      sigma_unit=sigma_unit, pi_unit=pi_unit)


def build_report_from_matrices(labels, points, ts=None, symbols=None, title=None, min_weight=1e-2,
                               source="bond-order matrices", files=None, note=None,
                               refined=None, refined_label=None, scf_label="SCF",
                               sigma_unit=0.6, pi_unit=0.5):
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

    has_cls = all(p["classes"] is not None for p in pts)
    R, T, P = pts[0], pts[ts], pts[-1]
    cls = (R["classes"], T["classes"], P["classes"]) if has_cls else None
    res = analyse_matrices(R["bo"], T["bo"], P["bo"], labels=labels, cls=cls)
    b, im, hm = res["bonding"], res["imbalance"], res["hammond"]
    # the reverse reaction P -> R through the same transition state, from the same code
    rcls = (P["classes"], T["classes"], R["classes"]) if has_cls else None
    rres = analyse_matrices(P["bo"], T["bo"], R["bo"], labels=labels, cls=rcls)
    rim = rres["imbalance"]
    reverse = {"n_ts": _num(rres["bonding"]["n_ts"]),
               "n_forming_own": _num(rim.get("n_forming_own")), "n_breaking_own": _num(rim.get("n_breaking_own")),
               "asynchronicity": _num(rim.get("asynchronicity")),
               "channels": {k: _num(v) for k, v in (rres["hammond"].get("channels") or {}).items()},
               "verdict": rres["hammond"].get("verdict")}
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

    # every path point through the same formulas, in place of the TS
    frames = []
    for k, p in enumerate(pts):
        bk = bonding(R["bo"], p["bo"], P["bo"])
        ck = (R["classes"], p["classes"], P["classes"]) if has_cls else None
        ik = imbalance(R["bo"], p["bo"], P["bo"], cls=ck)
        own = ik.get("class_own") or {}
        frames.append({
            "name": "R" if k == 0 else "TS" if k == ts else "P" if k == n - 1 else str(k),
            "xyz": _mat(p["xyz"]) if geom else None,
            "B": _mat(p["bo"]),
            "Bc": {c: _mat(p["classes"][c]) for c in ("sigma", "pi") if c in p["classes"]} if has_cls else None,
            "n": _num(bk["n_ts"]),
            "nf": _num(ik.get("n_forming_own")), "nb": _num(ik.get("n_breaking_own")),
            "ns": _num(own.get("sigma")), "np": _num(own.get("pi")),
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
        "bonds": bonds, "source": source, "has_cls": has_cls, "has_e": energy is not None, "has_q": has_q, "energy": energy,
        "units": {"sigma": float(sigma_unit), "pi": float(pi_unit)},
        "summary": {
            "n_ts": _num(b["n_ts"]), "forming": _num(b["forming"]), "breaking": _num(b["breaking"]),
            "w_forming": _num(b["w_forming"]), "w_breaking": _num(b["w_breaking"]),
            "n_forming_own": _num(im.get("n_forming_own")), "n_breaking_own": _num(im.get("n_breaking_own")),
            "asynchronicity": _num(im.get("asynchronicity")), "spread": _num(im.get("spread")),
            "verdict": hm.get("verdict"), "range": _num(hm.get("range")),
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


def _esc(s):
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def write_report(outputs, out="report.html", **kw):
    html = build_report(outputs, **kw)
    Path(out).write_text(html, encoding="utf-8")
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
                    help="position of the optimised transition state among the files, counted from 0 (default: the middle file)")
    ap.add_argument("--xyz", nargs="+", default=None,
                    help=".xyz geometries, one per output (default: the geometry printed in each output)")
    ap.add_argument("--title", default=None, help="title shown at the top of the report")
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
    ap.add_argument("-o", "--out", default="report.html", help="HTML file to write (default report.html)")
    a = ap.parse_args(argv)
    energies = [float(x) for x in Path(a.energies).read_text().split()] if a.energies else None
    charges = np.loadtxt(a.charges, ndmin=2) if a.charges else None
    out = write_report(a.outputs, out=a.out, xyz=a.xyz, ts=a.ts, title=a.title,
                       factor=a.factor, min_weight=a.min_weight, energies=energies,
                       kind=a.kind, energy_label=a.energy_label, scf_energy=not a.no_scf_energy,
                       charges=charges,
                       sigma_unit=a.sigma_unit, pi_unit=a.pi_unit)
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
canvas{width:100%;height:380px;display:block;border-radius:8px;background:radial-gradient(circle at 50% 40%,#fff,#eef0f3);touch-action:none;cursor:grab}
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
table{border-collapse:collapse;width:100%;font-size:13.5px;font-variant-numeric:tabular-nums}
th,td{text-align:right;padding:4px 8px;border-bottom:1px solid var(--line)}th:first-child,td:first-child{text-align:left}
th{font-weight:600;color:var(--mute);font-size:12.5px}
details{margin-top:8px}summary{cursor:pointer;color:var(--mute);font-size:13.5px}
pre{white-space:pre-wrap;font:12.5px/1.45 ui-monospace,Menlo,Consolas,monospace;background:#f3f1ea;padding:10px;border-radius:6px;margin:8px 0 0}
.note{font-size:12.5px;color:var(--mute);margin:6px 0 0}
.focus{display:flex;flex-wrap:wrap;gap:4px 14px;align-items:center;margin-top:12px;font-size:13.5px;color:var(--mute)}.focus b{color:var(--ink);font-weight:600}.focus select{padding:1px 6px}
</style></head><body><main>
<h1 id="title"></h1>
<p class="sub" id="subtitle"></p>
<div class="grid">
 <section class="card c12">
  <div class="kpis" id="kpis"></div>
  <div id="dirs"></div>
  <p class="verdict" id="verdict"></p>
  <p class="verdict" id="everdict" style="display:none"></p>
  <div class="focus"><label><input type="checkbox" id="focus"> <b>Focus on the bonds that change most</b></label>
   <span>Keep bonds that carry at least <select id="thr" aria-label="smallest share of the change"><option value="0.01">1%</option><option value="0.05" selected>5%</option><option value="0.1">10%</option><option value="0.25">25%</option></select> of the total bond-order change from reactant to product (their weight <span id="wsym"></span>). Everything else is faded or hidden.</span>
   <span id="focusn"></span></div>
 </section>
 <section class="card c7">
  <div class="hd"><div><h2>The pathway in 3D</h2><p class="sub">Drag to rotate. Bond width follows the bond order at the current point.</p></div>
   <label style="font-size:13px;color:var(--mute)"><input type="checkbox" id="lab" checked> atom labels</label></div>
  <canvas id="mol"></canvas>
  <div class="key"><span><i style="border-color:var(--form)"></i>forming (bond order rises R to P)</span>
   <span><i style="border-color:var(--brk)"></i>breaking (bond order falls)</span>
   <span><i style="border-color:var(--spec)"></i>unchanged</span>
   <span><i style="border-color:var(--anti);border-top-style:dashed;border-top-width:2px"></i>antibonding (negative)</span></div>
  <p class="note" id="multnote"></p>
  <p class="note" id="geomnote"></p>
 </section>
 <section class="card c5">
  <h2>Progress map</h2>
  <div class="hd"><p class="sub" id="mapsub"></p><div class="seg" id="mapseg"></div></div>
  <svg id="map" viewBox="0 0 420 400"></svg>
  <p class="note">On the diagonal, both sets of bonds are at the same fraction of their change (synchronous). The distance of the transition state from the diagonal is the asynchronicity.</p>
 </section>
 <section class="card c7">
  <div class="hd"><div><h2>Bond orders along the path</h2><p class="sub"><span id="bosub"></span> One line per bond. Coloured lines carry the reaction; grey lines are bonds that stay as they are.</p></div>
   <div class="seg" id="boseg"></div></div>
  <svg id="bo" viewBox="0 0 660 360"></svg>
 </section>
 <section class="card c5">
  <h2>Which bonds carry the progress</h2>
  <p class="sub"><span id="barsub"></span></p>
  <svg id="bars" viewBox="0 0 420 300"></svg>
  <details><summary>Table and full text report</summary><div id="tbl"></div><pre id="rep"></pre></details>
 </section>
 <section class="card c7" id="qcard">
  <h2>Atomic charges along the path</h2>
  <p class="sub"><span id="qsub"></span> One line per atom. <span style="color:#0f8a7e;font-weight:600">Teal</span>: the atom gains electrons from reactant to product. <span style="color:#b0307a;font-weight:600">Magenta</span>: it loses electrons. Black: its charge changes along the way but returns. Grey: it stays within 0.03 e. The number is the change from R to P.</p>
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
const kindOf={},wOf={};D.bonds.forEach(b=>{kindOf[b.i+"-"+b.j]=b.kind;wOf[b.i+"-"+b.j]=b.weight});
let focus=false,thr=0.05;
const picked=key=>!focus?true:(wOf[key]||0)>=thr;               /* bond kept in focus mode */
const shownBonds=()=>D.bonds.filter(b=>picked(b.i+"-"+b.j));
let t=0,playing=false,dir=1;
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
function lerp(key,sub){const k=Math.min(NF-2,Math.floor(t)),u=t-k,A=sub?F[k][key][sub]:F[k][key],B=sub?F[k+1][key][sub]:F[k+1][key];
 return A.map((r,i)=>r.map((v,j)=>v+(B[i][j]-v)*u))}
function lerps(key){const k=Math.min(NF-2,Math.floor(t)),u=t-k,a=F[k][key],b=F[k+1][key];return a==null||b==null?null:a+(b-a)*u}

/* ---- header ---- */
$("title").textContent=D.title;
$("subtitle").textContent=`${NA} atoms, ${NF} path points from ${D.source}. The transition-state analysis uses bond orders only`+(D.has_e?"; the energies enter only the separate energy layer.":"; no energies are used.");
(function(){
 const NTS=tex(TX`n_{\mathrm{TS}}`),NAME={forming:"forming",breaking:"breaking",sigma:"σ",pi:"π"};
 const k=[[f2(S.n_ts),NTS+": position of the transition state (0 = reactant, 1 = product)"]];
 if(S.n_forming_own!=null)k.push([pct(S.n_forming_own),tex(TX`n_{\mathrm{form}}`)+": forming bonds done at the TS"]);
 if(S.n_breaking_own!=null)k.push([pct(S.n_breaking_own),tex(TX`n_{\mathrm{break}}`)+": breaking bonds done at the TS"]);
 if(S.asynchronicity!=null)k.push([(S.asynchronicity>0?"+":"−")+f2(Math.abs(S.asynchronicity)),"asynchronicity, "+tex(TX`n_{\mathrm{break}}-n_{\mathrm{form}}`)]);
 if(D.has_cls&&S.channels.sigma!=null)k.push([pct(S.channels.sigma)+" / "+pct(S.channels.pi),tex(TX`n_{\sigma}`)+" / "+tex(TX`n_{\pi}`)+": σ and π systems done at the TS"]);
 const En=D.energy;if(En&&En.alpha!=null)k.push([f2(En.alpha),"Leffler "+tex(TX`\alpha`)+` of the forward reaction, from ${En.label} energies`]);
 $("kpis").innerHTML=k.map(x=>`<div class="kpi"><b>${x[0]}</b><span>${x[1]}</span></div>`).join("");
 const v=$("verdict"),im=S.verdict==="imbalanced";v.classList.add(im?"im":"sy");
 const lead=D.bonds.filter(b=>b.ratio!=null).sort((a,b)=>b.ratio-a.ratio);
 let s=im?`<b>Imbalanced transition state.</b> The bonding changes are not in step: the ${NAME[S.late]||S.late} channel is ${pct(S.channels[S.late])} done while the ${NAME[S.early]||S.early} channel is ${pct(S.channels[S.early])} done. A single early-or-late label (Hammond's postulate) cannot describe this transition state; ${NTS} = ${f2(S.n_ts)} is a weighted mean of channels that disagree by ${f2(S.range)}.`
  :`<b>Synchronous transition state.</b> All bonding channels are at about the same fraction of their change (they differ by ${f2(S.range)}), so ${NTS} = ${f2(S.n_ts)} is a meaningful single position: ${S.n_ts<0.4?"early (reactant-like)":S.n_ts>0.6?"late (product-like)":"central"}.`;
 if(lead.length>1)s+=` Leading bond: ${lead[0].label} (${pct(lead[0].ratio)}). Lagging bond: ${lead[lead.length-1].label} (${pct(lead[lead.length-1].ratio)}).`;
 v.innerHTML=s;
  if(En){let e=`<b>Energy layer (${En.label}).</b> Forward barrier ${tex(TX`\Delta E^{\ddagger}_{\mathrm{f}}`)} = ${kc(En.barrier)}, reverse barrier ${tex(TX`\Delta E^{\ddagger}_{\mathrm{r}}`)} = ${kc(En.barrier_rev)} and reaction energy ${tex(TX`\Delta E_{\mathrm{rxn}}`)} = ${kc(En.reaction)} kcal/mol`+(En.dE0!=null?`; intrinsic barrier ${tex(TX`\Delta E^{\ddagger}_{0}`)} = ${kc(En.dE0)} kcal/mol. `:". ");
  if(En.alpha!=null){e+=`Marcus theory gives a Leffler ${tex(TX`\alpha`)} of ${f2(En.alpha)}, the position of the transition state on the energy scale. `+
    (Math.abs(En.deviation)<=0.1?`${NTS} = ${f2(S.n_ts)} agrees with it.`:`${NTS} = ${f2(S.n_ts)} is ${En.deviation>0?"later":"earlier"} than ${tex(TX`\alpha`)} by ${f2(Math.abs(En.deviation))}.`)+
    (En.controlling?` The ${NAME[En.controlling]||En.controlling} channel (${pct(S.channels[En.controlling])}) is closest to ${tex(TX`\alpha`)}, so the energy follows it; the ${NAME[En.deviating]||En.deviating} channel (${pct(S.channels[En.deviating])}) is farthest.`:"")}
  else e+=`The Leffler ${tex(TX`\alpha`)} is not defined for these energies (${En.region==="none"?"no barrier above the product, or no Marcus root":En.region+" region"}).`;
  $("everdict").innerHTML=e;$("everdict").style.display="block"}
 {const Rv=S.reverse,En2=D.energy,cols=[[TX`n_{\mathrm{TS}}`,S.n_ts,Rv.n_ts],[TX`n_{\mathrm{form}}`,S.n_forming_own,Rv.n_forming_own],[TX`n_{\mathrm{break}}`,S.n_breaking_own,Rv.n_breaking_own]];
  if(D.has_cls&&S.channels.sigma!=null)cols.push([TX`n_{\sigma}`,S.channels.sigma,Rv.channels.sigma],[TX`n_{\pi}`,S.channels.pi,Rv.channels.pi]);
  if(En2&&En2.alpha!=null)cols.push([TX`\alpha`,En2.alpha,En2.alpha_rev]);
  $("dirs").innerHTML="<table><tr><th>direction</th>"+cols.map(c=>"<th>"+tex(c[0])+"</th>").join("")+"</tr>"+
   "<tr><td>forward, R → P</td>"+cols.map(c=>"<td>"+f2(c[1])+"</td>").join("")+"</tr>"+
   "<tr><td>reverse, P → R</td>"+cols.map(c=>"<td>"+f2(c[2])+"</td>").join("")+"</tr></table>"+
   `<p class="note">The reverse reaction passes through the same transition state, so its ${tex(TX`n_{\mathrm{TS}}`)} is one minus the forward value. The bonds that form in one direction break in the other: the reverse ${tex(TX`n_{\mathrm{form}}`)} is one minus the forward ${tex(TX`n_{\mathrm{break}}`)}, and the reverse ${tex(TX`n_{\mathrm{break}}`)} is one minus the forward ${tex(TX`n_{\mathrm{form}}`)}. The asynchronicity is the same in both directions. The tiles, the map and the bars show the forward direction.</p>`}
 $("rep").textContent=D.report;
 $("tbl").innerHTML=`<table><tr><th>bond A–B</th><th>kind</th><th>change R to P, ${tex(TX`\Delta B_{AB}`)}</th><th>done at TS, ${tex(TX`r_{AB}`)}</th><th>weight, ${tex(TX`w_{AB}`)}</th><th>share of ${NTS}, ${tex(TX`c_{AB}`)}</th></tr>`+
  D.bonds.map(b=>`<tr><td>${b.label}</td><td>${b.kind}</td><td>${b.dP>0?"+":""}${b.dP.toFixed(3)}</td><td>${pct(b.ratio)}</td><td>${b.weight.toFixed(3)}</td><td>${b.contrib.toFixed(3)}</td></tr>`).join("")+"</table>";
 $("geomnote").textContent=!D.geom?"No geometries were found in the files, so the 3D view is empty. Pass --xyz.":
  D.note?D.note:D.interpolated?"Only R, TS and P were computed. The motion between them is a straight-line interpolation of the geometries and bond orders, not a computed path.":
  "Geometries and bond orders are the computed path points; the motion between neighbouring points is interpolated.";
})();

/* ---- 3D ---- */
const cv=$("mol"),cx=cv.getContext("2d");
const CPK={H:"#f2f2f2",C:"#5b6068",N:"#3b62d6",O:"#e0382e",F:"#5fbf5f",Cl:"#3fae3f",Br:"#a2452b",I:"#7a3fa0",S:"#e3c22d",P:"#f08a2c",Si:"#c9a878",B:"#f2a8a8",Li:"#b98be0",Na:"#9b6fe0"};
const RAD={H:.30,C:.42,N:.41,O:.40,F:.38,Cl:.52,Br:.58,I:.66,S:.52,P:.52,Si:.55};
let rot=[[1,0,0],[0,1,0],[0,0,1]];
function mm(a,b){return a.map((r,i)=>b[0].map((_,j)=>r[0]*b[0][j]+r[1]*b[1][j]+r[2]*b[2][j]))}
function rx(a){const c=Math.cos(a),s=Math.sin(a);return[[1,0,0],[0,c,-s],[0,s,c]]}
function ry(a){const c=Math.cos(a),s=Math.sin(a);return[[c,0,s],[0,1,0],[-s,0,c]]}
let ext=1;
if(D.geom){ext=0;F.forEach(f=>f.xyz.forEach(p=>{ext=Math.max(ext,Math.hypot(p[0],p[1],p[2]))}));ext+=0.55;
 /* start with the largest spread of the molecule in the screen plane */
 const pts=F[D.ts].xyz;let best=null;for(let a=0;a<12;a++)for(let b=0;b<12;b++){const R=mm(rx(a*Math.PI/12),ry(b*Math.PI/12));let s=0;
  for(const p of pts){const x=R[0][0]*p[0]+R[0][1]*p[1]+R[0][2]*p[2],y=R[1][0]*p[0]+R[1][1]*p[1]+R[1][2]*p[2];s+=x*x*1.3+y*y}
  if(!best||s>best[0])best=[s,R]}rot=best[1]}
function draw3d(){
 const dpr=window.devicePixelRatio||1,W=cv.clientWidth,H=cv.clientHeight;
 if(cv.width!==W*dpr||cv.height!==H*dpr){cv.width=W*dpr;cv.height=H*dpr}
 cx.setTransform(dpr,0,0,dpr,0,0);cx.clearRect(0,0,W,H);if(!D.geom)return;
 const X=lerp("xyz"),B=lerp("B"),sc=Math.min(W,H)/(2*ext);
 const P=X.map(p=>[W/2+sc*(rot[0][0]*p[0]+rot[0][1]*p[1]+rot[0][2]*p[2]),H/2-sc*(rot[1][0]*p[0]+rot[1][1]*p[1]+rot[1][2]*p[2]),rot[2][0]*p[0]+rot[2][1]*p[1]+rot[2][2]*p[2]]);
 const items=[];
 for(let i=0;i<NA;i++)items.push({z:P[i][2],a:i});
 const Bs=D.has_cls?lerp("Bc","sigma"):null,Bp=D.has_cls?lerp("Bc","pi"):null,inFocus=new Set();
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const b=B[i][j],key=i+"-"+j,k=kindOf[key],pk=picked(key)&&(!focus||k);
  if(pk&&k){inFocus.add(i);inFocus.add(j)}
  if(Math.abs(b)<0.06&&!(k&&Math.abs(b)>=0.03))continue;if(b<0&&b>-0.06)continue;
  items.push({z:(P[i][2]+P[j][2])/2-0.01,i,j,b,k,pk,fr:strands(b,Bs?Bs[i][j]:null,Bp?Bp[i][j]:null)})}
 items.sort((p,q)=>p.z-q.z);
 for(const it of items){
  if(it.a!=null){const p=P[it.a],sym=D.atoms[it.a].sym,r=sc*(RAD[sym]||.48)*(1+0.035*p[2]),c=CPK[sym]||"#c58ad6";
   const g=cx.createRadialGradient(p[0]-r*.35,p[1]-r*.35,r*.1,p[0],p[1],r);g.addColorStop(0,"#fff");g.addColorStop(.25,c);g.addColorStop(1,shade(c,.55));
   cx.globalAlpha=focus&&!inFocus.has(it.a)?.28:1;cx.beginPath();cx.arc(p[0],p[1],r,0,7);cx.fillStyle=g;cx.fill();cx.lineWidth=1;cx.strokeStyle="rgba(0,0,0,.35)";cx.stroke();cx.globalAlpha=1;
   if($("lab").checked){cx.font="600 12px system-ui,sans-serif";cx.textAlign="center";cx.textBaseline="middle";
    cx.lineWidth=3;cx.strokeStyle="rgba(255,255,255,.85)";cx.strokeText(D.atoms[it.a].label,p[0],p[1]-r-9);cx.fillStyle=COL.ink;cx.fillText(D.atoms[it.a].label,p[0],p[1]-r-9)}
  }else{const a=P[it.i],b=P[it.j],dim=focus&&!it.pk;cx.lineCap="round";
   if(it.b<0){cx.beginPath();cx.moveTo(a[0],a[1]);cx.lineTo(b[0],b[1]);cx.setLineDash([4,5]);cx.lineWidth=dim?1:2;cx.strokeStyle=COL.anti;cx.globalAlpha=dim?.25:1;cx.stroke()}
   else{const dx=b[0]-a[0],dy=b[1]-a[1],L=Math.hypot(dx,dy)||1,ux=-dy/L,uy=dx/L,m=it.fr.length,gap=sc*0.105,col=it.k?COL[it.k]:COL.spec;
    it.fr.forEach((f,q)=>{const off=(q-(m-1)/2)*gap,w=Math.max(1.4,sc*0.062*Math.sqrt(f));
     cx.beginPath();cx.moveTo(a[0]+ux*off,a[1]+uy*off);cx.lineTo(b[0]+ux*off,b[1]+uy*off);
     cx.setLineDash(f<0.6?[w*1.6,w*1.9]:[]);cx.lineWidth=dim?1:w;cx.strokeStyle=dim?COL.spec:col;cx.globalAlpha=dim?.3:1;cx.stroke()})}
   cx.setLineDash([]);cx.globalAlpha=1;
   if(it.k&&it.b>=0&&!dim){cx.font="11.5px system-ui,sans-serif";cx.textAlign="center";cx.textBaseline="middle";
    const dx=b[0]-a[0],dy=b[1]-a[1],L=Math.hypot(dx,dy)||1,o=sc*0.105*(it.fr.length-1)/2+11,mx=(a[0]+b[0])/2-dy/L*o,my=(a[1]+b[1])/2+dx/L*o;
    cx.lineWidth=3;cx.strokeStyle="rgba(255,255,255,.9)";cx.strokeText(it.b.toFixed(2),mx,my);cx.fillStyle=COL[it.k];cx.fillText(it.b.toFixed(2),mx,my)}}
 }
}
/* how many lines a bond gets: sigma first, then one more per pi unit; fractions are drawn thin and dashed */
function strands(b,sg,pi){const U=D.units,out=[];
 if(sg==null){let x=b/U.sigma;while(x>0.2&&out.length<3){out.push(Math.min(1,x));x-=1}}
 else{if(sg>0.2*U.sigma)out.push(Math.min(1,sg/U.sigma));let x=Math.max(0,pi)/U.pi;while(x>0.2&&out.length<3){out.push(Math.min(1,x));x-=1}}
 if(!out.length)out.push(Math.max(0.1,Math.min(1,b/U.sigma)));return out}
function shade(h,f){const n=parseInt(h.slice(1),16);return`rgb(${Math.round((n>>16)*f)},${Math.round((n>>8&255)*f)},${Math.round((n&255)*f)})`}
let drag=null;
cv.addEventListener("pointerdown",e=>{drag=[e.clientX,e.clientY];cv.setPointerCapture(e.pointerId);cv.style.cursor="grabbing"});
cv.addEventListener("pointermove",e=>{if(!drag)return;const dx=e.clientX-drag[0],dy=e.clientY-drag[1];drag=[e.clientX,e.clientY];rot=mm(mm(ry(dx*.01),rx(dy*.01)),rot);draw3d()});
cv.addEventListener("pointerup",()=>{drag=null;cv.style.cursor="grab"});
$("lab").addEventListener("change",draw3d);

/* ---- bond-order diagram ---- */
let boMode="total";
function seg(id,opts,cur,cb){const s=$(id);s.innerHTML="";opts.forEach(o=>{const b=document.createElement("button");b.textContent=o[1];greek(b);if(o[0]===cur)b.className="on";b.onclick=()=>cb(o[0]);s.appendChild(b)})}
function boVal(k,i,j){return boMode==="total"?F[k].B[i][j]:F[k].Bc[boMode][i][j]}
function niceStep(r){const p=Math.pow(10,Math.floor(Math.log10(r/5))),m=r/5/p;return(m<1.5?1:m<3.5?2:m<7.5?5:10)*p}
let boGeom=null;
function drawBO(){
 const sv=$("bo");sv.innerHTML="";const W=660,H=360,L=52,Rm=118,T=14,Bm=44,pw=W-L-Rm,ph=H-T-Bm;
 seg("boseg",D.has_cls?[["total","total"],["sigma","σ"],["pi","π"]]:[["total","total"]],boMode,m=>{boMode=m;drawBO();cursor()});
 const lines=[];
 for(let i=0;i<NA;i++)for(let j=i+1;j<NA;j++){const v=F.map((_,k)=>boVal(k,i,j)),k=kindOf[i+"-"+j],mx=Math.max(...v.map(Math.abs));
  if(focus?(k&&picked(i+"-"+j)&&mx>=0.02):((k&&mx>=0.02)||mx>=0.25))lines.push({i,j,v,k,label:D.atoms[i].label+"–"+D.atoms[j].label})}
 let lo=0,hi=0;lines.forEach(l=>l.v.forEach(x=>{lo=Math.min(lo,x);hi=Math.max(hi,x)}));const pad=(hi-lo)*.06||.1;hi+=pad;if(lo<0)lo-=pad;
 const X=k=>L+pw*k/(NF-1),Y=v=>T+ph*(1-(v-lo)/(hi-lo));boGeom={X,T,ph};
 const st=niceStep(hi-lo);for(let v=Math.ceil(lo/st)*st;v<=hi+1e-9;v+=st){el(sv,"line",{x1:L,x2:L+pw,y1:Y(v),y2:Y(v),stroke:Math.abs(v)<1e-9?COL.mute:COL.line,"stroke-width":Math.abs(v)<1e-9?1:.7});
  el(sv,"text",{x:L-8,y:Y(v)+4,"text-anchor":"end",class:"sm"},(Math.abs(v)<1e-9?0:v).toFixed(st<1?1:0))}
 F.forEach((f,k)=>{const main=k===0||k===D.ts||k===NF-1;el(sv,"line",{x1:X(k),x2:X(k),y1:T,y2:T+ph,stroke:COL.line,"stroke-width":main?1:.5,"stroke-dasharray":main?"":"2 4"});
  if(main)el(sv,"text",{x:X(k),y:T+ph+18,"text-anchor":"middle","font-weight":600},f.name==="R"?"Reactant":f.name==="P"?"Product":"TS")});
 el(sv,"text",{x:L+pw/2,y:H-6,"text-anchor":"middle",class:"mute sm"},"reaction path");
 texSvg(sv,{x:16,y:T+ph/2,"text-anchor":"middle",transform:`rotate(-90 16 ${T+ph/2})`},boMode==="total"?TX`B_{AB}`:boMode==="sigma"?TX`B^{\sigma}_{AB}`:TX`B^{\pi}_{AB}`);
 const path=l=>l.v.map((v,k)=>(k?"L":"M")+X(k).toFixed(1)+" "+Y(v).toFixed(1)).join("");
 lines.filter(l=>!l.k).forEach(l=>el(sv,"path",{d:path(l),fill:"none",stroke:COL.spec,"stroke-width":1.4}));
 const main=lines.filter(l=>l.k);
 main.forEach(l=>{el(sv,"path",{d:path(l),fill:"none",stroke:COL[l.k],"stroke-width":2.6,"stroke-linejoin":"round"});
  l.v.forEach((v,k)=>el(sv,"circle",{cx:X(k),cy:Y(v),r:k===D.ts?4.2:2.6,fill:k===D.ts?"#fff":COL[l.k],stroke:COL[l.k],"stroke-width":1.8}))});
 /* direct labels at the right end, pushed apart */
 const lab=lines.filter(l=>l.k||Math.max(...l.v.map(Math.abs))>=0.25).map(l=>({l,y:Y(l.v[NF-1])})).sort((a,b)=>a.y-b.y);
 for(let p=0;p<6;p++)for(let q=1;q<lab.length;q++){const d=lab[q].y-lab[q-1].y;if(d<14){lab[q-1].y-=(14-d)/2;lab[q].y+=(14-d)/2}}
 for(let q=lab.length-1,m=T+ph-4;q>=0;q--){if(lab[q].y>m)lab[q].y=m;m=lab[q].y-14}
 lab.forEach(o=>{const c=o.l.k?COL[o.l.k]:COL.mute,ye=Y(o.l.v[NF-1]);el(sv,"path",{d:`M${L+pw+3} ${ye}L${L+pw+11} ${o.y}`,stroke:c,"stroke-width":.8,fill:"none"});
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
 const X=k=>L+pw*k/(NF-1),Y=v=>T+ph*(1-(v-lo)/(hi-lo)),st=niceStep(hi-lo);eGeom={X,T,ph};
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
 const foc=new Set();if(focus)shownBonds().forEach(b=>{foc.add(b.i);foc.add(b.j)});
 const lines=D.atoms.map((a,i)=>{const v=F.map(f=>f.q[i]),d=v[NF-1]-v[0],rng=Math.max(...v)-Math.min(...v);
  return{i,v,label:a.label,d,act:rng>=0.03}}).filter(l=>!focus||foc.has(l.i));
 let lo=0,hi=0;lines.forEach(l=>l.v.forEach(x=>{lo=Math.min(lo,x);hi=Math.max(hi,x)}));const pad=(hi-lo)*.07||.1;hi+=pad;lo-=pad;
 const X=k=>L+pw*k/(NF-1),Y=v=>T+ph*(1-(v-lo)/(hi-lo));qGeom={X};
 const st=niceStep(hi-lo);for(let v=Math.ceil(lo/st)*st;v<=hi+1e-9;v+=st){el(sv,"line",{x1:L,x2:L+pw,y1:Y(v),y2:Y(v),stroke:Math.abs(v)<1e-9?COL.mute:COL.line,"stroke-width":Math.abs(v)<1e-9?1:.7});
  el(sv,"text",{x:L-8,y:Y(v)+4,"text-anchor":"end",class:"sm"},(Math.abs(v)<1e-9?"0":(v>0?"+":"")+v.toFixed(st<0.1?2:1)))}
 F.forEach((f,k)=>{const main=k===0||k===D.ts||k===NF-1;el(sv,"line",{x1:X(k),x2:X(k),y1:T,y2:T+ph,stroke:COL.line,"stroke-width":main?1:.5,"stroke-dasharray":main?"":"2 4"});
  if(main)el(sv,"text",{x:X(k),y:T+ph+18,"text-anchor":"middle","font-weight":600},f.name==="R"?"Reactant":f.name==="P"?"Product":"TS")});
 el(sv,"text",{x:L+pw/2,y:H-6,"text-anchor":"middle",class:"mute sm"},"reaction path");
 texSvg(sv,{x:16,y:T+ph/2,"text-anchor":"middle",transform:`rotate(-90 16 ${T+ph/2})`},TX`q_{A}`," (e)");
 const QC={neg:"#0f8a7e",pos:"#b0307a"},col=l=>!l.act?COL.spec:Math.abs(l.d)<0.01?COL.ink:l.d<0?QC.neg:QC.pos;
 const path=l=>l.v.map((v,k)=>(k?"L":"M")+X(k).toFixed(1)+" "+Y(v).toFixed(1)).join("");
 lines.filter(l=>!l.act).forEach(l=>el(sv,"path",{d:path(l),fill:"none",stroke:COL.spec,"stroke-width":1.4}));
 lines.filter(l=>l.act).forEach(l=>{el(sv,"path",{d:path(l),fill:"none",stroke:col(l),"stroke-width":2.6,"stroke-linejoin":"round"});
  l.v.forEach((v,k)=>el(sv,"circle",{cx:X(k),cy:Y(v),r:k===D.ts?4.2:2.6,fill:k===D.ts?"#fff":col(l),stroke:col(l),"stroke-width":1.8}))});
 const lab=lines.map(l=>({l,y:Y(l.v[NF-1])})).sort((a,b)=>a.y-b.y);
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
 seg("mapseg",opts,mapMode,m=>{mapMode=m;drawMap();cursor()});
 if(mapMode==="none"){$("mapsub").textContent="";el(sv,"text",{x:210,y:190,"text-anchor":"middle",class:"mute"},"This reaction has only one set of bonds (all forming or all breaking),");
  el(sv,"text",{x:210,y:208,"text-anchor":"middle",class:"mute"},"so there is no second axis to plot against.");mapGeom=null;return}
 const kx=mapMode==="fb"?"nf":"ns",ky=mapMode==="fb"?"nb":"np",nx=mapMode==="fb"?"forming bonds":"σ system",ny=mapMode==="fb"?"breaking bonds":"π system";
 $("mapsub").textContent=mapMode==="fb"?"How far the forming bonds are against how far the breaking bonds are.":"How far the σ system is against how far the π system is.";
 const pts=F.map(f=>[f[kx],f[ky]]);let lo=-0.08,hi=1.08;pts.forEach(p=>p.forEach(v=>{if(v!=null){lo=Math.min(lo,v-.06);hi=Math.max(hi,v+.06)}}));
 const L=54,T=16,sz=318,X=v=>L+sz*(v-lo)/(hi-lo),Y=v=>T+sz*(1-(v-lo)/(hi-lo));mapGeom={X,Y,kx,ky};
 el(sv,"rect",{x:X(0),y:Y(1),width:X(1)-X(0),height:Y(0)-Y(1),fill:"#f6f5f0",stroke:COL.line});
 /* tinted corners: who runs ahead */
 el(sv,"path",{d:`M${X(0)} ${Y(0)}L${X(0)} ${Y(1)}L${X(1)} ${Y(1)}Z`,fill:mapMode==="fb"?COL.breaking:COL.anti,opacity:.07});
 el(sv,"path",{d:`M${X(0)} ${Y(0)}L${X(1)} ${Y(0)}L${X(1)} ${Y(1)}Z`,fill:COL.forming,opacity:.07});
 for(const v of[0,.25,.5,.75,1]){el(sv,"line",{x1:X(v),x2:X(v),y1:Y(0),y2:Y(1),stroke:COL.line,"stroke-width":.6});el(sv,"line",{x1:X(0),x2:X(1),y1:Y(v),y2:Y(v),stroke:COL.line,"stroke-width":.6});
  el(sv,"text",{x:X(v),y:Y(lo)+15>T+sz+15?T+sz+15:T+sz+15,"text-anchor":"middle",class:"sm"},Math.round(v*100)+"%");el(sv,"text",{x:L-7,y:Y(v)+4,"text-anchor":"end",class:"sm"},Math.round(v*100)+"%")}
 el(sv,"line",{x1:X(0),y1:Y(0),x2:X(1),y2:Y(1),stroke:COL.mute,"stroke-width":1.2,"stroke-dasharray":"5 4"});
 el(sv,"text",{x:X(.5)+8,y:Y(.5)+16,class:"mute sm",transform:`rotate(-45 ${X(.5)+8} ${Y(.5)+16})`,"text-anchor":"middle"},"synchronous");
 el(sv,"text",{x:X(.03),y:Y(.93),class:"sm",style:`fill:${mapMode==="fb"?COL.breaking:COL.anti}`},mapMode==="fb"?"breaking runs ahead":"π runs ahead");
 el(sv,"text",{x:X(.03),y:Y(.93)+14,class:"mute sm"},mapMode==="fb"?"(dissociative)":"");
 el(sv,"text",{x:X(.97),y:Y(.10),class:"sm","text-anchor":"end",style:`fill:${COL.forming}`},mapMode==="fb"?"forming runs ahead":"σ runs ahead");
 el(sv,"text",{x:X(.97),y:Y(.10)+14,class:"mute sm","text-anchor":"end"},mapMode==="fb"?"(associative)":"");
 texSvg(sv,{x:L+sz/2,y:T+sz+36,"text-anchor":"middle"},mapMode==="fb"?TX`n_{\mathrm{form}}`:TX`n_{\sigma}`,": "+nx+", fraction of change done");
 texSvg(sv,{x:15,y:T+sz/2,"text-anchor":"middle",transform:`rotate(-90 15 ${T+sz/2})`},mapMode==="fb"?TX`n_{\mathrm{break}}`:TX`n_{\pi}`,": "+ny+", fraction done");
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
 bs.forEach((b,r)=>{const y=12+r*rh,c=COL[b.kind];el(sv,"text",{x:L-10,y:y+15,"text-anchor":"end","font-weight":600},b.label);
  el(sv,"rect",{x:Math.min(X(0),X(b.contrib)),y:y+2,width:Math.max(1.5,Math.abs(X(b.contrib)-X(0))),height:rh-12,fill:c,rx:2});
  el(sv,"text",{x:Math.max(X(0),X(b.contrib))+7,y:y+15,class:"sm"},b.contrib.toFixed(2)+"  ("+pct(b.ratio)+" done)")});
 texSvg(sv,{x:10,y:H-8,class:"sm"},TX`c_{AB}`,focus?`: the bonds shown carry ${f2(bs.reduce((a,b)=>a+b.contrib,0))} of ${f2(S.n_ts)}.`:`: over all bonds the shares add up to ${f2(S.n_ts)}.`);
}

/* ---- playback ---- */
function cursor(){greek(document.body);
 if(boGeom)$("bocur").setAttribute("x1",boGeom.X(t)),$("bocur").setAttribute("x2",boGeom.X(t));
 if(eGeom&&D.has_e)$("ecur").setAttribute("x1",eGeom.X(t)),$("ecur").setAttribute("x2",eGeom.X(t));
 if(qGeom&&D.has_q)$("qcur").setAttribute("x1",qGeom.X(t)),$("qcur").setAttribute("x2",qGeom.X(t));
 if(mapGeom){const a=lerps(mapGeom.kx),b=lerps(mapGeom.ky);if(a!=null&&b!=null){$("mapcur").setAttribute("cx",mapGeom.X(a));$("mapcur").setAttribute("cy",mapGeom.Y(b))}}
 const k=Math.round(t),near=Math.abs(t-k)<.02?F[k].name:null,n=lerps("n");
 $("where").textContent=(near?(near==="R"?"Reactant":near==="P"?"Product":near==="TS"?"Transition state":"point "+near):(t<D.ts?"R → TS":"TS → P"))+(n!=null?"   n = "+f2(n):"");
}
function setT(v,fromSlider){t=Math.max(0,Math.min(NF-1,v));if(!fromSlider)$("sl").value=Math.round(1000*t/(NF-1));draw3d();cursor()}
$("sl").addEventListener("input",e=>{playing=false;$("play").textContent="Play";setT(e.target.value/1000*(NF-1),true)});
let last=null;
function step(ts){if(!playing){last=null;return}if(last!=null){const m=$("mode").value,sp=(NF-1)/3.2,dt=Math.min(.05,(ts-last)/1000);
  if(m==="f")dir=1;if(m==="b")dir=-1;let v=t+dir*sp*dt;
  if(v>=NF-1){if(m==="pp"){v=NF-1;dir=-1}else v=0}else if(v<=0){if(m==="pp"){v=0;dir=1}else v=NF-1}setT(v)}last=ts;requestAnimationFrame(step)}
$("play").addEventListener("click",()=>{playing=!playing;$("play").textContent=playing?"Pause":"Play";if(playing)requestAnimationFrame(step)});
window.addEventListener("resize",draw3d);
function refocus(){focus=$("focus").checked;thr=+$("thr").value;const n=shownBonds().length;
 $("focusn").textContent=focus?`Showing ${n} of ${D.bonds.length} reacting bonds.`:"";drawBO();drawBars();drawQ();draw3d();cursor()}
$("focus").addEventListener("change",refocus);$("thr").addEventListener("change",()=>{$("focus").checked=true;refocus()});
$("bosub").innerHTML="Bond order "+tex(TX`B_{AB}`)+" of each atom pair A–B"+(D.has_cls?" (its σ and π parts are "+tex(TX`B^{\sigma}_{AB}`)+" and "+tex(TX`B^{\pi}_{AB}`)+").":".");
$("wsym").innerHTML=tex(TX`w_{AB}`)+" in "+tex(TX`n_{\mathrm{TS}}`);
$("qsub").innerHTML="Atomic charge "+tex(TX`q_{A}`)+" of each atom A.";
$("esub").innerHTML=tex(TX`\Delta E`)+" is the energy relative to the reactant. ";
$("barsub").innerHTML="Bar: share "+tex(TX`c_{AB}`)+" of "+tex(TX`n_{\mathrm{TS}}`)+" from each bond. In brackets: how far that bond is at the transition state, "+tex(TX`r_{AB}`)+".";
$("multnote").textContent=D.has_cls?`Lines per bond: one full line is a σ bond order of ${D.units.sigma}; each further ${D.units.pi} of π bond order adds a line, so double and triple bonds show two and three lines. A thin dashed line is a partial bond.`:`Lines per bond: one line for every ${D.units.sigma} of bond order, so double and triple bonds show two and three lines. A thin dashed line is a partial bond.`;
drawBO();drawMap();drawBars();drawE();drawQ();
if(!D.has_e&&D.has_q)$("qcard").className="card c12";if(D.has_e&&!D.has_q)$("ecard").className="card c12";setT(D.ts);
</script></body></html>
"""


if __name__ == "__main__":
    main()
