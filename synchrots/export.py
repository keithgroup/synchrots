"""Static and machine-readable versions of a SynchroTS report.

The interactive report is one HTML file. Code hosts such as GitHub show the source of an HTML
file, not the page, so this module writes the same analysis in formats that render or load
elsewhere:

    pdf    the report page itself, printed by a headless Chrome-family browser (GitHub shows PDF).
           The page's own "Print / save as PDF" button does the same after you have set it up by hand.
    md     a Markdown page with PNG figures (GitHub renders it, mathematics included)
    xyz    the path as one multi-structure XYZ file (Avogadro, VMD, Jmol, PyMOL, ASE, ...)
    csv    tables: the path, the bond orders of every atom pair, the charges
    json   everything the report holds, for scripts

    from synchrots import build_report, export_report
    html = build_report(["R.out", "TS.out", "P.out"])
    export_report(html, "reaction", formats=("pdf", "md", "xyz", "csv", "json"))

or, for a report that already exists,

    synchrots-export reaction.html --formats pdf,md

md needs matplotlib (``pip install "synchrots[export]"``); pdf needs Chrome, Chromium, Edge or Brave.
"""
from __future__ import annotations

import csv
import json
import re
import textwrap
from pathlib import Path

import numpy as np

FORMATS = ("pdf", "md", "xyz", "csv", "json")
_COL = {"forming": "#1f6fb5", "breaking": "#d9661a", "same": "#1d2330", "spec": "#b5bac2", "ink": "#1d2330",
        "mute": "#5d6675", "gain": "#0b8a7a", "lose": "#b0307a"}
_CPK = {"H": "#f2f2f2", "C": "#4a4a4a", "N": "#3050d8", "O": "#e0352b", "F": "#7fd13b", "Cl": "#3bbf3b",
        "Br": "#a52a2a", "I": "#940094", "S": "#e6c228", "P": "#ff8000", "Li": "#b06fd0", "Na": "#ab5cf2",
        "K": "#8f40d4", "Si": "#d9b38c", "B": "#ffb5b5"}
_RAD = {"H": 0.26, "Li": 0.55, "Na": 0.6, "K": 0.7, "S": 0.5, "P": 0.5, "Cl": 0.5, "Br": 0.55, "I": 0.6}


def report_data(html):
    """The data a report page holds, as a dict (accepts the HTML text or a path to it)."""
    if isinstance(html, dict):
        return html
    text = str(html)
    if "<html" not in text[:400].lower():
        text = Path(text).read_text(encoding="utf-8")
    m = re.search(r"const D=(\{.*?\});\nconst \$", text, re.S)
    if not m:
        raise ValueError("not a SynchroTS report: no data block found")
    return json.loads(m.group(1))


# ---------------------------------------------------------------------------
# shared pieces
# ---------------------------------------------------------------------------
def _pairs(D):
    """Every atom pair with its change, weight and share, as the page computes them."""
    F = D["frames"]
    R, T, P = (np.array(F[k]["B"]) for k in (0, D["ts"], len(F) - 1))
    dP, dT = P - R, T - R
    iu = np.triu_indices(len(R), 1)
    norm = 2 * float((dP[iu] ** 2).sum())
    out = {}
    for i, j in zip(*iu):
        d, t = float(dP[i, j]), float(dT[i, j])
        out[(int(i), int(j))] = {
            "i": int(i), "j": int(j), "label": f"{D['atoms'][i]['label']}-{D['atoms'][j]['label']}",
            "kind": "same" if abs(d) < 0.02 else "forming" if d > 0 else "breaking",
            "dP": d, "dT": t, "weight": 2 * d * d / norm if norm else 0.0,
            "contrib": 2 * t * d / norm if norm else 0.0, "ratio": t / d if abs(d) > 1e-6 else None}
    return out


def _tracked(D, pairs, limit=10):
    """The bonds the page opens with: the user's choice, else those above the weight threshold."""
    if D.get("track"):
        return [pairs[tuple(q)] for q in D["track"] if tuple(q) in pairs]
    cand = sorted((b for b in pairs.values() if b["weight"] >= 0.01), key=lambda b: -b["weight"])
    thr = 0.05 if len(cand) > 6 else 0.01
    return [b for b in cand if b["weight"] >= thr][:limit]


def _ticks(D):
    F = D["frames"]
    lab = []
    for k, f in enumerate(F):
        role = "R" if k == 0 else "P" if k == len(F) - 1 else "TS" if k == D["ts"] else ""
        tag = f.get("tag") or f["name"]
        named = tag not in (role, f["name"], str(k))
        lab.append((f"{tag}\n({role})" if named else role) if role else (tag if named else ""))
    if len(F) > 14:
        lab = [x if k in (0, D["ts"], len(F) - 1) else "" for k, x in enumerate(lab)]
    return lab


def _f(x, nd=2, sign=False):
    if x is None:
        return "n/a"
    return f"{x:+.{nd}f}" if sign else f"{x:.{nd}f}"


def _pct(x):
    return "n/a" if x is None else f"{100 * x:.0f}%"


# ---------------------------------------------------------------------------
# figures (matplotlib)
# ---------------------------------------------------------------------------
def _mpl():
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as e:  # pragma: no cover
        raise ImportError('the pdf and md formats need matplotlib: pip install "synchrots[export]"') from e
    plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "pdf.fonttype": 42, "svg.fonttype": "none", "figure.dpi": 100, "savefig.dpi": 200})
    return plt


def _xs(D):
    """x positions of the path points: path length (fraction of the total atomic displacement) when
    the report carries it, else equally spaced points."""
    F = D["frames"]
    if all(f.get("s") is not None for f in F):
        return [f["s"] * (len(F) - 1) for f in F], True
    return list(range(len(F))), False


def _path_axis(ax, D):
    n = len(D["frames"])
    x, arc = _xs(D)
    lab = _ticks(D)
    if arc:                                # unequal spacing: label R, TS and P only
        lab = [t if k in (0, D["ts"], n - 1) else "" for k, t in enumerate(lab)]
        ax.set_xlabel("reaction path (fraction of the total atomic displacement)", fontsize=7.5)
    ax.set_xticks(x)
    ax.set_xticklabels(lab, fontsize=7 if n > 6 else 9)
    ax.axvline(x[D["ts"]], color=_COL["ink"], lw=0.8, ls="--", zorder=0)
    ax.set_xlim(-0.2, n - 0.8)


def _end_labels(ax, items):
    """Labels right of the last point, pushed apart so that they do not overlap."""
    if not items:
        return
    lo, hi = ax.get_ylim()
    gap = (hi - lo) * 0.062
    items = sorted(items, key=lambda t: t[0])
    ys = [t[0] for t in items]
    for _ in range(60):
        for k in range(1, len(ys)):
            if ys[k] - ys[k - 1] < gap:
                m = (ys[k] + ys[k - 1]) / 2
                ys[k - 1], ys[k] = m - gap / 2, m + gap / 2
    x = ax.get_xlim()[1]
    for (y0, text, col), y in zip(items, ys):
        ax.annotate(text, xy=(x, y), xytext=(4, 0), textcoords="offset points", va="center", fontsize=7.5, color=col,
                    annotation_clip=False)


def _draw_bo(ax, D, tracked):
    x = _xs(D)[0]
    ends = []
    for b in tracked:
        v = [f["B"][b["i"]][b["j"]] for f in D["frames"]]
        c = _COL[b["kind"]]
        ax.plot(x, v, "-o", color=c, lw=1.8, ms=3.5)
        ax.plot([x[D["ts"]]], [v[D["ts"]]], "o", color="white", mec=c, mew=1.4, ms=5.5, zorder=3)
        ends.append((v[-1], b["label"], c))
    ax.axhline(0, color=_COL["spec"], lw=0.6, zorder=0)
    _path_axis(ax, D)
    ax.set_ylabel(r"bond order $B_{AB}$")
    ax.set_title("Bond orders along the path")
    _end_labels(ax, ends)


def _draw_map(ax, D):
    F = D["frames"]
    nf, nb = [f["nf"] for f in F], [f["nb"] for f in F]
    if any(v is None for v in nf + nb):
        ax.text(0.5, 0.5, "needs both forming and breaking bonds", ha="center", va="center", transform=ax.transAxes,
                color=_COL["mute"])
        ax.set_axis_off()
        return
    ax.fill([0, 1, 0], [0, 1, 1], color=_COL["breaking"], alpha=0.07, lw=0)
    ax.fill([0, 1, 1], [0, 1, 0], color=_COL["forming"], alpha=0.07, lw=0)
    ax.plot([0, 1], [0, 1], color=_COL["mute"], lw=0.8, ls="--")
    ax.plot(nf, nb, "-o", color=_COL["ink"], lw=1.4, ms=3.5, mfc="white")
    t = D["ts"]
    ax.plot([nf[t]], [nb[t]], "o", color="#f2b61b", mec=_COL["ink"], ms=8, zorder=3)
    ax.annotate(f"TS ({_pct(nf[t])}, {_pct(nb[t])})", (nf[t], nb[t]), xytext=(8, -3), textcoords="offset points",
                fontsize=8)
    ax.annotate("R", (nf[0], nb[0]), xytext=(-10, -3), textcoords="offset points", fontsize=8)
    ax.annotate("P", (nf[-1], nb[-1]), xytext=(6, -3), textcoords="offset points", fontsize=8)
    ax.text(0.03, 0.95, "breaking runs ahead", color=_COL["breaking"], fontsize=7.5, va="top", transform=ax.transAxes)
    ax.text(0.97, 0.05, "forming runs ahead", color=_COL["forming"], fontsize=7.5, ha="right", transform=ax.transAxes)
    lo = min(0, min(nf), min(nb)) - 0.04
    hi = max(1, max(nf), max(nb)) + 0.04
    # outside the unit square a bond order has passed its product value (above 1) or moved away from it (below 0)
    ax.plot([0, 1, 1, 0, 0], [0, 0, 1, 1, 0], color=_COL["mute"], lw=0.6)
    if max(nb) > 1.02:
        ax.axhspan(1, hi, color=_COL["mute"], alpha=0.09, lw=0)
        ax.text(0.03, 1.0 + 0.012, f"past the product value (up to {_pct(max(nb))})", color=_COL["mute"], fontsize=6.5,
                va="bottom")
    if min(nb) < -0.02:
        ax.axhspan(lo, 0, color=_COL["mute"], alpha=0.09, lw=0)
    if max(nf) > 1.02:
        ax.axvspan(1, hi, color=_COL["mute"], alpha=0.09, lw=0)
    if min(nf) < -0.02:
        ax.axvspan(lo, 0, color=_COL["mute"], alpha=0.09, lw=0)
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$n_{\mathrm{form}}$: forming bonds, fraction done")
    ax.set_ylabel(r"$n_{\mathrm{break}}$: breaking bonds, fraction done")
    ax.set_title("Progress map")


def _draw_bars(ax, D, tracked):
    bs = [b for b in tracked][::-1]
    y = range(len(bs))
    ax.barh(y, [b["contrib"] for b in bs], color=[_COL[b["kind"]] for b in bs], height=0.62)
    for k, b in enumerate(bs):
        r_ = b["ratio"]
        note = ("no net change" if b["kind"] == "same" else f"{_pct(r_)}, past product" if r_ is not None and r_ > 1.005
                else f"{_pct(r_)}, behind reactant" if r_ is not None and r_ < -0.005 else f"{_pct(r_)} done")
        ax.annotate(f"{b['contrib']:.2f}  ({note})", (max(b["contrib"], 0), k), xytext=(4, 0),
                    textcoords="offset points", va="center", fontsize=7.5, annotation_clip=False)
    ax.set_yticks(list(y))
    ax.set_yticklabels([b["label"] for b in bs])
    ax.axvline(0, color=_COL["ink"], lw=0.8)
    ax.set_xlim(min(0, min([b["contrib"] for b in bs] + [0])) * 1.2, max([b["contrib"] for b in bs] + [0.01]) * 1.75)
    ax.set_xlabel(r"share of $n_{\mathrm{TS}}$, $c_{AB}$")
    ax.set_title("Which bonds carry the progress")


def _draw_q(ax, D, tracked):
    atoms = sorted({a for b in tracked for a in (b["i"], b["j"])}) or list(range(min(len(D["atoms"]), 12)))
    x = _xs(D)[0]
    ends = []
    for a in atoms:
        v = [f["q"][a] for f in D["frames"]]
        d = v[-1] - v[0]
        c = _COL["mute"] if abs(d) < 0.03 else _COL["gain"] if d < 0 else _COL["lose"]
        ax.plot(x, v, "-o", color=c, lw=1.5, ms=3)
        ends.append((v[-1], f"{D['atoms'][a]['label']} ({d:+.2f})", c))
    ax.axhline(0, color=_COL["spec"], lw=0.6, zorder=0)
    _path_axis(ax, D)
    ax.set_ylabel(r"atomic charge $q_A$ (e)")
    ax.set_title("Charges along the path (teal: gains electrons, magenta: loses)")
    _end_labels(ax, ends)


def _draw_e(ax, D):
    x = _xs(D)[0]
    E = D["energy"]
    for key, lab, col, ls in (("E", E.get("scf_label") or "SCF", _COL["ink"], "-"),
                              ("E2", E.get("refined_label") or "refined", _COL["lose"], "--")):
        v = [f.get(key) for f in D["frames"]]
        if any(u is not None for u in v):
            xs = [k for k, u in zip(x, v) if u is not None]
            ax.plot(xs, [u for u in v if u is not None], ls, marker="o", color=col, lw=1.6, ms=3.5, label=lab)
    ax.axhline(0, color=_COL["spec"], lw=0.6, zorder=0)
    _path_axis(ax, D)
    ax.set_ylabel(r"$\Delta E$ (kcal/mol)")
    ax.set_title("Energy along the path")
    ax.legend(fontsize=7.5, loc="best")


def _draw_mol(ax, D, k, tracked, view, near=4.0):
    """One structure, projected on the plane in which the transition state is widest."""
    f = D["frames"][k]
    X = np.array(f["xyz"], float)
    sym = [a["sym"] for a in D["atoms"]]
    B = np.array(f["B"])
    tr = {(b["i"], b["j"]): b for b in tracked}
    hot = {a for q in tr for a in q}
    big = len(sym) > 12
    keep = np.ones(len(sym), bool)
    if big and hot:
        # a large system: show the tracked atoms and their surroundings, not the whole molecule
        H = X[sorted(hot)]
        keep = np.linalg.norm(X[:, None] - H[None], axis=2).min(axis=1) <= near
        X = X - H.mean(axis=0)
    else:
        X = X - X.mean(axis=0)
    P = X @ view.T
    todo = []
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            if not (keep[i] and keep[j]):
                continue
            b, t = B[i, j], tr.get((i, j))
            if t is not None and abs(b) >= 0.03:
                todo.append(((P[i, 2] + P[j, 2]) / 2 - 0.01, "b", i, j, b, _COL[t["kind"]]))
            elif t is None and b >= 0.25:
                todo.append(((P[i, 2] + P[j, 2]) / 2 - 0.01, "b", i, j, b, _COL["spec"]))
    for i in np.flatnonzero(keep):
        todo.append((P[i, 2], "a", int(i), None, None, None))
    for z, what, i, j, b, col in sorted(todo, key=lambda t: t[0]):
        if what == "b":
            weak = abs(b) < 0.5 * D.get("units", {}).get("sigma", 0.6)
            ax.plot([P[i, 0], P[j, 0]], [P[i, 1], P[j, 1]], color=col, lw=1.2 + 2.6 * min(abs(b), 2.0),
                    ls=(0, (2.2, 1.4)) if weak and col != _COL["spec"] else "-", solid_capstyle="round",
                    alpha=0.55 if col == _COL["spec"] and big else 1, zorder=2)
            if col != _COL["spec"]:
                ax.annotate(f"{b:.2f}", ((P[i, 0] + P[j, 0]) / 2, (P[i, 1] + P[j, 1]) / 2), fontsize=6.5, color=col,
                            ha="center", va="center", zorder=6,
                            bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85))
        else:
            dim = big and i not in hot
            r = _RAD.get(sym[i], 0.42) * (0.8 if dim else 1)
            ax.add_patch(__import__("matplotlib").patches.Circle(
                (P[i, 0], P[i, 1]), r, fc=_CPK.get(sym[i], "#c8a2c8"), ec="#3a3a3a", lw=0.6,
                alpha=0.35 if dim else 1, zorder=3))
            if not big or i in hot:
                ax.annotate(D["atoms"][i]["label"], (P[i, 0], P[i, 1]), xytext=(0, 6 + 14 * r), fontsize=6.5,
                            textcoords="offset points", ha="center", weight="bold", zorder=7,
                            bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.75))
    e = np.abs(P[keep, :2]).max() + 0.9
    ax.set_xlim(-e, e)
    ax.set_ylim(-e, e)
    ax.set_aspect("equal")
    ax.set_axis_off()
    role = "Reactant" if k == 0 else "Product" if k == len(D["frames"]) - 1 else "Transition state"
    tag = f.get("tag")
    ax.set_title(role + (f" ({tag})" if tag and tag not in ("R", "TS", "P") else ""), loc="center")


def _view(D, tracked):
    """Rotation that puts the widest spread of the atoms that matter in the plane of the page."""
    X = np.array(D["frames"][D["ts"]]["xyz"])
    hot = sorted({a for b in tracked for a in (b["i"], b["j"])})
    Y = X[hot] if len(hot) >= 3 else X
    Y = Y - Y.mean(axis=0)
    _, _, vt = np.linalg.svd(Y, full_matrices=True)
    if np.linalg.det(vt) < 0:
        vt[2] *= -1
    return vt


def _figures(D):
    """name -> (title, function(ax), size in inches) for every static figure of the report."""
    pairs = _pairs(D)
    tr = _tracked(D, pairs)
    figs = {}
    if D.get("geom"):
        view = _view(D, tr)
        figs["structures"] = ("Structures", lambda axs: [_draw_mol(a, D, k, tr, view) for a, k in
                                                         zip(axs, (0, D["ts"], len(D["frames"]) - 1))], (9.0, 3.4), 3)
    if tr:
        figs["bond_orders"] = ("Bond orders", lambda axs: _draw_bo(axs[0], D, tr), (6.4, 3.6), 1)
        figs["bars"] = ("Shares", lambda axs: _draw_bars(axs[0], D, tr), (6.4, 0.9 + 0.34 * len(tr)), 1)
    figs["progress_map"] = ("Progress map", lambda axs: _draw_map(axs[0], D), (4.4, 4.2), 1)
    if D.get("has_q") and tr:
        figs["charges"] = ("Charges", lambda axs: _draw_q(axs[0], D, tr), (6.4, 3.6), 1)
    if D.get("has_e"):
        figs["energy"] = ("Energy", lambda axs: _draw_e(axs[0], D), (6.4, 3.4), 1)
    return figs, tr


# ---------------------------------------------------------------------------
# text shared by the PDF and the Markdown page
# ---------------------------------------------------------------------------
_BONDS = ("Imbalanced transition state: the channels agree, but individual bonds are at different progress "
          "(per-bond spread above the tolerance), so n_TS is their weighted mean, not a position that every "
          "bond shares.")
_BALANCED = ("Balanced transition state: every channel is at about the same progress, so one position "
             "describes it.")
_VERDICT = {"imbalanced": "Imbalanced transition state: the bonding changes are not in step, so n_TS is a weighted "
                          "mean of channels at different progress.",
            "balanced": _BALANCED, "synchronous": _BALANCED}       # 'synchronous': reports made before 0.16
_NOT_HAMMOND = ("Balance says whether the bonds move together. It is not a test of Hammond's postulate, which "
                "compares n_TS with the Leffler alpha from the energies.")


def _fb(S):
    """Forming-breaking imbalance of a summary (stored as 'asynchronicity' before 0.16)."""
    return S.get("fb_imbalance", S.get("asynchronicity"))


def _outside_line(D):
    """One sentence when a forming or breaking progress leaves the range 0 to 1 somewhere on the path."""
    F, hit = D["frames"], []
    for key, name in (("nf", "forming"), ("nb", "breaking")):
        v = [(f.get(key), i) for i, f in enumerate(F) if f.get(key) is not None]
        if not v:
            continue
        top, bot = max(v), min(v)
        where = lambda i: "the transition state" if i == D["ts"] else f"path point {F[i]['name']}"
        if top[0] > 1.02:
            hit.append(f"the {name} bonds reach {_pct(top[0])} at {where(top[1])}")
        if bot[0] < -0.02:
            hit.append(f"the {name} bonds reach {_pct(bot[0])} at {where(bot[1])}")
    if not hit:
        return ""
    return ("Progress outside 0 to 100%: " + "; ".join(hit) + ". This is not an error. A progress value is a ratio of "
            "bond-order changes, and a bond order can pass its product value on the way (a broken bond that turns more "
            "antibonding than it is in the product). Read such a value as past the product value, not as a percentage done.")


def _hammond_line(D):
    """One sentence on the Hammond-Leffler test, or '' without a Leffler alpha."""
    En = D.get("energy") or {}
    if En.get("alpha") is None or En.get("deviation") is None:
        return ""
    n, a, dev = D["summary"]["n_ts"], En["alpha"], En["deviation"]
    if abs(dev) <= 0.1:
        return f"Hammond-Leffler test: passed. n_TS = {n:.2f} agrees with the Leffler alpha = {a:.2f} (within 0.10)."
    return (f"Hammond-Leffler test: not passed. n_TS = {n:.2f} is {'later' if dev > 0 else 'earlier'} than the "
            f"Leffler alpha = {a:.2f} by {abs(dev):.2f}.")


def _mpv_line(D):
    M = D["summary"].get("mpv") or {}
    if (M.get("n_bonds") or 0) < 2 or M.get("asynchronicity") is None:
        return ""
    return (f"Measures of Moyano, Pericàs and Valentí (1989) over the {M['n_bonds']} bonds with a weight of at "
            f"least 1%: degree of advancement {M['advancement']:.2f}, absolute asynchronicity "
            f"{M['asynchronicity']:.2f}.")


def _key_rows(D):
    S, R = D["summary"], D["summary"].get("reverse") or {}
    ch, rc = S.get("channels", {}), R.get("channels", {})
    rows = [("position of the TS, n_TS", S["n_ts"], R.get("n_ts")),
            ("forming bonds done, n_form", S.get("n_forming_own"), R.get("n_forming_own")),
            ("breaking bonds done, n_break", S.get("n_breaking_own"), R.get("n_breaking_own")),
            ("forming-breaking imbalance, n_break - n_form", _fb(S), _fb(R))]
    if D.get("has_cls"):
        rows += [("sigma system done, n_sigma", ch.get("sigma"), rc.get("sigma")),
                 ("pi system done, n_pi", ch.get("pi"), rc.get("pi"))]
    return rows


def _energy_rows(D):
    out = []
    for s in (D.get("energy") or {}).get("sets", []):
        out.append((s["label"], s.get("barrier"), s.get("barrier_rev"), s.get("reaction"), s.get("dE0"),
                    s.get("alpha"), s.get("alpha_rev")))
    return out


# ---------------------------------------------------------------------------
# writers
# ---------------------------------------------------------------------------
_BROWSERS = ("google-chrome", "google-chrome-stable", "chromium", "chromium-browser", "chrome", "msedge",
             "microsoft-edge", "brave-browser",
             "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
             "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
             "/Applications/Chromium.app/Contents/MacOS/Chromium",
             "/Applications/Brave Browser.app/Contents/MacOS/Brave Browser",
             r"C:\Program Files\Google\Chrome\Application\chrome.exe",
             r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe")


def find_browser():
    """A Chrome-family browser that can print a page to PDF without a window, or None."""
    import os
    import shutil
    for b in (os.environ.get("SYNCHROTS_BROWSER"),) + _BROWSERS:
        if b and (shutil.which(b) or os.path.isfile(b)):
            return shutil.which(b) or b
    return None


def write_pdf(html_path, path, options=""):
    """Print the report page itself to PDF with a headless Chrome, Chromium, Edge or Brave.

    The PDF is what the page's own "Print / save as PDF" button gives with the default print layout:
    the tracked bonds, still pictures of R, TS and P, and every diagram. 'options' is a comma-separated
    choice of landscape, two (columns), all (every path point as a picture) and table.
    Set SYNCHROTS_BROWSER to the browser's path if it is not found.
    """
    import os
    import subprocess
    exe = find_browser()
    if exe is None:
        raise RuntimeError('no Chrome, Chromium, Edge or Brave found for the pdf format. Open the HTML report and '
                           'use its "Print / save as PDF" button, or set SYNCHROTS_BROWSER to the browser\'s path.')
    url = Path(html_path).resolve().as_uri() + "#print" + ("=" + options if options else "")
    out = Path(path).resolve()
    cmd = [exe, "--headless", "--disable-gpu", "--disable-background-networking", "--no-first-run", "--no-pdf-header-footer", "--print-to-pdf-no-header",
           "--virtual-time-budget=4000", f"--print-to-pdf={out}", url]
    if hasattr(os, "geteuid") and os.geteuid() == 0:
        cmd.insert(1, "--no-sandbox")
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    if not out.exists() or out.stat().st_size < 1000:
        raise RuntimeError(f"{exe} did not write the PDF: {r.stderr.strip()[-300:]}")
    return str(out)


def write_markdown(D, path, html_name=None):
    """A Markdown page with PNG figures in '<stem>_files/'. GitHub renders it, mathematics included."""
    plt = _mpl()
    path = Path(path)
    figdir = path.with_name(path.stem + "_files")
    figdir.mkdir(exist_ok=True)
    figs, tr = _figures(D)
    for name, (_, draw, size, n) in figs.items():
        fig, axs = plt.subplots(1, n, figsize=size, squeeze=False)
        draw(list(axs[0]))
        fig.savefig(figdir / f"{name}.png", bbox_inches="tight", facecolor="white")
        plt.close(fig)

    def img(name, alt):
        return f"![{alt}]({figdir.name}/{name}.png)\n" if name in figs else ""
    m = lambda s: "$`" + s + "`$"
    sym = {"n_TS": m(r"n_{\mathrm{TS}}"), "n_form": m(r"n_{\mathrm{form}}"), "n_break": m(r"n_{\mathrm{break}}"),
           "n_sigma": m(r"n_{\sigma}"), "n_pi": m(r"n_{\pi}")}

    def tex(s):
        for a in sorted(sym, key=len, reverse=True):
            s = s.replace(a, sym[a])
        return s.replace("sigma system", m(r"\sigma") + " system").replace("pi system", m(r"\pi") + " system")
    L = [f"# {D['title']}", "",
         f"{len(D['atoms'])} atoms, {len(D['frames'])} path points, bond orders from {D.get('source', 'the files')}."
         + (f" Interactive version: [{html_name}]({html_name}) (download and open in a browser)." if html_name else ""),
         "", "## Transition state from bond orders", "", "| | forward | reverse |", "|---|---:|---:|"]
    for name, fwd, rev in _key_rows(D):
        sg = name.startswith("forming-breaking")
        L.append(f"| {tex(name)} | {_f(fwd, sign=sg)} | {_f(rev, sign=sg)} |")
    Sm = D["summary"]
    bonds = Sm.get("reason") == "bonds" or (Sm.get("reason") is None and Sm.get("verdict") == "imbalanced"
                                            and (Sm.get("range") or 0) <= 0.1)
    L += ["", _BONDS if bonds else _VERDICT.get(Sm.get("verdict"), ""), "", _NOT_HAMMOND, ""]
    if _outside_line(D):
        L += [_outside_line(D), ""]
    for extra in (_hammond_line(D), _mpv_line(D)):
        if extra:
            L += [extra, ""]
    for w in D.get("warnings") or []:
        L += [f"> **Check:** {w}", ""]
    L += [img("structures", "Reactant, transition state and product"),
          "Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. "
          "Numbers are bond orders.", "", "## Bond orders along the path", "", img("bond_orders", "Bond orders"),
          "## Progress map", "", img("progress_map", "Progress map"), "## Which bonds carry the progress", "",
          img("bars", "Share of each bond"),
          "| bond | change | " + m(r"\Delta B_{\mathrm{P}}") + " | weight | share " + m("c_{AB}") + " | done at the TS |",
          "|---|---|---:|---:|---:|---:|"]
    for b in tr:
        L.append(f"| {b['label']} | {'no net change' if b['kind'] == 'same' else b['kind']} | {b['dP']:+.2f} | "
                 f"{_pct(b['weight'])} | {b['contrib']:.2f} | {_pct(b['ratio'])} |")
    L.append("")
    if "charges" in figs:
        L += ["## Charges along the path", "", img("charges", "Atomic charges")]
    if "energy" in figs:
        L += ["## Energy along the path", "", img("energy", "Energy profile"),
              "| kcal/mol | " + " | ".join(m(x) for x in (r"\Delta E^{\ddagger}_{\mathrm{f}}",
                                                           r"\Delta E^{\ddagger}_{\mathrm{r}}", r"\Delta E_{\mathrm{rxn}}",
                                                           r"\Delta E^{\ddagger}_{0}", r"\alpha_{\mathrm{f}}",
                                                           r"\alpha_{\mathrm{r}}")) + " |", "|---|" + "---:|" * 6]
        for lab, *v in _energy_rows(D):
            L.append(f"| {lab} | " + " | ".join(_f(x, nd) for x, nd in zip(v, (1, 1, 1, 1, 2, 2))) + " |")
        L.append("")
    L += ["## Text report", "", "```", (D.get("report") or "").rstrip(), "```", "",
          "Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).", ""]
    path.write_text("\n".join(x for x in L if x is not None), encoding="utf-8")
    return path


def write_xyz(D, path):
    """The path as one multi-structure XYZ file; the comment line carries the point's name and numbers."""
    if not D.get("geom"):
        raise ValueError("the report holds no geometries")
    out = []
    for k, f in enumerate(D["frames"]):
        bits = [f"point={k + 1}", f"name={(f.get('tag') or f['name']).replace(' ', '_')}",
                "role=" + ("R" if k == 0 else "P" if k == len(D["frames"]) - 1 else "TS" if k == D["ts"] else "path")]
        if f.get("n") is not None:
            bits.append(f"n={f['n']:.4f}")
        if f.get("E") is not None:
            bits.append(f"dE_kcal_mol={f['E']:.3f}")
        out += [str(len(D["atoms"])), " ".join(bits)]
        out += [f"{a['sym']:<2s} {x:14.8f} {y:14.8f} {z:14.8f}" for a, (x, y, z) in zip(D["atoms"], f["xyz"])]
    Path(path).write_text("\n".join(out) + "\n", encoding="utf-8")
    return path


def write_csv(D, stem):
    """Tables: '<stem>_path.csv', '<stem>_summary.csv' (one row: the key numbers, the verdict and its
    reason), '<stem>_bond_orders.csv' and, with charges, '<stem>_charges.csv'."""
    stem = str(stem)
    F = D["frames"]
    names = [(f.get("tag") or f["name"]) for f in F]
    done = []
    with open(stem + "_path.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["point", "name", "role", "n", "n_form", "n_break", "n_sigma", "n_pi", "dE_kcal_mol",
                    "dE_refined_kcal_mol", "path_length_fraction", "n_sigma_form", "n_sigma_break", "n_pi_form",
                    "n_pi_break"])
        for k, f in enumerate(F):
            role = "R" if k == 0 else "P" if k == len(F) - 1 else "TS" if k == D["ts"] else ""
            w.writerow([k + 1, names[k], role] + [("" if f.get(x) is None else f"{f[x]:.6g}") for x in
                                                  ("n", "nf", "nb", "ns", "np", "E", "E2", "s", "sf", "sb", "pf", "pb")])
    done.append(stem + "_path.csv")
    S = D["summary"]
    reason = S.get("reason") or ("bonds" if S.get("verdict") == "imbalanced" and (S.get("range") or 0) <= 0.1
                                 else "channels" if S.get("verdict") == "imbalanced" else "")
    with open(stem + "_summary.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["title", "n_TS", "n_form", "n_break", "fb_imbalance", "n_sigma", "n_pi", "range", "spread",
                    "verdict", "reason", "mpv_advancement", "mpv_asynchronicity", "mpv_bonds"])
        ch = S.get("channels") or {}
        w.writerow([D["title"]] + [("" if x is None else f"{x:.6g}") for x in
                                   (S.get("n_ts"), S.get("n_forming_own"), S.get("n_breaking_own"),
                                    _fb(S), ch.get("sigma"), ch.get("pi"), S.get("range"),
                                    S.get("spread"))] + [S.get("verdict") or "", reason]
                   + [("" if x is None else f"{x:.6g}") for x in
                      ((S.get("mpv") or {}).get("advancement"), (S.get("mpv") or {}).get("asynchronicity"),
                       (S.get("mpv") or {}).get("n_bonds"))])
    done.append(stem + "_summary.csv")
    pairs = _pairs(D)
    with open(stem + "_bond_orders.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["atom_A", "atom_B", "change", "weight", "share_of_n_TS", "done_at_TS"] + names)
        for (i, j), b in sorted(pairs.items(), key=lambda t: -t[1]["weight"]):
            v = [f["B"][i][j] for f in F]
            if max(abs(x) for x in v) < 0.02:
                continue
            w.writerow([D["atoms"][i]["label"], D["atoms"][j]["label"], b["kind"], f"{b['weight']:.5f}",
                        f"{b['contrib']:.5f}", "" if b["ratio"] is None or b["kind"] == "same" else f"{b['ratio']:.4f}"]
                       + [f"{x:.5f}" for x in v])
    done.append(stem + "_bond_orders.csv")
    if D.get("has_q"):
        with open(stem + "_charges.csv", "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["atom"] + names)
            for a, atom in enumerate(D["atoms"]):
                w.writerow([atom["label"]] + [f"{f['q'][a]:.5f}" for f in F])
        done.append(stem + "_charges.csv")
    return done


def write_json(D, path):
    Path(path).write_text(json.dumps(D, indent=1), encoding="utf-8")
    return path


def export_report(html, stem, formats=("pdf", "md"), html_name=None, pdf_options=""):
    """Write a report in other formats. Returns the list of files written.

    html      the report (HTML text, a path to it, or its data dict)
    stem      output path without extension, e.g. 'reports/reaction'
    formats   any of 'pdf', 'md', 'xyz', 'csv', 'json', or 'all'
    html_name file name of the interactive report, linked from the Markdown page
    pdf_options  print layout for the pdf: comma-separated landscape, two, all, table
    """
    D = report_data(html)
    src = None if isinstance(html, dict) or "<html" in str(html)[:400].lower() else Path(str(html))
    if isinstance(formats, str):
        formats = formats.split(",")
    formats = [f.strip().lower() for f in formats if f.strip()]
    if "all" in formats:
        formats = list(FORMATS)
    bad = [f for f in formats if f not in FORMATS]
    if bad:
        raise ValueError(f"unknown format {bad[0]!r}; choose from {', '.join(FORMATS)} or all")
    stem = str(stem)
    Path(stem).parent.mkdir(parents=True, exist_ok=True)
    out = []
    for f in formats:
        if f == "pdf":
            if src is None:
                # the page itself is printed, so it has to exist as a file
                src = Path(stem + ".html")
                if not src.exists():
                    if isinstance(html, dict):
                        raise ValueError("the pdf format needs the HTML report, not only its data")
                    src.write_text(str(html), encoding="utf-8")
                    out.append(str(src))
            out.append(write_pdf(src, stem + ".pdf", options=pdf_options))
        elif f == "md":
            out.append(str(write_markdown(D, stem + ".md", html_name=html_name)))
        elif f == "xyz":
            if D.get("geom"):
                out.append(str(write_xyz(D, stem + "_path.xyz")))
        elif f == "csv":
            out += write_csv(D, stem)
        elif f == "json":
            out.append(str(write_json(D, stem + ".json")))
    return out


def main(argv=None):
    import argparse
    ap = argparse.ArgumentParser(prog="synchrots-export",
                                 description="Write an existing SynchroTS HTML report as PDF, Markdown, XYZ, CSV or JSON.")
    ap.add_argument("report", help="the HTML report")
    ap.add_argument("--formats", default="pdf,md", help="comma-separated: pdf, md, xyz, csv, json, or all "
                                                         "(default pdf,md)")
    ap.add_argument("-o", "--out", default=None, help="output path without extension (default: next to the report)")
    ap.add_argument("--pdf-options", default="", help="print layout of the pdf, comma-separated: landscape, two "
                                                      "(columns), all (a picture of every path point), table")
    a = ap.parse_args(argv)
    stem = a.out or str(Path(a.report).with_suffix(""))
    for f in export_report(a.report, stem, formats=a.formats, html_name=Path(a.report).name,
                           pdf_options=a.pdf_options):
        print(f"wrote {f}")


if __name__ == "__main__":
    main()
