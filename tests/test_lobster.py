"""Tests for the LOBSTER reader (synchrots.lobster). Run with: python -m pytest tests/ -q

Synthetic ICOBILIST files are written to a tmp dir: a 2x2 Pt square (one layer, 5 A cell) with an H2
molecule dissociating onto it, three images R, TS, P. The real-data test uses the Pt(111)/H stretch series
in <proposal folder>/test_data/lobster/[stretch_Pt_H_fcc/]dz*/ when present (or $SYNCHROTS_LOBSTER_DATA)."""

import glob
import os
import re
import warnings
from pathlib import Path

import numpy as np
import pytest

import synchrots
from synchrots import lobster as L

REAL = Path(os.environ.get("SYNCHROTS_LOBSTER_DATA",
                           Path(__file__).resolve().parents[2] / "test_data" / "lobster"))

POSCAR = """Pt4 H2 synthetic
1.0
   5.0 0.0 0.0
   0.0 5.0 0.0
   0.0 0.0 15.0
Pt H
4 2
Direct
 0.00 0.00 0.20
 0.50 0.00 0.20
 0.00 0.50 0.20
 0.50 0.50 0.20
 0.05 0.00 0.33
 0.45 0.00 0.33
"""

# image -> {pair: value}; the H-H bond breaks, two Pt-H bonds form, the lattice weakens a little
IMAGES = [
    {"HH": 0.90, "PtH": 0.10, "PtPt": 0.400, "PtPt_x": 0.400},     # R
    {"HH": 0.45, "PtH": 0.40, "PtPt": 0.390, "PtPt_x": 0.390},     # TS
    {"HH": 0.00, "PtH": 0.70, "PtPt": 0.380, "PtPt_x": 0.380},     # P
]


def _row(no, a, b, d, t, v, split=(0.5, 0.5)):
    return f"{no:5d}  {a:10s} {b:10s} {d:9.5f}  {t[0]:2d} {t[1]:2d} {t[2]:2d}  {v * split[0]:10.5f} {v * split[1]:10.5f}\n"


def write_dir(d, vals, orbital=True, bad_orbital=False, duplicate=True, index="icobi", energy=-100.0,
              extra_rows=()):
    """One synthetic LOBSTER directory. Orbitalwise rows split every atom pair into shells that add to the total."""
    d = Path(d); d.mkdir(parents=True, exist_ok=True)
    (d / "POSCAR").write_text(POSCAR)
    sign = -1.0 if index == "icohp" else 1.0           # the file holds ICOHP (negative = bonding)
    name = {"icobi": "ICOBI", "icoop": "ICOOP", "icohp": "ICOHP"}[index]
    out = [f"{name}#   atomMU   atomNU   distance   translation   {name} (spin 1)   {name} (spin 2)\n"]
    pairs = []
    # Pt square: in-cell neighbors and the periodic images across the boundary
    pairs += [("Pt1", "Pt2", 2.5, (0, 0, 0), vals["PtPt"]), ("Pt1", "Pt2", 2.6, (-1, 0, 0), vals["PtPt_x"]),
              ("Pt1", "Pt3", 2.5, (0, 0, 0), vals["PtPt"]), ("Pt1", "Pt3", 2.6, (0, -1, 0), vals["PtPt_x"]),
              ("Pt2", "Pt4", 2.5, (0, 0, 0), vals["PtPt"]), ("Pt2", "Pt4", 2.6, (0, -1, 0), vals["PtPt_x"]),
              ("Pt3", "Pt4", 2.5, (0, 0, 0), vals["PtPt"]), ("Pt3", "Pt4", 2.6, (-1, 0, 0), vals["PtPt_x"])]
    pairs += [("Pt1", "H5", 2.0, (0, 0, 0), vals["PtH"]), ("Pt2", "H6", 2.0, (0, 0, 0), vals["PtH"])]
    pairs += [("H5", "H6", 2.0, (0, 0, 0), vals["HH"])]
    if duplicate:                                       # an explicit cohpbetween line repeats a generator pair
        pairs.insert(0, ("H5", "H6", 2.0, (0, 0, 0), vals["HH"]))
    for no, (a, b, dist, t, v) in enumerate(pairs, 1):
        out.append(_row(no, a, b, dist, t, sign * v))
        if orbital and v != 0:
            if a.startswith("Pt") and b.startswith("Pt"):
                parts = [(f"{a}_6s", f"{b}_6s", 0.3), (f"{a}_6s", f"{b}_5d_z2", 0.3), (f"{a}_5d_xy", f"{b}_5d_xy", 0.4)]
            elif a.startswith("Pt"):
                parts = [(f"{a}_6s", f"{b}_1s", 0.4), (f"{a}_5d_z2", f"{b}_1s", 0.6)]
            else:
                parts = [(f"{a}_1s", f"{b}_1s", 1.0)]
            if bad_orbital:
                parts[0] = (parts[0][0], parts[0][1], parts[0][2] + 0.5)
            for oa, ob, f in parts:
                out.append(_row(no, oa, ob, dist, t, sign * v * f))
    out += list(extra_rows)
    (d / L.INDEX_FILES[index]).write_text("".join(out))
    (d / "CHARGE.lobster").write_text("atom  element  Mulliken  Loewdin\n" +
                                      "".join(f"{k + 1} {s} {q:.3f} {q * 0.9:.3f}\n"
                                              for k, (s, q) in enumerate([("Pt", 0.05)] * 4 + [("H", -0.1)] * 2)))
    (d / "OUTCAR").write_text(f"  free  energy   TOTEN  =  {energy - 0.001:.6f} eV\n\n"
                              f"  energy  without entropy=  {energy:.6f}  energy(sigma->0) =  {energy:.6f}\n")
    (d / "lobsterout").write_text("abs. charge spilling: 1.23%\nabs. total spilling: 2.34%\n...\nfinished in 1 s\n")
    return str(d)


@pytest.fixture(scope="module")
def dirs(tmp_path_factory):
    root = tmp_path_factory.mktemp("lob")
    return [write_dir(root / n, v) for n, v in zip(("R", "TS", "P"), IMAGES)]


def test_detection_and_layout(dirs, tmp_path):
    assert all(L.is_lobster_dir(d) for d in dirs)
    assert not L.is_lobster_dir(tmp_path) and not L.is_lobster_dir(__file__)
    # a lobster/ subfolder with the lists and the VASP files one level up
    v = tmp_path / "img"; (v / "lobster").mkdir(parents=True)
    for f in ("ICOBILIST.lobster", "CHARGE.lobster", "lobsterout"):
        os.rename(Path(write_dir(tmp_path / "tmp", IMAGES[0])) / f, v / "lobster" / f) if f == "ICOBILIST.lobster" \
            else (v / "lobster" / f).write_text((tmp_path / "tmp" / f).read_text())
    (v / "POSCAR").write_text(POSCAR)
    assert L.is_lobster_dir(v)
    r = L.read_lobster_dir(v)
    assert r["labels"] == ["Pt1", "Pt2", "Pt3", "Pt4", "H5", "H6"] and r["charges"] is not None


def test_translation_and_spin_summing(dirs):
    r = L.read_lobster_dir(dirs[0])
    B = r["bo"]
    assert B.shape == (6, 6) and np.allclose(B, B.T) and np.all(np.diag(B) == 0)
    # Pt1-Pt2: two periodic images, each written as two spin columns of half the value
    assert abs(B[0, 1] - (IMAGES[0]["PtPt"] + IMAGES[0]["PtPt_x"])) < 1e-9
    assert abs(B[4, 5] - IMAGES[0]["HH"]) < 1e-9                     # the duplicate explicit row counted once
    assert r["duplicates"] == 1
    r1 = L.read_lobster_dir(dirs[0], sum_translations=False)
    assert abs(r1["bo"][0, 1] - IMAGES[0]["PtPt"]) < 1e-9           # shortest image only
    assert r["sum_translations"] and not r1["sum_translations"]


def test_orbitalwise_rows(dirs, tmp_path):
    r = L.read_lobster_dir(dirs[0])
    # orbitalwise rows do not enter the atom-pair matrix ...
    rows = L.read_list_rows(Path(dirs[0]) / "ICOBILIST.lobster")
    assert sum(1 for x in rows if x[5] is not None) > sum(1 for x in rows if x[5] is None)
    M, _ = L.pair_matrix(rows, 6)
    assert np.allclose(M, r["bo"])
    # ... but give an additive shell split
    oc = r["orbital_classes"]
    assert set(oc) == {"s-s", "s-d", "d-d"}
    assert np.abs(sum(oc.values()) - r["bo"]).max() < 1e-9
    assert abs(oc["s-s"][4, 5] - IMAGES[0]["HH"]) < 1e-9 and oc["d-d"][4, 5] == 0
    assert abs(oc["s-d"][0, 4] - 0.6 * IMAGES[0]["PtH"]) < 1e-9
    assert r["shell_residual"] < 1e-9
    # a split that does not close is dropped with a warning
    bad = write_dir(tmp_path / "bad", IMAGES[0], bad_orbital=True)
    with pytest.warns(UserWarning, match="orbitalwise rows sum"):
        rb = L.read_lobster_dir(bad)
    assert rb["orbital_classes"] is None and rb["shell_residual"] > 1e-3
    # no orbitalwise rows at all: None, no residual, no warning
    plain = write_dir(tmp_path / "plain", IMAGES[0], orbital=False)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        rp = L.read_lobster_dir(plain)
    assert rp["orbital_classes"] is None and rp["shell_residual"] is None


def test_side_data(dirs):
    r = L.read_lobster_dir(dirs[1])
    assert r["labels"] == ["Pt1", "Pt2", "Pt3", "Pt4", "H5", "H6"] and r["symbols"] == ["Pt"] * 4 + ["H"] * 2
    assert np.allclose(r["cell"], np.diag([5.0, 5.0, 15.0]))
    assert np.allclose(r["xyz"][4], [0.25, 0.0, 4.95])
    assert np.allclose(r["charges"], [0.05] * 4 + [-0.1] * 2) and np.allclose(r["loewdin"], np.array([0.05] * 4 + [-0.1] * 2) * 0.9)
    assert abs(r["energy_eV"] + 100.0) < 1e-9 and abs(r["energy"] + 100.0 * L.EV_TO_HARTREE) < 1e-12
    assert r["spilling"] == [1.23] and r["total_spilling"] == [2.34] and r["finished"]
    assert r["index"] == "icobi" and r["index_name"] == "ICOBI"


def test_select(dirs):
    r = L.read_lobster_dir(dirs[0], select="1-2,5,6")
    assert r["labels"] == ["Pt1", "Pt2", "H5", "H6"] and r["bo"].shape == (4, 4)
    assert abs(r["bo"][0, 2] - IMAGES[0]["PtH"]) < 1e-9 and len(r["charges"]) == 4 and r["xyz"].shape == (4, 3)
    assert r["orbital_classes"]["s-s"].shape == (4, 4) and r["classes"]["lattice"].shape == (4, 4)
    assert L.parse_select([1, 3], 6) == [0, 2]
    with pytest.raises(ValueError):
        L.parse_select("7", 6)


def test_class_split_identity_and_additive_nts(dirs):
    reps = [L.read_lobster_dir(d) for d in dirs]
    for r in reps:
        c = r["classes"]
        assert set(c) == {"adsorbate", "interface", "lattice"}
        assert np.allclose(c["adsorbate"] + c["interface"] + c["lattice"], r["bo"])
        assert c["adsorbate"][4, 5] == r["bo"][4, 5] and c["interface"][0, 4] == r["bo"][0, 4]
        assert c["lattice"][0, 1] == r["bo"][0, 1] and c["lattice"][0, 4] == 0 and c["adsorbate"][0, 1] == 0
    res = synchrots.analyze_reaction(*dirs)
    assert res["source"] == "lobster" and res["labels"] == reps[0]["labels"]
    ref = synchrots.analyze_matrices(*(r["bo"] for r in reps))
    assert abs(res["bonding"]["n_ts"] - ref["bonding"]["n_ts"]) < 1e-12
    nc = res["classes"]["n_class"]
    assert set(nc) == {"adsorbate", "interface", "lattice"}
    assert abs(sum(nc.values()) - res["bonding"]["n_ts"]) < 1e-12
    assert res["classes"]["classes"] == ["adsorbate", "interface", "lattice"]
    # own progress of every class: this synthetic path is synchronous within each class
    own = res["classes"]["own_progress"]
    assert abs(own["adsorbate"] - 0.5) < 1e-9 and abs(own["interface"] - 0.5) < 1e-9 and abs(own["lattice"] - 0.5) < 1e-9
    assert set(res["class_analysis"]) == {"adsorbate", "interface", "lattice"}
    assert res["orbital_classes"] is not None and len(res["orbital_classes"]) == 3
    # the orbital-shell split goes through the same machinery
    oc = synchrots.bonding_by_class(*(r["bo"] for r in reps), *res["orbital_classes"])
    assert abs(sum(oc["n_class"].values()) - res["bonding"]["n_ts"]) < 1e-12 and oc["classes"] == ["s-s", "s-d", "d-d"]
    # the printed summary works with these class names
    synchrots.summary(res)


def test_noise_floor(dirs):
    reps = [L.read_lobster_dir(d) for d in dirs]
    mats = [r["bo"] for r in reps]
    # lattice pairs change by 0.04 (two images of 0.02); a floor of 0.05 removes them, 0.03 keeps them
    out, cls, info = L.noise_floor(mats, 0.05, [r["classes"] for r in reps])
    assert info["n_dropped"] == 4 and info["n_kept"] == 3 and abs(info["sum_abs_dp"] - 4 * 0.04) < 1e-9
    assert np.allclose(out[2][0, 1], mats[0][0, 1]) and np.allclose(out[1][0, 1], mats[0][0, 1])
    assert np.allclose(out[2][4, 5], mats[2][4, 5])
    assert np.allclose(cls[2]["lattice"], cls[0]["lattice"]) and np.allclose(cls[2]["adsorbate"], reps[2]["classes"]["adsorbate"])
    for m, c in zip(out, cls):
        assert np.allclose(c["adsorbate"] + c["interface"] + c["lattice"], m)
    ref = synchrots.analyze_matrices(*out)
    res = synchrots.analyze_reaction(*dirs, min_dp=0.05)
    assert abs(res["bonding"]["n_ts"] - ref["bonding"]["n_ts"]) < 1e-12 and res["noise"]["n_dropped"] == 4
    assert abs(res["bonding"]["w_breaking"] - 0.9 ** 2 / (0.9 ** 2 + 2 * 0.6 ** 2)) < 1e-9   # H-H only
    _, _, info2 = L.noise_floor(mats, 0.03)
    assert info2["n_dropped"] == 0
    assert "4 pairs dropped" in L.noise_floor_line(info)


def test_scale_option(dirs, tmp_path):
    csv = tmp_path / "scale.csv"
    csv.write_text("elemA,elemB,factor\n# Pt-H ICOBI per MinPop bond order\nH,Pt,2.0\n")
    r0 = L.read_lobster_dir(dirs[0])
    r = L.read_lobster_dir(dirs[0], scale=str(csv))
    assert abs(r["bo"][0, 4] - r0["bo"][0, 4] / 2.0) < 1e-12 and abs(r["bo"][0, 1] - r0["bo"][0, 1]) < 1e-12
    assert r["unscaled_pairs"] == [("H", "H"), ("Pt", "Pt")]
    assert abs(r["orbital_classes"]["s-d"][0, 4] - r0["orbital_classes"]["s-d"][0, 4] / 2.0) < 1e-12
    r2 = L.read_lobster_dir(dirs[0], scale={("Pt", "H"): 2.0, ("Pt", "Pt"): 0.5, ("H", "H"): 1.0})
    assert r2["unscaled_pairs"] == [] and abs(r2["bo"][0, 1] - 2 * r0["bo"][0, 1]) < 1e-12
    with pytest.raises(ValueError):
        L.read_scale({("Pt", "H"): 0.0})


def test_icohp_sign_and_icoop_warning(tmp_path):
    d = write_dir(tmp_path / "h", IMAGES[0], index="icohp")
    r = L.read_lobster_dir(d, index="icohp")
    assert r["bo"][4, 5] > 0 and abs(r["bo"][4, 5] - IMAGES[0]["HH"]) < 1e-9 and r["index_name"].startswith("-ICOHP")
    with pytest.raises(FileNotFoundError):
        L.read_lobster_dir(d, index="icobi")
    with pytest.raises(ValueError):
        L.read_lobster_dir(d, index="wiberg")
    # ICOOP on a Cu slab: the 3d-metal warning
    c = write_dir(tmp_path / "cu", IMAGES[0], index="icoop")
    (Path(c) / "POSCAR").write_text(POSCAR.replace("Pt H", "Cu H"))
    with pytest.warns(UserWarning, match="3d metals"):
        rc = L.read_lobster_dir(c, index="icoop")
    assert rc["warnings"] and "Cu" in rc["warnings"][0] and rc["classes"]["lattice"][0, 1] != 0
    assert L.icoop_warning(["Pt", "H"]) is None
    # min_abs zeroes small pairs
    assert L.read_lobster_dir(tmp_path / "h", index="icohp", min_abs=0.2)["bo"][0, 4] == 0


def test_load_three_and_analyze_files(dirs):
    R, T, P, lab = synchrots.load_three(*dirs, kind="lobster", select="1,2,5,6")
    assert R.shape == (4, 4) and lab == ["Pt1", "Pt2", "H5", "H6"]
    res = synchrots.analyze_files(*dirs, kind="lobster", index="icobi")
    assert res["source"] == "lobster" and "classes" in res
    with pytest.raises(ValueError, match="mixing"):
        synchrots.analyze_reaction(dirs[0], dirs[1], str(Path(__file__).resolve().parents[1] / "examples" / "data" / "sn2_P.log"))


def _report_data(html):
    import json
    return json.loads(re.search(r"const D=(\{.*?\});\nconst \$", html, re.S).group(1))


def test_report_lobster_kind(dirs, tmp_path):
    from synchrots import report
    res = synchrots.analyze_reaction(*dirs)
    html = synchrots.build_report(dirs, title="H2 on Pt square")       # detected from the directories
    d = _report_data(html)
    assert abs(d["summary"]["n_ts"] - res["bonding"]["n_ts"]) < 1e-12
    assert d["geom"] and not d["has_cls"] and d["classes"] == ["adsorbate", "interface", "lattice"]
    assert abs(sum(d["summary"]["n_class"].values()) - d["summary"]["n_ts"]) < 1e-9
    assert d["cell"] and len(d["cell_inv"]) == 3 and d["cell_origin"] and len(d["cell_frac"]) == 2
    assert d["has_e"] and d["energy"]["scf_label"] == "DFT (OUTCAR)" and d["has_q"]
    assert "LOBSTER ICOBI" in d["source"] and [a["label"] for a in d["atoms"]] == res["labels"]
    assert "periodic" in (d["note"] or "").lower()
    assert "lobster" in report.KINDS
    # CLI: index, select, noise floor, scale; the noise-floor line reaches the checks box
    csv = tmp_path / "s.csv"; csv.write_text("Pt,H,2.0\n")
    out = tmp_path / "r.html"
    report.main(dirs + ["--kind", "lobster", "--index", "icobi", "--select", "1-2,5,6", "--min-dp", "0.05",
                        "--scale", str(csv), "--ts", "1", "-o", str(out)])
    d2 = _report_data(out.read_text(encoding="utf-8"))
    assert len(d2["atoms"]) == 4 and d2["noise"]["n_dropped"] == 1 and d2["noise"]["min_dp"] == 0.05
    assert any("Noise floor" in w for w in d2["warnings"]) and any("Scale: no factor" in w for w in d2["warnings"])
    sel = [L.read_lobster_dir(x, select="1-2,5,6", scale=str(csv))["bo"] for x in dirs]
    sel, _, _ = L.noise_floor(sel, 0.05)
    assert abs(d2["summary"]["n_ts"] - synchrots.analyze_matrices(*sel)["bonding"]["n_ts"]) < 1e-12
    # a longer path with --ts, ICOOP on Pt (no warning), minimum-image unwrapping does not move in-cell atoms
    html5 = synchrots.build_report([dirs[0], dirs[0], dirs[1], dirs[2], dirs[2]], ts=2, lobster={"index": "icobi"})
    d5 = _report_data(html5)
    assert len(d5["frames"]) == 5 and abs(d5["frames"][2]["n"] - res["bonding"]["n_ts"]) < 1e-12


def test_unwrap_path():
    cell = np.diag([5.0, 5.0, 15.0])
    a = np.array([[4.9, 0.0, 3.0], [1.0, 1.0, 3.0]])
    b = np.array([[0.1, 0.0, 3.0], [1.1, 1.0, 3.0]])                  # atom 1 crossed the boundary
    out = L.unwrap_path([a, b], cell)
    assert np.allclose(out[1][0], [5.1, 0.0, 3.0]) and np.allclose(out[1][1], b[1])


STRETCH = REAL / "stretch_Pt_H_fcc" if (REAL / "stretch_Pt_H_fcc").is_dir() else REAL


@pytest.mark.skipif(not glob.glob(str(STRETCH / "dz*")), reason="real LOBSTER test data not present")
def test_real_stretch_series(tmp_path):
    """Pt(111)/H fcc stretch series as a pseudo-path: R = smallest dz, P = dz+1.00 (eight rigid displacements)."""
    from synchrots import report
    dz = sorted(glob.glob(str(STRETCH / "dz*")), key=lambda p: float(os.path.basename(p)[2:]))
    dz = [d for d in dz if L.is_lobster_dir(d)]
    assert len(dz) >= 3
    r = L.read_lobster_dir(dz[0])
    assert r["bo"].shape[0] == len(r["labels"]) and r["symbols"].count("H") >= 1
    res = synchrots.analyze_reaction(dz[0], dz[len(dz) // 2], dz[-1], min_dp=0.02)
    assert res["source"] == "lobster" and abs(sum(res["classes"]["n_class"].values()) - res["bonding"]["n_ts"]) < 1e-9
    # the three Pt-H bonds of the fcc site progress alike
    b = res["bonding"]
    h = [k for k, s in enumerate(r["symbols"]) if s == "H"][0]
    pt = [k for k in np.argsort(-np.abs(b["dP"][h]))[:3]]
    ratios = [b["ratio"][h, k] for k in pt]
    assert np.ptp(ratios) < 0.1, ratios
    out = tmp_path / "stretch.html"
    report.main(dz + ["--kind", "lobster", "--index", "icobi", "--ts", str(len(dz) // 2), "--min-dp", "0.02", "-o", str(out)])
    d = _report_data(out.read_text(encoding="utf-8"))
    n = [f["n"] for f in d["frames"]]
    assert abs(n[0]) < 1e-12 and abs(n[-1] - 1) < 1e-12 and all(x <= y + 1e-9 for x, y in zip(n, n[1:]))
