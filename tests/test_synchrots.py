"""Tests for synchrots. Run with: python -m pytest tests/ -q"""

from pathlib import Path

import numpy as np
import pytest

import synchrots

DATA = Path(__file__).resolve().parents[1] / "examples" / "data"
FILES = [DATA / f"sn2_{s}.log" for s in ("R", "TS", "P")]


@pytest.fixture(scope="module")
def result():
    return synchrots.analyze_reaction(*FILES)


def test_parse_shape_and_electrons():
    mbs = synchrots.parse_mbs_condensed(synchrots.read_output(FILES[1]))
    assert mbs.shape == (7, 7)
    assert np.allclose(mbs, mbs.T)
    assert np.isclose(mbs.sum(), 28.0, atol=1e-4)


def test_bond_orders_diagonal_zero():
    mbs = synchrots.parse_mbs_condensed(synchrots.read_output(FILES[1]))
    bo = synchrots.mbs_bond_orders(mbs)
    assert np.allclose(np.diag(bo), 0.0)
    assert np.isclose(bo[0, 2], 2 * mbs[0, 2])


def test_labels(result):
    assert result["labels"] == ["O1", "H2", "C3", "H4", "H5", "H6", "F7"]


def test_decompose_identities(result):
    d = result["bonding"]
    assert np.isclose(d["contrib"].sum(), d["n_ts"])
    assert np.isclose(d["weight"].sum(), 1.0)
    assert np.isclose(d["forming"] + d["breaking"], d["n_ts"])


def test_antibonding_identity(result):
    a = result["anti"]
    assert np.isclose(a["excess"].sum(), a["a_excess"])


def test_antibonding_independent_of_n_ts(result):
    """excess vanishes when the TS lies on the straight R->P line, for any n."""
    R, P = result["BO_R"], result["BO_P"]
    for n in (0.1, 0.3, 0.5, 0.7, 0.9):
        T = R + n * (P - R)
        a = synchrots.antibonding(R, T, P)
        assert abs(a["a_excess"]) < 1e-12


def test_expected_classes(result):
    cls = result["anti"]["classes"]
    assert (0, 6) in cls["transient_antibonding"]     # O1...F7 only at the TS
    assert (1, 2) in cls["becomes_antibonding"]       # H2...C3 positive -> negative


def test_missing_section(tmp_path):
    p = tmp_path / "empty.log"
    p.write_text("nothing here\n")
    with pytest.raises(ValueError):
        synchrots.load_bond_orders(p)


# ---------------------------------------------------------------------------
# MinPop reports
# ---------------------------------------------------------------------------
MP = DATA / "minpop"
MP_FILES = [MP / f"sn2_{s}.out" for s in ("R", "TS", "P")]


@pytest.fixture(scope="module")
def mp_result():
    return synchrots.analyze_reaction(*MP_FILES)


def test_minpop_detect_and_labels(mp_result):
    assert mp_result["source"] == "minpop"
    assert mp_result["labels"] == ["O1", "H2", "C3", "H4", "H5", "H6", "F7"]


def test_minpop_total_matches_mbs():
    rep = synchrots.load_minpop(MP_FILES[1])
    assert rep["mbs"].shape == (7, 7)
    assert np.isclose(rep["mbs"].sum(), 28.0, atol=1e-4)
    assert np.isclose(rep["bo"][0, 2], 2 * rep["mbs"][0, 2])


def test_minpop_classes_sum_to_total():
    rep = synchrots.load_minpop(MP_FILES[1])
    tot = sum(rep["classes"].values())
    assert np.abs(tot - rep["bo"]).max() < 1e-5          # six-decimal print


def test_class_nts_additive(mp_result):
    """n_TS == sum_c n_TS,c up to the six-decimal print precision of the matrices."""
    c, d = mp_result["classes"], mp_result["bonding"]
    assert abs(sum(c["n_class"].values()) - d["n_ts"]) < 1e-4
    for k in c["classes"]:
        assert np.isclose(c["contrib"][k].sum(), c["n_class"][k])


def test_class_table_sums(mp_result):
    c = mp_result["classes"]
    df = synchrots.class_table(c, mp_result["labels"], min_abs=0.0)
    for k in c["classes"]:
        assert np.isclose(df[k].sum(), c["n_class"][k])


def test_class_split_exact_on_synthetic_matrices():
    """With exact class matrices the split is exact and reproduces bonding()."""
    rng = np.random.default_rng(0)
    n = 5
    def sym(): 
        a = rng.normal(size=(n, n)); a = a + a.T; np.fill_diagonal(a, 0); return a
    cls = {s: {k: sym() for k in ("sigma", "pi", "delta", "phi")} for s in ("R", "TS", "P")}
    tot = {s: sum(cls[s].values()) for s in cls}
    c = synchrots.bonding_by_class(tot["R"], tot["TS"], tot["P"], cls["R"], cls["TS"], cls["P"])
    d = synchrots.bonding(tot["R"], tot["TS"], tot["P"])
    assert np.isclose(sum(c["n_class"].values()), d["n_ts"])
    assert c["residual"] < 1e-12
    assert np.allclose(sum(c["contrib"].values()), d["contrib"])


def test_mixed_sources_rejected():
    with pytest.raises(ValueError):
        synchrots.analyze_reaction(FILES[0], MP_FILES[1], FILES[2])


# ---------------------------------------------------------------------------
# imbalance and the balance test
# ---------------------------------------------------------------------------
def test_imbalance_zero_when_bonds_are_in_step():
    R = np.array([[0, 1.0, 0.2], [1.0, 0, 0.5], [0.2, 0.5, 0]])
    P = np.array([[0, 0.2, 1.0], [0.2, 0, 0.1], [1.0, 0.1, 0]])
    T = R + 0.37 * (P - R)
    im = synchrots.imbalance(R, T, P)
    assert np.isclose(im["n_ts"], 0.37) and im["spread"] < 1e-12
    assert np.isclose(im["fb_imbalance"], 0.0)
    assert im["asynchronicity"] == im["fb_imbalance"]      # the name used before 0.16 still works


def test_hammond_bond_order_verdicts():
    R = np.array([[0, 1.0, 0.2], [1.0, 0, 0.5], [0.2, 0.5, 0]])
    P = np.array([[0, 0.2, 1.0], [0.2, 0, 0.1], [1.0, 0.1, 0]])
    T = R + 0.4 * (P - R)
    hb = synchrots.hammond_bond_order(synchrots.imbalance(R, T, P))
    assert hb["verdict"] == "balanced" and hb["range"] < 1e-12
    assert synchrots.balance_test is synchrots.hammond_bond_order
    # make the forming bond lag: progress 0.1 on it, 0.4 elsewhere
    T2 = T.copy(); T2[0, 2] = T2[2, 0] = R[0, 2] + 0.1 * (P[0, 2] - R[0, 2])
    hb2 = synchrots.hammond_bond_order(synchrots.imbalance(R, T2, P))
    assert hb2["verdict"] == "imbalanced" and hb2["half_range"] > 0.1
    assert hb2["violation"] == hb2["half_range"]


def test_minpop_imbalance_report(mp_result):
    assert mp_result["imbalance"] is not None and mp_result["hammond"] is not None
    txt = synchrots.imbalance_report(mp_result)
    assert "balance" in txt and "spread" in txt


VIN = DATA / "vinylidene"


def test_vinylidene_imbalanced():
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    h, im = res["hammond"], res["imbalance"]
    assert h["verdict"] == "imbalanced" and h["violation"] > 0.2
    assert im["fb_imbalance"] > 0.3            # H-bond breaking far ahead of forming
    assert h["early"] == "pi" and h["late"] == "breaking"
    text = synchrots.imbalance_report(res)
    # balance and Hammond are separate statements: imbalance alone never says "violated"
    assert "balance              : imbalanced" in text and "violated" not in text
    assert "Hammond-Leffler      : not tested here" in text


def test_class_analysis_matches_own_progress():
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    ca, cls = res["class_analysis"], res["classes"]
    for c in ca:
        assert np.isclose(ca[c]["bonding"]["n_ts"], cls["own_progress"][c])
        d = ca[c]["bonding"]
        assert np.isclose(d["forming"] + d["breaking"], d["n_ts"])
    assert ca["sigma"]["hammond"]["verdict"] == "imbalanced"


# ---------------------------------------------------------------------------
# other bond-order sources
# ---------------------------------------------------------------------------
WIBERG_TXT = """
     Wiberg bond index matrix in the NAO basis:

     Atom    1       2       3
     ---- ------  ------  ------
  1. C   3.9000  2.0500  0.9200
  2. C   2.0500  3.9100  0.0400
  3. H   0.9200  0.0400  0.9500

"""


def test_wiberg_parser():
    M, lab = synchrots.wiberg_from_gaussian(WIBERG_TXT)
    assert lab == ["C1", "C2", "H3"]
    assert np.isclose(M[0, 1], 2.05) and np.isclose(M[2, 0], 0.92) and M[0, 0] == 0


def _nbo_block(v12):
    return ("     Wiberg bond index matrix in the NAO basis:\n\n"
            "     Atom    1       2\n     ---- ------  ------\n"
            f"  1. C   0.0000  {v12:.4f}\n  2. C   {v12:.4f}  0.0000\n\n")


def _nbo_summary(q1, q2):
    return (" Summary of Natural Population Analysis:\n\n"
            "                                       Natural Population\n"
            "                Natural  -----------------------------------------------\n"
            "    Atom  No    Charge         Core      Valence    Rydberg      Total\n"
            " -----------------------------------------------------------------------\n"
            f"      C    1   {q1:8.5f}      1.99900     4.00000    0.00100     6.00000\n"
            f"      C    2   {q2:8.5f}      1.99900     4.00000    0.00100     6.00000\n"
            " =======================================================================\n")


NBO_START = "            N A T U R A L   A T O M I C   O R B I T A L   A N D\n"
NBO_ALPHA = " *******         Alpha spin orbitals         *******\n"
NBO_BETA = " *******         Beta  spin orbitals         *******\n"
NBO_OPEN = (NBO_START + _nbo_summary(-0.25, 0.25) + _nbo_block(1.5077)
            + NBO_ALPHA + _nbo_summary(0.10, 0.40) + _nbo_block(0.3771)
            + NBO_BETA + _nbo_summary(0.15, 0.35) + _nbo_block(0.3767))


def test_wiberg_parser_open_shell_takes_total_density():
    # open shell: total, alpha and beta matrices; the default is the total one
    M, lab = synchrots.wiberg_from_gaussian(NBO_OPEN)
    assert np.isclose(M[0, 1], 1.5077)
    M, _ = synchrots.wiberg_from_gaussian(NBO_OPEN, total=False)
    assert np.isclose(M[0, 1], 0.3767)                      # beta spin, as printed last
    M, _ = synchrots.wiberg_from_gaussian(NBO_OPEN, occurrence=1, total=False)
    assert np.isclose(M[0, 1], 0.3771)                      # alpha spin
    # two jobs in one file: the last job's total-density matrix
    two = NBO_OPEN + NBO_START + _nbo_block(1.9000) + NBO_ALPHA + _nbo_block(0.5) \
        + NBO_BETA + _nbo_block(0.4)
    M, _ = synchrots.wiberg_from_gaussian(two)
    assert np.isclose(M[0, 1], 1.9000)
    M, _ = synchrots.wiberg_from_gaussian(two, occurrence=0)
    assert np.isclose(M[0, 1], 1.5077)


def test_natural_charges_open_shell_take_total_density():
    from synchrots.report import _natural_charges
    q = _natural_charges(NBO_OPEN)
    assert np.allclose(q, [-0.25, 0.25])


def test_pauling_radii_cover_s_cl_br(tmp_path):
    f = tmp_path / "ch3br.xyz"
    f.write_text("5\nCH3Br\nC 0.0 0.0 0.0\nBr 0.0 0.0 1.934\nH 1.03 0.0 -0.33\n"
                 "H -0.51 0.89 -0.33\nH -0.51 -0.89 -0.33\n")
    M, lab = synchrots.pauling_from_xyz(str(f), bonds=[(0, 1), (0, 2), (0, 3), (0, 4)])
    assert lab[1] == "Br2"
    # D1 = 0.75 + 1.14; b is the mean of the double- and triple-bond anchors
    b = 0.5 * ((1.89 - 1.76) / np.log(2) + (1.89 - 1.70) / np.log(3))
    assert np.isclose(M[0, 1], np.exp((1.89 - 1.934) / b), atol=1e-6)
    for el in ("S", "Cl", "Br"):
        assert el in synchrots.pauling.RADII
    # an element without radii raises, so a calling script can skip the structure
    g = tmp_path / "sih4.xyz"
    g.write_text("2\nx\nSi 0 0 0\nH 0 0 1.48\n")
    with pytest.raises(ValueError, match="Si"):
        synchrots.pauling_from_xyz(str(g))


def test_reaxff_parser(tmp_path):
    f = tmp_path / "bonds.reaxff"
    f.write_text("# Timestep 0\n# id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q\n"
                 " 1 1 2 2 3 1 1.920 0.950 2.870 0.000 -0.1\n"
                 " 2 1 1 1 1 1.920 1.920 0.000 0.1\n"
                 " 3 2 1 1 1 0.950 0.950 0.000 0.0\n")
    M, types = synchrots.reaxff_from_lammps(f)
    assert np.isclose(M[0, 1], 1.92) and np.isclose(M[0, 2], 0.95) and M[1, 2] == 0
    assert list(types) == [1, 1, 2]


def test_load_matrix_csv_roundtrip(tmp_path):
    rng = np.random.default_rng(1)
    A = rng.normal(size=(4, 4)); A = A + A.T; np.fill_diagonal(A, 0)
    np.savetxt(tmp_path / "m.csv", A, delimiter=",")
    assert np.allclose(synchrots.load_matrix(tmp_path / "m.csv"), A)
    np.save(tmp_path / "m.npy", A)
    assert np.allclose(synchrots.load_matrix(tmp_path / "m.npy"), A)


def test_analyze_matrices_matches_analyze_reaction(mp_result):
    res = synchrots.analyze_matrices(mp_result["BO_R"], mp_result["BO_TS"], mp_result["BO_P"],
                                labels=mp_result["labels"])
    assert np.isclose(res["bonding"]["n_ts"], mp_result["bonding"]["n_ts"])
    assert res["hammond"]["verdict"] == mp_result["hammond"]["verdict"]


def test_pauling_from_xyz():
    try:
        R, T, P, lab = synchrots.load_three(VIN / "R.xyz", VIN / "TS.xyz", VIN / "P.xyz", kind="pauling")
    except ImportError:
        pytest.skip("pauling module not available")
    assert lab == ["C1", "C2", "H3", "H4"]
    res = synchrots.analyze_matrices(R, T, P, lab)
    assert 0 < res["bonding"]["n_ts"] < 1


# ---------------------------------------------------------------------------
# Leffler coefficient (Marcus), optional energy-based comparison
# ---------------------------------------------------------------------------
def test_marcus_roundtrip_vectorized():
    dE0 = 20.0
    dE = np.array([-30.0, 0.0, 10.0])
    dEa = dE0 + dE / 2 + dE ** 2 / (16 * dE0)
    r = synchrots.leffler_alpha(dE, dEa)
    assert np.allclose(r["dE0_kcal"], dE0)
    assert np.allclose(r["alpha"], 0.5 + dE / (8 * dE0))
    assert all(x == "normal" for x in r["region"])


def test_leffler_edge_cases():
    assert np.isnan(synchrots.leffler_alpha(-0.2, -0.1, unit="hartree")["alpha"])   # TS below R
    assert np.isclose(synchrots.leffler_alpha(0.0, 10.0)["alpha"], 0.5)              # thermoneutral


def test_compare_with_alpha_vinylidene():
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    a = synchrots.leffler_alpha(-77.2114881602136 + 77.1420226225458,
                           -77.1384206030545 + 77.1420226225458, unit="hartree")
    c = synchrots.compare_with_alpha(res, a["alpha"])
    assert 0.1 < a["alpha"] < 0.25 and c["verdict"] == "n_TS later than alpha"
    assert c["controlling"] == "pi"


# ---------------------------------------------------------------------------
# Energetics table (illustrative numbers)
# ---------------------------------------------------------------------------
T1X = DATA / "energetics" / "example_energetics_eV.csv"


def test_leffler_from_csv_forward_reverse():
    f = synchrots.leffler_from_csv(T1X, method="method A", direction="forward")
    r = synchrots.leffler_from_csv(T1X, method="method A", direction="reverse")
    assert len(f) == len(r) and f["flag"].eq("ok").all()
    m = f.merge(r, on="rxn", suffixes=("_f", "_r"))
    # same intrinsic barrier both ways, alpha_reverse = 1 - alpha_forward
    assert np.allclose(m["dE0_kcal_f"], m["dE0_kcal_r"])
    assert np.allclose(m["alpha_f"] + m["alpha_r"], 1.0)
    assert f["alpha"].between(0, 1).all()


def test_leffler_from_csv_flags_and_pivot():
    full = synchrots.leffler_from_csv(T1X, drop_flagged=False)
    kept = synchrots.leffler_from_csv(T1X)
    assert len(full) > len(kept) and (full["flag"] != "ok").sum() == len(full) - len(kept)
    piv = synchrots.alpha_pivot(kept)
    assert piv.shape[1] == 2 and piv.index.nunique() == kept["rxn"].nunique()


# ---------------------------------------------------------------------------
# HTML report
# ---------------------------------------------------------------------------
def _report_data(html):
    import json, re
    return json.loads(re.search(r"const D=(\{.*?\});\nconst \$", html, re.S).group(1))


def test_report_numbers_equal_the_analysis():
    files = [VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]
    res = synchrots.analyze_reaction(*files)
    html = synchrots.build_report(files, title="vinylidene")
    d = _report_data(html)
    s = d["summary"]
    assert abs(s["n_ts"] - res["bonding"]["n_ts"]) < 1e-12
    assert abs(s["fb_imbalance"] - res["imbalance"]["fb_imbalance"]) < 1e-12
    assert s["asynchronicity"] == s["fb_imbalance"]
    assert s["verdict"] == res["hammond"]["verdict"]
    tab = synchrots.bond_table(res["bonding"], res["labels"], min_weight=1e-2)
    assert [b["label"].replace("\u2013", "-") for b in d["bonds"]] == list(tab["bond"])
    assert np.allclose([b["contrib"] for b in d["bonds"]], tab["contrib"], atol=1e-4)
    assert np.allclose([b["weight"] for b in d["bonds"]], tab["weight"], atol=1e-4)
    # the path points go through the same formulas: R is 0, P is 1, TS is n_TS
    n = [f["n"] for f in d["frames"]]
    assert abs(n[0]) < 1e-12 and abs(n[-1] - 1) < 1e-12 and abs(n[1] - s["n_ts"]) < 1e-12
    assert d["interpolated"] and d["geom"] and d["has_cls"]
    assert "http://" not in html.replace("http://www.w3.org/2000/svg", "") and "https://" not in html


def test_report_longer_path_and_cli(tmp_path):
    from synchrots import report
    files = [str(VIN / f"pbe_{x}.out") for x in ("R", "R", "TS", "P", "P")]
    out = tmp_path / "r.html"
    report.main(files + ["--ts", "2", "--xyz"] + [str(VIN / f"{x}.xyz") for x in ("R", "R", "TS", "P", "P")]
                + ["-o", str(out)])
    d = _report_data(out.read_text(encoding="utf-8"))
    assert len(d["frames"]) == 5 and d["ts"] == 2 and not d["interpolated"]
    assert [f["name"] for f in d["frames"]] == ["R", "1", "TS", "3", "P"]
    with pytest.raises(ValueError):
        synchrots.build_report(files[:2])


def test_report_from_matrices_energies_and_units():
    reps = [synchrots.load_minpop(VIN / f"pbe_{x}.out") for x in ("R", "TS", "P")]
    lab = reps[0]["labels"]
    pts = [{"bo": r["bo"], "classes": r["classes"], "energy": e} for r, e in zip(reps, (-77.0, -76.99, -77.05))]
    html = synchrots.build_report_from_matrices(lab, pts, title="m", sigma_unit=0.7, pi_unit=0.4, note="a note")
    d = _report_data(html)
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    assert abs(d["summary"]["n_ts"] - res["bonding"]["n_ts"]) < 1e-12
    assert d["has_e"] and not d["geom"] and d["units"] == {"sigma": 0.7, "pi": 0.4} and d["note"] == "a note"
    assert np.allclose([f["E"] for f in d["frames"]], [0.0, 0.01 * 627.5095, -0.05 * 627.5095], atol=0.01)
    # the weights that the focus control filters on add up to at most 1
    assert 0.9 < sum(b["weight"] for b in d["bonds"]) <= 1.0 + 1e-9
    with pytest.raises(ValueError):
        synchrots.build_report_from_matrices(lab, pts, ts=0)


def test_report_three_ways_of_use(tmp_path):
    files = [VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]
    # (i) populations only: the SCF energy and the charges come from the files
    d = _report_data(synchrots.build_report(files))
    e = d["energy"]
    assert e["label"] == "SCF" and abs(e["barrier"] - 2.26) < 0.02 and abs(e["reaction"] + 43.59) < 0.02
    assert abs(e["alpha"] - 0.18) < 0.005 and e["controlling"] == "pi" and e["deviating"] == "breaking"
    # the reverse barrier is E_TS - E_P, not the forward one; one intrinsic barrier serves both directions
    assert abs(e["barrier_rev"] - (e["barrier"] - e["reaction"])) < 1e-9 and abs(e["barrier_rev"] - 45.85) < 0.03
    assert abs(e["dE0"] - 17.12) < 0.02 and abs(e["alpha"] + e["alpha_rev"] - 1) < 1e-12
    rev = synchrots.leffler_alpha(-e["reaction"], e["barrier_rev"])
    assert abs(rev["dE0_kcal"] - e["dE0"]) < 1e-2 and abs(rev["alpha"] - e["alpha_rev"]) < 1e-3   # inputs rounded to 0.01
    assert [x["label"] for x in e["sets"]] == ["SCF"]
    assert d["has_q"] and len(d["frames"][1]["q"]) == 4 and abs(sum(d["frames"][1]["q"])) < 1e-3
    # (ii) refined energies replace the SCF ones in the Leffler layer; the bond-order numbers do not move
    d2 = _report_data(synchrots.build_report(files, energies=[-76.7627446774612, -76.7377456179609, -76.8170439723672],
                                             energy_label="ROHF"))
    assert d2["energy"]["label"] == "ROHF" and abs(d2["energy"]["barrier"] - 15.69) < 0.02
    assert [x["label"] for x in d2["energy"]["sets"]] == ["ROHF", "SCF"] and d2["energy"]["sets"][1]["dE0"] == d["energy"]["dE0"]
    assert d2["summary"] == d["summary"] and d2["frames"][1]["E"] == d["frames"][1]["E"]
    assert d2["frames"][1]["E2"] == d2["energy"]["barrier"]
    # (iii) a pathway, with refined energies for R, TS and P only
    path = [files[0], files[0], files[1], files[2], files[2]]
    d3 = _report_data(synchrots.build_report(path, ts=2, energies=[-1.0, -0.99, -1.02], energy_label="X"))
    assert [f["E2"] is not None for f in d3["frames"]] == [True, False, True, False, True]
    assert abs(d3["summary"]["n_ts"] - d["summary"]["n_ts"]) < 1e-12
    with pytest.raises(ValueError):
        synchrots.build_report(path, ts=2, energies=[-1.0, -0.9])
    # no energies at all
    assert _report_data(synchrots.build_report(files, scf_energy=False))["energy"] is None
    # saved matrices (IAO or any other scheme) with charges supplied
    res = synchrots.analyze_reaction(*files)
    mats = []
    for k, key in enumerate(("BO_R", "BO_TS", "BO_P")):
        f = tmp_path / f"m{k}.npy"; np.save(f, res[key]); mats.append(f)
    d4 = _report_data(synchrots.build_report(mats, kind="matrix", charges=[[0, 0, 0, 0]] * 3))
    assert abs(d4["summary"]["n_ts"] - d["summary"]["n_ts"]) < 1e-9 and d4["has_q"] and not d4["has_cls"]


def test_report_reads_gaussian_and_nbo_blocks():
    from synchrots import report
    DATA_G = Path(__file__).resolve().parent.parent / "examples" / "data"
    p = report._load_point(DATA_G / "sn2_TS.log", 2.0)
    assert abs(p["energy"] + 214.123456789) < 1e-9 and len(p["charges"]) == 7 and abs(p["charges"][-1] + 0.99) < 1e-9
    nbo = """ Summary of Natural Population Analysis:
                                     Natural Population
             Natural    ---------------------------------------------
  Atom No    Charge        Core      Valence    Rydberg      Total
 --------------------------------------------------------------------
    C  1   -0.92174      1.99952     4.90862    0.01360     6.92174
    H  2    0.23044      0.00000     0.76794    0.00162     0.76956
 ====================================================================
"""
    assert np.allclose(report._natural_charges(nbo), [-0.92174, 0.23044])


def test_report_reverse_direction():
    files = [VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]
    s = _report_data(synchrots.build_report(files))["summary"]
    r = s["reverse"]
    assert abs(r["n_ts"] - (1 - s["n_ts"])) < 1e-12
    assert abs(r["n_forming_own"] - (1 - s["n_breaking_own"])) < 1e-12
    assert abs(r["n_breaking_own"] - (1 - s["n_forming_own"])) < 1e-12
    assert abs(r["fb_imbalance"] - s["fb_imbalance"]) < 1e-12
    assert abs(r["channels"]["sigma"] - (1 - s["channels"]["sigma"])) < 1e-12
    # the same numbers from the files given in the reverse order
    back = _report_data(synchrots.build_report(files[::-1]))["summary"]
    assert abs(back["n_ts"] - r["n_ts"]) < 1e-12 and back["verdict"] == r["verdict"]


def test_report_kinds_pauling_mayer_reaxff(tmp_path):
    from synchrots import report
    xyz = [VIN / "R.xyz", VIN / "TS.xyz", VIN / "P.xyz"]
    # Pauling: straight from the geometries, detected from the .xyz ending
    R, T, P, lab = synchrots.load_three(*xyz, kind="pauling")
    ref = synchrots.analyze_matrices(R, T, P, lab)
    for kind in ("auto", "pauling"):
        d = _report_data(synchrots.build_report(xyz, kind=kind))
        assert abs(d["summary"]["n_ts"] - ref["bonding"]["n_ts"]) < 1e-12
        assert d["geom"] and not d["has_cls"] and d["energy"] is None and "Pauling" in d["source"]
        assert [a["label"] for a in d["atoms"]] == lab
    # Mayer: the block is read by the package's own reader
    block = """ Atomic Valencies and Mayer Atomic Bond Orders:
               1          2          3
     1  C    3.900000   1.80%s00   0.950000
     2  C    1.80%s00   3.900000   0.050000
     3  H    0.950000   0.050000   0.990000
 SCF Done:  E(RHF) =  -76.%s00000000     A.U. after    9 cycles
"""
    files = []
    for k, (a, e) in enumerate((("00", "80"), ("40", "79"), ("90", "85"))):
        f = tmp_path / f"m{k}.log"; f.write_text(block % (a, a, e)); files.append(f)
    d = _report_data(synchrots.build_report(files, kind="mayer"))
    Ms = [synchrots.mayer_from_gaussian(str(f))[0] for f in files]
    assert abs(d["summary"]["n_ts"] - synchrots.analyze_matrices(*Ms)["bonding"]["n_ts"]) < 1e-12
    assert "Mayer" in d["source"] and abs(d["energy"]["barrier"] - 0.01 * 627.5095) < 0.01
    # ReaxFF: LAMMPS bonds files
    files = []
    for k, (b12, b13) in enumerate(((1.0, 0.0), (0.6, 0.5), (0.1, 0.9))):
        f = tmp_path / f"b{k}.reaxff"
        f.write_text("# Timestep 0\n# id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q\n"
                     f"1 1 2 2 3 0 {b12} {b13} 1.0 0.0 0.0\n2 1 1 1 0 {b12} 1.0 0.0 0.0\n3 2 1 1 0 {b13} 1.0 0.0 0.0\n")
        files.append(f)
    d = _report_data(synchrots.build_report(files, kind="reaxff"))
    Ms = [synchrots.reaxff_from_lammps(f)[0] for f in files]
    assert abs(d["summary"]["n_ts"] - synchrots.analyze_matrices(*Ms)["bonding"]["n_ts"]) < 1e-12
    assert "ReaxFF" in d["source"] and not d["geom"] and len(d["atoms"]) == 3
    assert set(report.KINDS) >= {"mayer", "pauling", "reaxff"}


def test_report_numbering_check_tracking_and_cuts(tmp_path):
    """A renumbered pair of atoms is reported; tracked bonds and animation cuts reach the page."""
    reps = [synchrots.load_minpop(VIN / f"pbe_{x}.out") for x in ("R", "TS", "P")]
    lab = reps[0]["labels"]
    xyz = [np.loadtxt(VIN / f"{x}.xyz", skiprows=2, usecols=(1, 2, 3)) for x in ("R", "TS", "P")]
    pts = [{"bo": r["bo"], "classes": r["classes"], "xyz": x} for r, x in zip(reps, xyz)]
    d = _report_data(synchrots.build_report_from_matrices(lab, pts, track=["C1-C2", (1, 4)], names=["a", "b", "c"]))
    assert d["warnings"] == [] and d["track"] == [[0, 1], [0, 3]] and [f["tag"] for f in d["frames"]] == ["a", "b", "c"]
    assert [f["cut"] for f in d["frames"]] == [False, False, False]
    # the product file numbers the two hydrogens the other way round
    q = [0, 1, 3, 2]
    bad = [dict(p) for p in pts]
    bad[2] = {"bo": np.asarray(pts[2]["bo"])[np.ix_(q, q)], "xyz": xyz[2][q],
              "classes": {c: np.asarray(m)[np.ix_(q, q)] for c, m in pts[2]["classes"].items()}}
    w = _report_data(synchrots.build_report_from_matrices(lab, bad))["warnings"]
    # acetylene is symmetric, so exchanging the carbons describes the same renumbering
    assert any(x.startswith("Atom numbering") and ("H3 and H4" in x or "C1 and C2" in x) and "TS and P" in x for x in w), w
    # a far-away structure is a discontinuity, and the view cuts there
    far = [dict(p) for p in pts]
    far[0] = dict(pts[0], xyz=xyz[0] + np.array([[0, 0, 0], [0, 0, 0], [6.0, 0, 0], [0, 0, 0]]))
    d = _report_data(synchrots.build_report_from_matrices(lab, far))
    assert any(x.startswith("Discontinuity") for x in d["warnings"]) and d["frames"][0]["cut"]
    with pytest.raises(ValueError):
        synchrots.build_report_from_matrices(lab, pts, track=["C1-X9"])
    # files whose elements are in a different order are refused
    f = tmp_path / "P_swapped.xyz"
    L = (VIN / "P.xyz").read_text().splitlines(); L[2], L[4] = L[4], L[2]; f.write_text("\n".join(L) + "\n")
    with pytest.raises(ValueError, match="same order"):
        synchrots.build_report([VIN / "R.xyz", VIN / "TS.xyz", f])


def test_export_formats(tmp_path):
    """The report exports to PDF, Markdown, XYZ, CSV and JSON with the same numbers."""
    files = [VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]
    out = synchrots.write_report(files, out=tmp_path / "vin.html", export="xyz,csv,json")
    d = synchrots.report_data(out)
    assert json_load(tmp_path / "vin.json")["summary"]["n_ts"] == d["summary"]["n_ts"]
    xyz = (tmp_path / "vin_path.xyz").read_text().splitlines()
    assert xyz[0] == "4" and "role=R" in xyz[1] and len(xyz) == 3 * 6 and "role=TS" in xyz[7]
    srow = (tmp_path / "vin_summary.csv").read_text().splitlines()
    assert ",fb_imbalance," in srow[0] and srow[0].endswith("verdict,reason,mpv_advancement,mpv_asynchronicity,mpv_bonds")
    assert ",imbalanced,channels," in srow[1] and srow[1].endswith(",3")
    assert d["summary"]["reason"] == "channels"       # vinylidene: the channels themselves disagree
    rows = (tmp_path / "vin_path.csv").read_text().splitlines()
    assert rows[0].startswith("point,name,role,n,") and abs(float(rows[2].split(",")[3]) - d["summary"]["n_ts"]) < 1e-5
    bo = (tmp_path / "vin_bond_orders.csv").read_text().splitlines()
    w = sum(float(r.split(",")[3]) for r in bo[1:])
    assert abs(w - 1.0) < 1e-3                       # the weights of all pairs add up to one
    assert (tmp_path / "vin_charges.csv").exists()
    with pytest.raises(ValueError, match="unknown format"):
        synchrots.export_report(d, tmp_path / "x", formats="docx")
    # the page carries its own print layout
    page = (tmp_path / "vin.html").read_text(encoding="utf-8")
    assert 'id="pbtn"' in page and "@media print" in page and "function printPrep" in page
    assert "function gifBuild" in page and "async function figSave" in page and 'value="300"' in page      # per-figure PNG/PDF/SVG
    from synchrots.export import find_browser
    if find_browser():                               # the pdf is the page itself, printed by a headless browser
        made = synchrots.export_report(out, tmp_path / "vin", formats="pdf", pdf_options="landscape")
        assert (tmp_path / "vin.pdf").read_bytes()[:5] == b"%PDF-" and len(made) == 1
    pytest.importorskip("matplotlib")
    synchrots.export_report(out, tmp_path / "vin", formats="md", html_name="vin.html")
    md = (tmp_path / "vin.md").read_text(encoding="utf-8")
    assert f"{d['summary']['n_ts']:.2f}" in md and "vin_files/bond_orders.png" in md
    assert (tmp_path / "vin_files" / "structures.png").stat().st_size > 5000


def json_load(p):
    import json
    return json.loads(p.read_text(encoding="utf-8"))


def test_every_element_has_a_symbol():
    from synchrots.gaussian import SYMBOL
    assert SYMBOL[3] == "Li" and SYMBOL[46] == "Pd" and SYMBOL[78] == "Pt" and len(SYMBOL) == 103


def test_old_spellings_still_work():
    assert synchrots.analyse_reaction is synchrots.analyze_reaction
    assert synchrots.analyse_matrices is synchrots.analyze_matrices


def test_report_defaults_to_pauling_without_bond_orders(tmp_path):
    """Outputs that hold a geometry but no bond orders give a Pauling report, with a note."""
    logs = []
    for x in ("R", "TS", "P"):
        text = (DATA / f"sn2_{x}.log").read_text()
        cut = text[:text.rfind("\n", 0, text.find("MBS Condensed to atoms"))] + "\n"
        f = tmp_path / f"sn2_{x}.log"
        f.write_text(cut)
        logs.append(f)
    d = _report_data(synchrots.build_report(logs, ts=1))
    assert d["source"].startswith("Pauling") and d["units"]["sigma"] == 1.0 and not d["has_q"]
    assert d["warnings"] and d["warnings"][0].startswith("Bond orders:")
    # one file with bond orders and two without: Pauling for all three, and the files are named
    d = _report_data(synchrots.build_report([DATA / "sn2_R.log", logs[1], logs[2]], ts=1))
    assert d["source"].startswith("Pauling") and "sn2_TS.log" in d["warnings"][0]
    # files with bond orders are untouched, and an explicit kind still fails loudly
    d = _report_data(synchrots.build_report([DATA / f"sn2_{x}.log" for x in ("R", "TS", "P")], ts=1))
    assert d["source"].startswith("Gaussian") and not any(w.startswith("Bond orders") for w in d["warnings"])
    with pytest.raises(ValueError, match="Wiberg"):
        synchrots.build_report(logs, ts=1, kind="nao")


def test_imbalance_between_bonds_when_channels_agree():
    """Channels at the same progress but bonds at different ones: imbalanced, and the report says why."""
    R, P = np.zeros((8, 8)), np.zeros((8, 8))
    T = np.zeros((8, 8))
    for (i, j), form, r in (((0, 1), True, 0.3), ((2, 3), True, 0.7), ((4, 5), False, 0.3), ((6, 7), False, 0.7)):
        a, b = (0.0, 1.0) if form else (1.0, 0.0)
        for M, v in ((R, a), (P, b), (T, a + r * (b - a))):
            M[i, j] = M[j, i] = v
    res = synchrots.analyze_matrices(R, T, P)
    hb = res["hammond"]
    assert hb["range"] < 1e-9 and abs(hb["spread"] - 0.2) < 1e-9 and hb["verdict"] == "imbalanced"
    assert hb["reason"] == "bonds" and hb["tol"] == 0.10
    # a looser tolerance makes it balanced, with no reason
    from synchrots.decompose import hammond_bond_order
    loose = hammond_bond_order(res["imbalance"], tol=0.25)
    assert loose["verdict"] == "balanced" and loose["reason"] is None
    text = synchrots.imbalance_report(res)
    assert "the channels agree" in text and "per-bond spread 0.20" in text and "channels span" not in text


def test_natural_charges_closed_shell_rohf_half_density():
    """Gaussian ROHF on a closed shell: NBO sees the alpha density only."""
    from synchrots.report import _natural_charges
    nbo = """ N A T U R A L   A T O M I C   O R B I T A L   A N D
 Computed number of electrons   15.00000000 does not match expected value of    30.

 Summary of Natural Population Analysis:

                                       Natural Population
                Natural  -----------------------------------------------
    Atom  No    Charge         Core      Valence    Rydberg      Total
 -----------------------------------------------------------------------
      F    1    4.35233      0.99995     3.64067    0.00704     4.64767
      C    2    3.14767      0.99834     1.83968    0.01432     2.85233
      F    3    4.35233      0.99995     3.64067    0.00704     4.64767
      C    4    3.14767      0.99834     1.83968    0.01432     2.85233
 =======================================================================
   * Total *   15.00000      3.99658    10.96071    0.04271    15.00000
"""
    q = _natural_charges(nbo)
    assert np.allclose(q, [-0.29534, 0.29534, -0.29534, 0.29534])
    assert abs(q.sum()) < 1e-6
    # the same table without the warning is read as printed
    plain = nbo.replace("does not match", "matches")
    assert np.allclose(_natural_charges(plain)[:2], [4.35233, 3.14767])


def test_wiberg_closed_shell_rohf_half_density_times_four():
    head = (" N A T U R A L   A T O M I C   O R B I T A L   A N D\n"
            " Computed number of electrons   15.00000000 does not match expected value of    30.\n\n")
    block = (" Wiberg bond index matrix in the NAO basis:\n\n"
             "     Atom    1       2       3       4\n"
             "     ---- ------  ------  ------  ------\n"
             "   1.  F  0.0000  0.0265  0.0015  0.2380\n"
             "   2.  C  0.0265  0.0000  0.2380  0.6984\n"
             "   3.  F  0.0015  0.2380  0.0000  0.0265\n"
             "   4.  C  0.2380  0.6984  0.0265  0.0000\n\n\n"
             " Wiberg bond index, Totals by atom:\n")
    M, lab = synchrots.wiberg_from_gaussian(head + block)
    assert lab == ["F1", "C2", "F3", "C4"]
    assert np.isclose(M[1, 3], 4 * 0.6984) and np.isclose(M[0, 3], 4 * 0.2380)
    M, _ = synchrots.wiberg_from_gaussian(head + block, occurrence=0, total=False)
    assert np.isclose(M[1, 3], 4 * 0.6984)
    # without the warning the matrix is returned as printed
    M, _ = synchrots.wiberg_from_gaussian(head.replace("does not match", "matches") + block)
    assert np.isclose(M[1, 3], 0.6984)


# ---------------------------------------------------------------------------
# 0.16: the 1989 measures, the identity test, the sigma pair, rebuilt reports
# ---------------------------------------------------------------------------
def test_mpv_measures_vinylidene_values():
    """Moyano, Pericas and Valenti (1989): plain average and absolute asynchronicity."""
    m = synchrots.mpv_measures([0.83, 0.51, 0.21])
    assert abs(m["advancement"] - 0.5167) < 1e-4 and abs(m["asynchronicity"] - 0.3032) < 1e-4
    assert m["n_bonds"] == 3
    assert synchrots.mpv_measures([0.4, 0.4, 0.4])["asynchronicity"] < 1e-12
    assert np.isnan(synchrots.mpv_measures([0.4])["asynchronicity"])


def _identity_triple(t_form, t_break):
    """A-B breaks while B-C forms; R and P hold the same bond orders."""
    R = np.zeros((3, 3)); P = np.zeros((3, 3)); T = np.zeros((3, 3))
    R[0, 1] = R[1, 0] = 1.0
    P[1, 2] = P[2, 1] = 1.0
    T[0, 1] = T[1, 0] = t_break
    T[1, 2] = T[2, 1] = t_form
    return R, T, P


def test_identity_check_flags_an_asymmetric_ts():
    ok = synchrots.identity_check(*_identity_triple(0.45, 0.45))
    assert ok["identity"] and ok["ok"] and ok["message"] is None
    assert abs(ok["n_ts"] - 0.5) < 1e-12 and abs(ok["sum"] - 1.0) < 1e-12
    bad = synchrots.identity_check(*_identity_triple(0.74, 0.41))     # 74% formed, 59% broken
    assert bad["identity"] and bad["ok"] is False
    assert "not symmetric" in bad["message"] and "1.33" in bad["message"]
    # not an identity reaction: no verdict
    R, T, P = _identity_triple(0.3, 0.6)
    P[1, 2] = P[2, 1] = 2.0
    assert synchrots.identity_check(R, T, P)["ok"] is None
    # the report carries the message as a warning
    pts = [{"bo": M} for M in _identity_triple(0.74, 0.41)]
    d = _report_data(synchrots.build_report_from_matrices(["Cl1", "C2", "Cl3"], pts))
    assert any("not symmetric" in w for w in d["warnings"])
    assert d["summary"]["identity"] == {"is": True, "ok": False, "sum": pytest.approx(1.33)}


def test_sigma_pair_and_path_length_in_the_report():
    files = sorted((DATA / "minpop").glob("*.out")) if (DATA / "minpop").is_dir() else []
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    im = res["imbalance"]
    assert set(im["class_form_own"]) == set(im["class_own"])
    # the sigma pair is the C-H shift: old bond more broken than the new one is formed
    assert im["class_break_own"]["sigma"] > im["class_form_own"]["sigma"] > 0
    d = _report_data(synchrots.build_report([VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]))
    S = d["summary"]
    assert abs(S["sigma_pair"]["breaking"] - im["class_break_own"]["sigma"]) < 1e-9
    # vinylidene forms pi bonding and breaks none: the pi pair has one side only, so no pi map is offered
    assert S["pi_pair"]["forming"] is not None and S["pi_pair"]["breaking"] is None
    assert d["frames"][1]["pf"] is not None and d["frames"][1]["pb"] is None
    assert abs(S["mpv"]["advancement"] - im["mpv"]["advancement"]) < 1e-9 and S["mpv"]["n_bonds"] == 3
    assert d["frames"][1]["s"] is None                 # three points: no path length
    # a longer path gets a path-length coordinate from 0 to 1
    lab = ["A1", "B2", "C3"]
    R, _, P = _identity_triple(0.5, 0.5)
    pts = []
    for k, x in enumerate((0.0, 0.1, 0.5, 0.9, 1.0)):
        xyz = np.array([[0.0, 0, 0], [1.0 + x, 0, 0], [3.0, 0, 0]])
        pts.append({"bo": R + x * (P - R), "xyz": xyz})
    d = _report_data(synchrots.build_report_from_matrices(lab, pts, ts=2))
    s = [f["s"] for f in d["frames"]]
    assert s[0] == 0.0 and abs(s[-1] - 1.0) < 1e-9 and all(b > a for a, b in zip(s, s[1:]))
    assert abs(s[1] - 0.1) < 1e-3 and abs(s[2] - 0.5) < 1e-3


def test_report_text_separates_balance_from_hammond():
    html = synchrots.build_report([VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"])
    page = html.split("const D =")[0] + html.split("</script>")[-1] if "const D =" in html else html
    assert "postulate is violated" not in html and "cannot describe this transition state" not in html
    assert "Hammond–Leffler test" in html and "Balanced transition state." in html
    assert "Moyano, Pericàs and Valentí (1989)" in html
    assert "forming–breaking imbalance" in html and ">asynchronicity" not in html


def test_rebuild_report_gives_the_same_numbers():
    files = [VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"]
    old = synchrots.build_report(files, title="vinylidene")
    new = synchrots.rebuild_report(old)
    a, b = _report_data(old)["summary"], _report_data(new)["summary"]
    for k in ("n_ts", "n_forming_own", "n_breaking_own", "fb_imbalance", "spread", "range"):
        assert abs(a[k] - b[k]) < 2e-4, k
    assert a["verdict"] == b["verdict"] and _report_data(new)["title"] == "vinylidene"
    assert _report_data(synchrots.rebuild_report(old, title="renamed"))["title"] == "renamed"


def test_spread_does_not_jump_when_a_small_change_rounds_to_zero():
    """A pair that moves at the TS and returns: its share of the spread is the same for dP tiny and dP = 0."""
    def spread(eps):
        R, T, P = np.zeros((4, 4)), np.zeros((4, 4)), np.zeros((4, 4))
        for (i, j), a, t, b in (((0, 1), 0.0, 0.4, 1.0), ((2, 3), 1.0, 0.6, 0.0), ((0, 2), 0.1, 0.3, 0.1 + eps)):
            for M, v in ((R, a), (T, t), (P, b)):
                M[i, j] = M[j, i] = v
        return synchrots.imbalance(R, T, P)["spread"]
    assert abs(spread(1e-6) - spread(0.0)) < 1e-5 and spread(0.0) > 0.1
    # rounding the matrices, as a stored report does, leaves the spread where it was
    res = synchrots.analyze_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    full = res["imbalance"]["spread"]
    old = synchrots.build_report([VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out"])
    assert abs(_report_data(synchrots.rebuild_report(old))["summary"]["spread"] - full) < 1e-4


def test_identity_needs_the_same_species_not_only_the_same_bond_orders():
    """CH3 + C2H6 -> CH4 + C2H5 holds nearly the same sorted bond orders on both sides and is not an identity reaction."""
    el = ["C", "H", "H", "H", "H", "C", "H", "H", "C", "H", "H", "H"]      # C1 H2-4 | H5 | C6 H7-8 | C9 H10-12
    def mat(pairs):
        M = np.zeros((12, 12))
        for i, j in pairs:
            M[i, j] = M[j, i] = 0.98
        return M
    common = [(0, 1), (0, 2), (0, 3), (5, 6), (5, 7), (5, 8), (8, 9), (8, 10), (8, 11)]
    R, P = mat(common + [(4, 5)]), mat(common + [(4, 0)])
    T = 0.5 * (R + P); T[4, 5] = T[5, 4] = 0.7; T[4, 0] = T[0, 4] = 0.2
    assert not synchrots.same_species(R, P, elements=el)
    assert synchrots.identity_check(R, T, P, elements=el)["identity"] is False
    # Cl- + CH3Cl -> ClCH3 + Cl-: an identity reaction; Cl- + CH3Br is not, though the graphs match without elements
    def sn2(x, y):
        el = [x, "C", "H", "H", "H", y]
        R = np.zeros((6, 6)); P = np.zeros((6, 6))
        for M, a in ((R, 5), (P, 0)):
            for i, j in ((1, 2), (1, 3), (1, 4), (1, a)):
                M[i, j] = M[j, i] = 0.95
        return R, P, el
    R, P, el = sn2("Cl", "Cl"); assert synchrots.same_species(R, P, elements=el)
    R, P, el = sn2("Cl", "Br"); assert not synchrots.same_species(R, P, elements=el)


def test_progress_outside_zero_to_one_is_named_not_hidden():
    """A breaking bond that turns more antibonding on the way than in the product gives a progress above 1."""
    from synchrots.report import build_report_from_matrices
    from synchrots.export import report_data, _outside_line
    def mat(ab, bc):
        M = np.zeros((3, 3)); M[0, 1] = M[1, 0] = ab; M[1, 2] = M[2, 1] = bc
        return M
    pts = [{"bo": mat(0.80, 0.00), "name": "R"}, {"bo": mat(-0.10, 0.30), "name": "TS"}, {"bo": mat(-0.02, 0.80), "name": "P"}]
    html = build_report_from_matrices(["H1", "C2", "C3"], pts)
    d = report_data(html)
    assert d["frames"][1]["nb"] > 1.05                     # not clipped
    assert 0.0 < d["summary"]["n_ts"] < 1.0
    assert "past the product value" in html and "OUT=" in html
    line = _outside_line(d)
    assert "breaking bonds reach" in line and "transition state" in line
    assert _outside_line(report_data(build_report_from_matrices(
        ["H1", "C2", "C3"], [pts[0], {"bo": mat(0.4, 0.4), "name": "TS"}, pts[2]]))) == ""
