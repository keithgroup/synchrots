"""Tests for BOnts. Run with: python -m pytest tests/ -q"""

from pathlib import Path

import numpy as np
import pytest

import BOnts

DATA = Path(__file__).resolve().parents[1] / "examples" / "data"
FILES = [DATA / f"sn2_{s}.log" for s in ("R", "TS", "P")]


@pytest.fixture(scope="module")
def result():
    return BOnts.analyse_reaction(*FILES)


def test_parse_shape_and_electrons():
    mbs = BOnts.parse_mbs_condensed(BOnts.read_output(FILES[1]))
    assert mbs.shape == (7, 7)
    assert np.allclose(mbs, mbs.T)
    assert np.isclose(mbs.sum(), 28.0, atol=1e-4)


def test_bond_orders_diagonal_zero():
    mbs = BOnts.parse_mbs_condensed(BOnts.read_output(FILES[1]))
    bo = BOnts.mbs_bond_orders(mbs)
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
        a = BOnts.antibonding(R, T, P)
        assert abs(a["a_excess"]) < 1e-12


def test_expected_classes(result):
    cls = result["anti"]["classes"]
    assert (0, 6) in cls["transient_antibonding"]     # O1...F7 only at the TS
    assert (1, 2) in cls["becomes_antibonding"]       # H2...C3 positive -> negative


def test_missing_section(tmp_path):
    p = tmp_path / "empty.log"
    p.write_text("nothing here\n")
    with pytest.raises(ValueError):
        BOnts.load_bond_orders(p)


# ---------------------------------------------------------------------------
# MinPop reports
# ---------------------------------------------------------------------------
MP = DATA / "minpop"
MP_FILES = [MP / f"sn2_{s}.out" for s in ("R", "TS", "P")]


@pytest.fixture(scope="module")
def mp_result():
    return BOnts.analyse_reaction(*MP_FILES)


def test_minpop_detect_and_labels(mp_result):
    assert mp_result["source"] == "minpop"
    assert mp_result["labels"] == ["O1", "H2", "C3", "H4", "H5", "H6", "F7"]


def test_minpop_total_matches_mbs():
    rep = BOnts.load_minpop(MP_FILES[1])
    assert rep["mbs"].shape == (7, 7)
    assert np.isclose(rep["mbs"].sum(), 28.0, atol=1e-4)
    assert np.isclose(rep["bo"][0, 2], 2 * rep["mbs"][0, 2])


def test_minpop_classes_sum_to_total():
    rep = BOnts.load_minpop(MP_FILES[1])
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
    df = BOnts.class_table(c, mp_result["labels"], min_abs=0.0)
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
    c = BOnts.bonding_by_class(tot["R"], tot["TS"], tot["P"], cls["R"], cls["TS"], cls["P"])
    d = BOnts.bonding(tot["R"], tot["TS"], tot["P"])
    assert np.isclose(sum(c["n_class"].values()), d["n_ts"])
    assert c["residual"] < 1e-12
    assert np.allclose(sum(c["contrib"].values()), d["contrib"])


def test_mixed_sources_rejected():
    with pytest.raises(ValueError):
        BOnts.analyse_reaction(FILES[0], MP_FILES[1], FILES[2])


# ---------------------------------------------------------------------------
# imbalance and Hammond
# ---------------------------------------------------------------------------
def test_imbalance_zero_for_synchronous():
    R = np.array([[0, 1.0, 0.2], [1.0, 0, 0.5], [0.2, 0.5, 0]])
    P = np.array([[0, 0.2, 1.0], [0.2, 0, 0.1], [1.0, 0.1, 0]])
    T = R + 0.37 * (P - R)
    im = BOnts.imbalance(R, T, P)
    assert np.isclose(im["n_ts"], 0.37) and im["spread"] < 1e-12
    assert np.isclose(im["asynchronicity"], 0.0)


def test_hammond_bond_order_verdicts():
    R = np.array([[0, 1.0, 0.2], [1.0, 0, 0.5], [0.2, 0.5, 0]])
    P = np.array([[0, 0.2, 1.0], [0.2, 0, 0.1], [1.0, 0.1, 0]])
    T = R + 0.4 * (P - R)
    hb = BOnts.hammond_bond_order(BOnts.imbalance(R, T, P))
    assert hb["verdict"] == "synchronous" and hb["range"] < 1e-12
    # make the forming bond lag: progress 0.1 on it, 0.4 elsewhere
    T2 = T.copy(); T2[0, 2] = T2[2, 0] = R[0, 2] + 0.1 * (P[0, 2] - R[0, 2])
    hb2 = BOnts.hammond_bond_order(BOnts.imbalance(R, T2, P))
    assert hb2["verdict"] == "imbalanced" and hb2["violation"] > 0.1


def test_minpop_imbalance_report(mp_result):
    assert mp_result["imbalance"] is not None and mp_result["hammond"] is not None
    txt = BOnts.imbalance_report(mp_result)
    assert "Hammond" in txt and "spread" in txt


VIN = DATA / "vinylidene"


def test_vinylidene_imbalanced():
    res = BOnts.analyse_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    h, im = res["hammond"], res["imbalance"]
    assert h["verdict"] == "imbalanced" and h["violation"] > 0.2
    assert im["asynchronicity"] > 0.3          # H-bond breaking far ahead of forming
    assert h["early"] == "pi" and h["late"] == "breaking"
    assert "No single TS position" in BOnts.imbalance_report(res)


def test_class_analysis_matches_own_progress():
    res = BOnts.analyse_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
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
    M, lab = BOnts.wiberg_from_gaussian(WIBERG_TXT)
    assert lab == ["C1", "C2", "H3"]
    assert np.isclose(M[0, 1], 2.05) and np.isclose(M[2, 0], 0.92) and M[0, 0] == 0


def test_reaxff_parser(tmp_path):
    f = tmp_path / "bonds.reaxff"
    f.write_text("# Timestep 0\n# id type nb id_1...id_nb mol bo_1...bo_nb abo nlp q\n"
                 " 1 1 2 2 3 1 1.920 0.950 2.870 0.000 -0.1\n"
                 " 2 1 1 1 1 1.920 1.920 0.000 0.1\n"
                 " 3 2 1 1 1 0.950 0.950 0.000 0.0\n")
    M, types = BOnts.reaxff_from_lammps(f)
    assert np.isclose(M[0, 1], 1.92) and np.isclose(M[0, 2], 0.95) and M[1, 2] == 0
    assert list(types) == [1, 1, 2]


def test_load_matrix_csv_roundtrip(tmp_path):
    rng = np.random.default_rng(1)
    A = rng.normal(size=(4, 4)); A = A + A.T; np.fill_diagonal(A, 0)
    np.savetxt(tmp_path / "m.csv", A, delimiter=",")
    assert np.allclose(BOnts.load_matrix(tmp_path / "m.csv"), A)
    np.save(tmp_path / "m.npy", A)
    assert np.allclose(BOnts.load_matrix(tmp_path / "m.npy"), A)


def test_analyse_matrices_matches_analyse_reaction(mp_result):
    res = BOnts.analyse_matrices(mp_result["BO_R"], mp_result["BO_TS"], mp_result["BO_P"],
                                labels=mp_result["labels"])
    assert np.isclose(res["bonding"]["n_ts"], mp_result["bonding"]["n_ts"])
    assert res["hammond"]["verdict"] == mp_result["hammond"]["verdict"]


def test_pauling_from_xyz():
    try:
        R, T, P, lab = BOnts.load_three(VIN / "R.xyz", VIN / "TS.xyz", VIN / "P.xyz", kind="pauling")
    except ImportError:
        pytest.skip("scripts/pauling_bo.py not available")
    assert lab == ["C1", "C2", "H3", "H4"]
    res = BOnts.analyse_matrices(R, T, P, lab)
    assert 0 < res["bonding"]["n_ts"] < 1


# ---------------------------------------------------------------------------
# Leffler coefficient (Marcus), optional energy-based comparison
# ---------------------------------------------------------------------------
def test_marcus_roundtrip_vectorised():
    dE0 = 20.0
    dE = np.array([-30.0, 0.0, 10.0])
    dEa = dE0 + dE / 2 + dE ** 2 / (16 * dE0)
    r = BOnts.leffler_alpha(dE, dEa)
    assert np.allclose(r["dE0_kcal"], dE0)
    assert np.allclose(r["alpha"], 0.5 + dE / (8 * dE0))
    assert all(x == "normal" for x in r["region"])


def test_leffler_edge_cases():
    assert np.isnan(BOnts.leffler_alpha(-0.2, -0.1, unit="hartree")["alpha"])   # TS below R
    assert np.isclose(BOnts.leffler_alpha(0.0, 10.0)["alpha"], 0.5)              # thermoneutral


def test_compare_with_alpha_vinylidene():
    res = BOnts.analyse_reaction(VIN / "pbe_R.out", VIN / "pbe_TS.out", VIN / "pbe_P.out")
    a = BOnts.leffler_alpha(-77.2114881602136 + 77.1420226225458,
                           -77.1384206030545 + 77.1420226225458, unit="hartree")
    c = BOnts.compare_with_alpha(res, a["alpha"])
    assert 0.1 < a["alpha"] < 0.25 and c["verdict"] == "n_TS later than alpha"
    assert c["controlling"] == "pi"


# ---------------------------------------------------------------------------
# Transition1x energetics table
# ---------------------------------------------------------------------------
T1X = DATA / "transition1x" / "reaction_energetics_eV.csv"


def test_leffler_from_csv_forward_reverse():
    f = BOnts.leffler_from_csv(T1X, method="G4", direction="forward")
    r = BOnts.leffler_from_csv(T1X, method="G4", direction="reverse")
    assert len(f) == len(r) and f["flag"].eq("ok").all()
    m = f.merge(r, on="rxn", suffixes=("_f", "_r"))
    # same intrinsic barrier both ways, alpha_reverse = 1 - alpha_forward
    assert np.allclose(m["dE0_kcal_f"], m["dE0_kcal_r"])
    assert np.allclose(m["alpha_f"] + m["alpha_r"], 1.0)
    assert f["alpha"].between(0, 1).all()


def test_leffler_from_csv_flags_and_pivot():
    full = BOnts.leffler_from_csv(T1X, drop_flagged=False)
    kept = BOnts.leffler_from_csv(T1X)
    assert len(full) > len(kept) and (full["flag"] != "ok").sum() == len(full) - len(kept)
    piv = BOnts.alpha_pivot(kept)
    assert piv.shape[1] == 23 and piv.index.nunique() == kept["rxn"].nunique()
