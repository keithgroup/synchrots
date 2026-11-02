# BOnts

**Transition-state analysis from bond orders.** BOnts reads minimal-basis (MBS) bond-order matrices for a reactant, a transition state and a product, from Gaussian output or from [MinPop](https://github.com/BLZ11/minpop) reports, and tells you how far the transition state has progressed (n_TS), which bonds carry that progress, whether the bonding changes are synchronous or imbalanced, whether antibonding builds up, and, from MinPop's σ/π/δ/φ-resolved matrices, how each symmetry class of bonding behaves. No energies are used anywhere.

---

## Contents

1. [What BOnts does](#1-what-BOnts-does) (for everyone)
2. [Install](#2-install)
3. [Quick start](#3-quick-start)
4. [Reading the output](#4-reading-the-output) (for everyone)
5. [Concepts and definitions](#5-concepts-and-definitions) (for specialists)
6. [When is Hammond's postulate flagged?](#6-when-is-hammonds-postulate-flagged)
6b. [Optional: the Leffler coefficient from Marcus theory](#6b-optional-the-leffler-coefficient-from-marcus-theory)
7. [Input files](#7-input-files)
8. [API reference](#8-api-reference) (for developers)
9. [Layout, tests, extending](#9-layout-tests-extending)

---

## 1. What BOnts does

A bond-order matrix B gives one number per atom pair: how much electron density the two atoms share. Comparing B at the reactant (R), the transition state (TS) and the product (P) answers questions a geometry cannot:

| Question | BOnts quantity |
|---|---|
| How far along is the transition state? | n_TS, the projection of the TS change B_TS − B_R on the product change B_P − B_R; 0 reactant-like, 1 product-like |
| Which bonds carry the progress? | per-bond contributions that sum to n_TS, with forming and breaking separated |
| Do all bonds progress together? | imbalance: per-bond spread, forming versus breaking progress (asynchronicity), leading and lagging bonds |
| Is the transition state a single point along R → P? | the bond-order Hammond test: synchronous or imbalanced, with a lower bound on how far the postulate must be broken |
| Does the answer depend on the bond-order definition? | the same analysis on Pauling, Wiberg, Mayer, ReaxFF or any saved matrix (`analyse_matrices`) |
| Is the σ or the π system doing the work? | n_TS,σ + n_TS,π + n_TS,δ + n_TS,φ = n_TS from MinPop `-symmetry` reports, and each class analysed as a reaction of its own |
| Does antibonding build up at the TS? | the antibonding channel: excess antibonding relative to the straight R → P line, per bond, with a classification of each pair |

Everything is computed from the three matrices. Energies are not read and not needed.

---

## 2. Install

```bash
git clone <repository>
cd Bonts
pip install -e .          # numpy, pandas
pip install pytest        # optional, for the tests
```

To make MinPop reports, install MinPop separately: `github.com/BLZ11/minpop`.

---

## 3. Quick start

Three MinPop reports with the same atom order, made with `-symmetry`:

```python
import BOnts

res = BOnts.analyse_reaction("R.out", "TS.out", "P.out")   # Gaussian or MinPop, auto-detected
BOnts.summary(res)                                           # scalars, imbalance, Hammond, per-class blocks

print(BOnts.bond_table(res["bonding"], res["labels"]))       # which bonds carry n_TS
print(BOnts.class_table(res["classes"], res["labels"]))      # the sigma/pi/delta/phi split per bond
print(BOnts.antibonding_table(res["anti"], res["BO_R"], res["BO_TS"], res["BO_P"], res["labels"]))
```

Gaussian logs (`Pop=(Full) IOp(6/27=122)`) work the same way, without the symmetry parts.

---

## 4. Reading the output

`summary(res)` for vinylidene → acetylene (PBE/6-31G*, STO-3G projection, `examples/data/vinylidene/`):

```
n_TS             : 0.5153
  forming        : 0.2436  (weight 0.666)
  breaking       : 0.2717  (weight 0.334)
n_TS by symmetry : sigma: +0.4663  pi: +0.0490  delta: +0.0000  phi: +0.0000
  (sum 0.5153; own-channel progress sigma: 0.606  pi: 0.302)
a_excess         : -0.0044
--- imbalance / Hammond (bond orders only) -----------------------
n_TS                 : 0.52
per-bond spread      : 0.25   (0 = every bond at the same progress)
channel progress     : forming 0.37  breaking 0.81  sigma 0.61  pi 0.30
asynchronicity       : +0.45   (breaking minus forming)
leading bond         : C1-H4 at 0.81 (weight 0.33);  lagging bond: C1-C2 at 0.17 (weight 0.26)
Hammond              : imbalanced; channels span 0.51 (pi 0.30 to breaking 0.81). No single TS
                       position exists; the postulate is violated by at least 0.26 for every
                       channel but at most one. n_TS = 0.52 is their weighted mean, not a
                       Hammond position.
--- sigma channel as its own reaction ---
n_TS,sigma (own) : 0.6055   forming 0.2552 (weight 0.570)   breaking 0.3504 (weight 0.430)
asynchronicity    : +0.366   spread 0.216   Hammond imbalanced (channels span 0.37)
--- pi channel as its own reaction ---
n_TS,pi (own)    : 0.3018   forming 0.3018 (weight 1.000)   breaking 0.0000
asynchronicity    : n/a (one set only)   spread 0.000   Hammond synchronous
```

How to read it, line by line:

- **n_TS 0.52**: on the single number, a halfway transition state.
- **forming / breaking**: of that 0.52, 0.24 comes from bonds that form and 0.27 from bonds that break; the forming set carries two thirds of the total product change (weight 0.67).
- **n_TS by symmetry**: 0.47 of the progress is σ, 0.05 is π, and these add to n_TS exactly. The π share is small because the C≡C π bond has barely started.
- **own-channel progress**: the σ system is 61 % of the way to its own product, the π system 30 %. These do not add; they are paces, not shares.
- **per-bond spread 0.25**: the bonds are far from progressing together (0 would mean all at the same fraction).
- **channel progress / asynchronicity +0.45**: the breaking bonds are 81 % done, the forming ones 37 %. Breaking runs far ahead of forming: a dissociative transition state.
- **leading / lagging**: C1–H4 (the old C–H bond) is 81 % broken; C1–C2 is 17 % of the way from double to triple.
- **Hammond: imbalanced**: the channels disagree by 0.51, so no single transition-state position exists. Whatever coordinate the energy follows, the others are off by at least 0.26. See §6.
- **σ channel as its own reaction**: inside the σ system alone the same imbalance appears (the C–H shift is far ahead of the C–C σ change). The π channel has one bond and is trivially synchronous at 30 %.
- **a_excess −0.004**: no antibonding build-up at the TS beyond the straight R → P reference.

The tables add the per-bond detail: `bond_table` (dP, dT, ratio = progress of that bond, weight, contribution, forming/breaking), `class_table` (σ/π/δ/φ contribution per bond), `antibonding_table` (antibonding magnitudes at R, TS, P and the pattern class of each pair).

---

## 5. Concepts and definitions

All matrices have zero diagonal. B_R, B_TS, B_P are bond-order matrices (MBS condensed off-diagonal elements × 2 by default). dT = B_TS − B_R, dP = B_P − B_R.

**Progress, n_TS.**
n_TS = Σ_ij dT_ij dP_ij / Σ_ij dP_ij². The projection of the TS change on the reaction direction. 0 means B_TS = B_R, 1 means B_TS = B_P. Per-bond contribution c_ij = dT_ij dP_ij / Σ dP²; the contributions sum to n_TS. Weight w_ij = dP_ij² / Σ dP²; the weights sum to 1. Ratio r_ij = dT_ij / dP_ij is the progress of that one bond, and n_TS = Σ w_ij r_ij is the weighted mean of the ratios.

**Forming and breaking.**
Pairs with dP > 0 are forming (bond order increases, including bond-order increases of existing bonds such as C=C → C≡C), pairs with dP < 0 breaking. `forming` and `breaking` in the bonding channel are the sums of the contributions over each set and add to n_TS. The own progress of each set, n_forming = Σ_{dP>0} dT dP / Σ_{dP>0} dP² and likewise n_breaking, is the weighted mean of the ratios inside the set. n_TS = w_f n_forming + w_b n_breaking with w the weight shares.

**Asynchronicity** = n_breaking − n_forming. Positive: the bonds being broken are further along than the bonds being formed (dissociative TS). Negative: associative. Zero: both sets at the same fraction. Undefined when one set is empty.

**Imbalance (spread).**
spread = √(Σ w_ij (r_ij − n_TS)²), the weighted standard deviation of the per-bond progress ratios. Zero when every bond is at the same fraction of its change (synchronous), large when some bonds are nearly done and others barely started. `leading` and `lagging` are the significant bonds (weight ≥ 1 %) with the largest and smallest ratios.

**Symmetry split.** MinPop resolves B = B_σ + B_π + B_δ + B_φ at every geometry (σ: |m| = 0, π: 1, δ: 2, φ: 3 in the local diatomic frame; φ requires f functions on both atoms). Because dT = Σ_c dT_c, the additive split is exact:
n_TS,c = Σ dT_c,ij dP_ij / Σ dP_ij², n_TS = n_TS,σ + n_TS,π + n_TS,δ + n_TS,φ.
Every class is projected on the same direction dP, which is what makes the parts add. A negative class means its bonding moves against the overall direction at the TS.

**Own progress of a class.** n_c,own = Σ dT_c dP_c / Σ dP_c², the class projected on its own product change. Not additive. It is the pace of that class; the additive part is its share. `analyse_by_class` runs the entire analysis (bonding, antibonding, imbalance, Hammond) on each class's matrices, so the class also gets its own forming/breaking split, asynchronicity and leading/lagging bonds; its n_TS there equals n_c,own.

**Antibonding channel.** Negative bond orders are antibonding. m_X = max(−B_X, 0) at each state; the reference is the straight line B_R + n_TS dP. a_excess = Σ (m_TS − m_lin) / Σ |dP| measures antibonding at the TS beyond what the linear path gives; it vanishes identically when the TS lies on the line. Every pair is classified: becomes_antibonding, loses_antibonding, persistent_antibonding, transient_antibonding (near zero at R and P, antibonding at the TS, negligible weight), transient_any.

**Bond orders from MBS matrices.** The MBS condensed-to-atoms matrix holds shared electron populations; its off-diagonal elements × 2 are the bond orders used here (`factor=2.0`, Gaussian MinPop convention). The diagonal (gross atomic populations) is dropped.

---

## 6. When is Hammond's postulate flagged?

Hammond's postulate, stated in bond orders, says the transition state has one position along the reactant-to-product coordinate: every bonding change should have progressed by the same fraction, and that fraction is n_TS. BOnts tests this without energies.

**The test.** `imbalance()` measures the own progress of several channels: the forming set, the breaking set, and each symmetry class when MinPop class matrices are present. `hammond_bond_order()` takes their range (largest minus smallest) and the per-bond spread.

- **Range ≤ tol and spread ≤ tol** (default tol = 0.10): verdict **synchronous**. The channels agree, n_TS is a single transition-state position, and the postulate can hold. The test cannot confirm that it does hold, because that would need the energies; it says nothing contradicts it.
- **Otherwise**: verdict **imbalanced**. The channels sit at different positions, so no single transition-state position exists. The postulate can be satisfied by at most one channel (the one the energy happens to follow), and every other channel is off by at least range / 2. That lower bound is reported as `violation`. The early and late channels are named.

**What the flag means and does not mean.** An imbalanced verdict is a statement about the bond orders alone: the reaction coordinate is not one coordinate but several, moving at different rates (Bernasconi's principle of nonperfect synchronization). It does not identify which channel controls the energy, and it does not claim that the energetic Hammond relation (early TS for exothermic, late for endothermic) fails for that channel. It says that if someone computes a position from the energetics, that position can agree with at most one of the channels, and n_TS, being their weighted mean, is not itself a position.

**Vinylidene as the worked case.** The channels span 0.51 (π 0.30, forming 0.37, σ 0.61, breaking 0.81). The migrating hydrogen is 81 % detached from one carbon and 37 % attached to the other, while the C–C π bond that becomes the triple bond is 30 % formed. Whichever of these the energy tracks, the others are at least 0.26 away. n_TS = 0.52 averages them and reads "halfway", which describes none of the coordinates. Both ROHF and PBE references give the same verdict with the same numbers to 0.02.

**Choosing tol.** 0.10 is a reasonable default: MinPop bond orders are reproducible to about 0.01 across references and basis sets, and bond-order progress ratios of two bonds in a synchronous reaction (an SN2 at carbon, for instance) typically agree to a few hundredths. Lower it for very clean systems, raise it for noisy ones; the `range` and `spread` values are reported so the verdict can be re-read at any threshold.

---

## 6b. Optional: the Leffler coefficient from Marcus theory

Everything above uses bond orders only. When reaction energies and barriers are available (for example DLPNO-CCSD(T) single points on Transition1x), `BOnts.leffler` gives the energy-based transition-state position, which is the one quantity the bond-order flag cannot provide: which channel the energy follows.

Marcus relates the barrier to the reaction energy through an intrinsic barrier ΔE‡₀ (the barrier the reaction would have if it were thermoneutral):

```
ΔE‡ = ΔE‡₀ + ΔE/2 + ΔE² / (16 ΔE‡₀)                              (1)
```

With ΔE = E_P − E_R and ΔE‡ = E_TS − E_R known, (1) is a quadratic in ΔE‡₀:

```
ΔE‡₀ = [ (ΔE‡ − ΔE/2) ± √((ΔE‡ − ΔE/2)² − ΔE²/4) ] / 2            (2)
```

The physical root is the one in the normal region, |ΔE| ≤ 4 ΔE‡₀. The Leffler coefficient is the slope of the barrier with respect to the reaction energy at fixed intrinsic barrier, which is also the position of the crossing of the two Marcus parabolas:

```
α = ∂ΔE‡ / ∂ΔE = 1/2 + ΔE / (8 ΔE‡₀)                             (3)
```

α = 0.5 for a thermoneutral reaction, < 0.5 for exothermic (early transition state), > 0.5 for endothermic (late). This is Hammond's postulate as a number. Outside the normal region (the Marcus inverted region) α leaves [0, 1] and the single-reaction estimate should not be used.

```python
a = BOnts.leffler_alpha(dE, dE_act, unit="hartree")          # scalars or arrays; 'kcal', 'ev', 'kj' too
a["alpha"], a["dE0_kcal"], a["region"]

df = BOnts.alpha_table(dE_array, dE_act_array, ids=reaction_ids, unit="hartree")   # a dataset at once

res = BOnts.analyse_reaction("R.out", "TS.out", "P.out")
BOnts.compare_with_alpha(res, a["alpha"])    # n_TS vs alpha; which channel the energy follows
```

**Transition1x energetics table.** `examples/data/transition1x/reaction_energetics_eV.csv` holds, for 472 reactions and 23 methods (CCSD(T)/CBS on four reference orbitals with five extrapolations, UCBS-QB3, G4MP2, G4), the reaction energy and the forward and reverse barriers in eV, a `barrier_top_point` column and a `flag` (`ok`, or `TS_NOT_MAX` when the TS is not the maximum of the path). The calculator reads it directly:

```python
df  = BOnts.leffler_from_csv("reaction_energetics_eV.csv")                         # all methods, forward
df  = BOnts.leffler_from_csv(path, method="CCSD(T)/CBS [PBE] CPS(6/7)", direction="reverse")
piv = BOnts.alpha_pivot(df)                                                          # reactions x methods
```

or from the shell, `bonts-leffler reaction_energetics_eV.csv -o alpha.csv --pivot alpha_by_method.csv` (`-m METHOD` to select, `-d reverse`, `--keep-flagged`). Rows flagged `TS_NOT_MAX` are dropped by default. For the reverse direction the reaction energy changes sign and the reverse barrier is used; the intrinsic barrier is the same and α_reverse = 1 − α_forward, which the tests check. Over the set, forward α runs from 0.41 to 0.87 with a mean near 0.60 and agrees across the 23 methods to the second decimal; the forward reactions are mostly endothermic, hence late transition states on the energy scale. `leffler_alpha_forward_by_method.csv` in the same folder is that pivot.

For vinylidene with PBE energies: ΔE = −43.6, ΔE‡ = 2.3 kcal/mol, ΔE‡₀ = 17.1, α = 0.18. n_TS = 0.52 is later than α by 0.33; of the channels, π (0.30) is closest to α and the breaking set (0.81) farthest. So the energy follows the C–C π coordinate and the hydrogen shift carries the deviation, which is what the bond-order flag suspected but could not decide. With ROHF energies (barrier 15.7) α = 0.36 and the same ordering holds.

Two cautions. The relation assumes the Marcus parabolic model; for reactions with ΔE‡ close to zero or |ΔE| near 4 ΔE‡₀ the root is sensitive to the energies. And α from a single reaction is a model estimate; the classical Leffler α is the slope dΔE‡/dΔE over a reaction series, which the dataset form of `alpha_table` makes easy to fit as a check.

## 7. Input files and other bond orders

| Source | What BOnts reads | Requirements |
|---|---|---|
| Gaussian log | `MBS Condensed to atoms (all electrons)` (from `Pop=(Full) IOp(6/27=122)`), geometry for labels | Plain text or `.bz2`; Link1 multi-job files are split and the last job used |
| MinPop report | the same block; with `-symmetry`, the `MBS σ/π/δ/φ Condensed to atoms (all electrons)` blocks and their spin-density counterparts; atom labels from the matrix rows; Mulliken charges and spins | Any MinPop driver (`minpop-rohf/uhf/rks/uks/gvbpp`). Use `-symmetry` to get the class analysis |

The three files of a reaction must have the same atoms in the same order. BOnts refuses to mix a Gaussian log with MinPop reports in one reaction.

**Other bond orders.** The analysis works on any three (N, N) matrices, so the bond orders used in the Keith-group comparisons can be analysed the same way; they lack the σ/π/δ/φ resolution, which exists only for MinPop.

| Bond order | Reader | Input |
|---|---|---|
| Pauling, n = exp[(D₁ − D)/b] | `pauling_from_xyz(path)` (via `scripts/pauling_bo.py`) | `.xyz` geometry |
| Wiberg (NBO, NAO basis) | `wiberg_from_gaussian(path_or_text)` | Gaussian output with `Pop=NBO` |
| Mayer | `mayer_from_gaussian(path_or_text)` | Gaussian output with `Pop=(Full) IOp(6/27=122)` |
| ReaxFF | `reaxff_from_lammps(path)` | LAMMPS `fix reaxff/bonds` file (last frame by default) |
| any saved matrix | `load_matrix(path, key=None, index=None)` | `.npy`, `.npz`, `.csv`, `.txt`, `.json`, `.h5` |

```python
R, T, P, labels = BOnts.load_three("R.xyz", "TS.xyz", "P.xyz", kind="pauling")
res = BOnts.analyse_matrices(R, T, P, labels)      # or BOnts.analyse_files(..., kind="pauling")
BOnts.summary(res)
```

These readers return bond orders directly; only MBS condensed populations are doubled (`factor=2`). On vinylidene, Pauling bond orders give n_TS = 0.54 with a channel range of only 0.12: a distance-based bond order places the C–C bond 42 % of the way from double to triple and cannot see that the π population is at 17 %, so the imbalance that MinPop resolves is largely invisible to it (`examples/run_vinylidene_example.py` prints both).

---

## 8. API reference

### `BOnts.gaussian`

| Function | Does |
|---|---|
| `read_output(path)` | Read a Gaussian output file. Plain text; `.bz2` also accepted. |
| `split_jobs(text)` | Split a Link1 multi-job output into per-job texts. |
| `parse_mbs_condensed(text, occurrence=-1)` | Extract the `MBS Condensed to atoms` matrix as a full symmetric `(N, N)` array. Returns `None` if absent. Also works on MinPop reports. |
| `mbs_bond_orders(mbs, factor=2.0)` | Bond orders: off-diagonals × `factor`, diagonal zero. |
| `parse_geometry(text)` | `(atomic_numbers, symbols, coordinates)` from the last orientation block. |
| `load_bond_orders(path, factor=2.0, job=-1, occurrence=-1)` | File path to `(bond_order_matrix, labels, atomic_numbers)`. |

### `BOnts.minpop`

| Function | Does |
|---|---|
| `is_minpop_output(text)` | True for a MinPop report. |
| `load_minpop(path, factor=2.0)` | `bo`, `labels` (from the matrix rows), `numbers`, `classes` (`{'sigma','pi','delta','phi'} -> (N, N)` bond-order matrices, or `None` without `-symmetry`), `spin_classes`, `charges`, `spins`, `mbs`. |
| `parse_labels(text)` | `['O1', 'H2', ...]`. |
| `parse_symmetry_matrices(text, spin=False)` | The class matrices as printed (condensed, unscaled); an empty class is all zeros. |
| `parse_charges(text)` | Mulliken charges and spin populations. |

### `BOnts.sources`

| Function | Does |
|---|---|
| `pauling_from_xyz(path, bonds=None, scale=1.25)` | `(matrix, labels)`; bonded pairs detected from covalent radii or given. |
| `wiberg_from_gaussian(text_or_path, occurrence=-1)` | `(matrix, labels)` from the NBO Wiberg block, or `(None, None)`. |
| `mayer_from_gaussian(text_or_path, occurrence=-1)` | `(matrix, valencies)`; the block's diagonal is the atomic valency. |
| `reaxff_from_lammps(path, natoms=None, frame=-1)` | `(matrix, types)` from a LAMMPS bonds file. |
| `load_matrix(path, key=None, index=None)` | Square matrix from npy/npz/csv/txt/json/h5; diagonal zeroed, symmetrised. |
| `load_three(R, TS, P, kind=...)` | The three matrices of a reaction from one source kind, with labels when the reader provides them. |

### `BOnts.leffler` (optional, needs energies)

| Function | Does |
|---|---|
| `intrinsic_barrier(dE, dE_act, unit)` | Marcus intrinsic barrier from eq. (2), with the region (`normal`, `inverted`, `none`). Vectorised. |
| `leffler_alpha(dE, dE_act, unit="kcal")` | `alpha` (clipped to [0, 1]), `alpha_raw`, `dE0_kcal`, `region`; NaN where no barrier exists. Vectorised. |
| `alpha_table(dE, dE_act, ids, unit)` | DataFrame for a dataset of reactions. |
| `compare_with_alpha(res, alpha, tol=0.1)` | n_TS vs alpha, the channel the energy follows (`controlling`) and the one carrying the deviation. |
| `leffler_from_csv(path, method=None, direction="forward", drop_flagged=True, unit="ev")` | Long table (rxn, method, dE, dE_act, dE0, region, alpha, direction, flag) from a Transition1x-style energetics CSV. |
| `alpha_pivot(df)` | Reactions × methods table of alpha. |
| `bonts-leffler` (command line) | The same from the shell; writes long and pivot CSVs. |

### `BOnts.decompose`

| Function | Does |
|---|---|
| `bonding(BO_R, BO_TS, BO_P)` (alias `decompose`) | `n_ts`, `contrib` (sums to `n_ts`), `weight` (sums to 1), `ratio`, `dT`, `dP`, `per_atom`, `forming`, `breaking`, `w_forming`, `w_breaking`. |
| `bond_table(res, labels, min_weight=1e-3)` | Per-bond DataFrame; `contrib` sums to `n_ts`. |
| `bonding_by_class(BO_R, BO_TS, BO_P, cls_R, cls_TS, cls_P=None)` | Additive symmetry split: `n_class` (sums to `n_ts`), `share`, per-class `contrib`, `dT_class`, `own_progress`, `residual` (max deviation of σ+π+δ+φ from the total at the TS). |
| `class_table(res_cls, labels, min_abs=1e-3)` | Per-bond σ/π/δ/φ contributions; class columns sum to `n_TS,c`, `total` to `n_TS`. |
| `analyse_by_class(cls_R, cls_TS, cls_P)` | Each class as a reaction of its own: `{cls: {'bonding', 'anti', 'imbalance', 'hammond'}}`. Classes with no product change are skipped. |
| `class_summary(res)` | Print the per-class analysis. |
| `imbalance(BO_R, BO_TS, BO_P, cls=None, min_weight=1e-2)` | `spread`, `ratio`, `weight`, `n_forming_own`, `n_breaking_own`, `asynchronicity`, `leading`, `lagging`, `bonds`, `class_own`. |
| `hammond_bond_order(im, tol=0.10)` | `channels`, `range`, `violation` (= range/2), `verdict` (`synchronous` / `imbalanced`), `early`, `late`. |
| `imbalance_report(res)` | Text report of imbalance and the Hammond test. |
| `antibonding(BO_R, BO_TS, BO_P, n_ts=None, zero_tol=2e-2, min_anti=2e-2, w_frac=1e-2)` | `a_excess`, per-pair `excess`, `m_R/m_TS/m_P`, `a_R/a_TS/a_P`, `crossing`, `crossed_early`, `classes`, `patterns`, `a_progress`. |
| `antibonding_table(res, BO_R, BO_TS, BO_P, labels, min_abs=1e-4)` | Per-pair antibonding DataFrame; `excess` sums to `a_excess`. |
| `analyse_matrices(BO_R, BO_TS, BO_P, labels=None, cls=None, **kw)` | The full analysis on three matrices from any source; same return dict as `analyse_reaction`. |
| `analyse_files(path_R, path_TS, path_P, kind="matrix")` | `load_three` + `analyse_matrices` for one source kind. |
| `analyse_reaction(path_R, path_TS, path_P, factor=2.0, labels=None, **kw)` | Everything in one call. Returns `labels`, `BO_R`, `BO_TS`, `BO_P`, `bonding`, `anti`, `source` (`gaussian` / `minpop`), `classes` (additive split or `None`), `class_analysis` (per-class results, `{}` without class matrices), `imbalance`, `hammond`. `**kw` goes to `antibonding`. |
| `summary(res)` | Print the scalar results, the imbalance/Hammond block and the per-class blocks. |

Antibonding pattern classes:

| Class | Condition |
|---|---|
| `becomes_antibonding` | bonding or zero in R, antibonding in P |
| `loses_antibonding` | antibonding in R, not in P |
| `persistent_antibonding` | antibonding in both endpoints |
| `transient_antibonding` | near-zero in R and P, antibonding at the TS, negligible weight |
| `transient_any` | neither endpoint antibonding, antibonding at the TS |

Conventions: all matrices are `numpy` arrays with zero diagonal; tables are `pandas` DataFrames whose per-pair values are doubled so that columns sum to the corresponding scalar; `labels` are `Symbol+index`, 1-based.

---

## 9. Layout, tests, extending

```
BOnts/
  gaussian.py     Gaussian output reader, MBS matrix extraction
  minpop.py       MinPop report reader: total and sigma/pi/delta/phi matrices, charges, spins
  leffler.py      optional: Leffler alpha from Marcus theory (needs energies), comparison with n_TS
  sources.py      other bond orders: Pauling (xyz), Wiberg and Mayer (Gaussian), ReaxFF (LAMMPS),
                  saved matrices (npy/csv/json/h5)
  decompose.py    n_TS; bonding, antibonding, symmetry-resolved and per-class analysis;
                  imbalance and the bond-order Hammond test; analyse_reaction, summary
examples/
  run_example.py              Gaussian logs (synthetic model data)
  run_minpop_example.py       MinPop reports, SN2 model: symmetry split, imbalance
  run_vinylidene_example.py   vinylidene -> acetylene, ROHF and PBE: the full analysis
  data/                       sn2_{R,TS,P}.log (synthetic), minpop/, vinylidene/ (with nts_analysis.txt),
                              transition1x/ (reaction_energetics_eV.csv and the alpha pivot)
docs/
  EXECUTIVE_SUMMARY.md        plain-language account of the method and of the Leffler/Marcus extension
tests/
  test_bonts.py                30 tests: parsing, identities, synthetic cases, vinylidene verdicts
```

```bash
python -m pytest tests/ -q
```

**Adding a reader for another program.** Return a full symmetric `(N, N)` matrix of MBS condensed populations (diagonal values are ignored), labels, and optionally a `{class: matrix}` dict for the symmetry split. Feed the matrices to `bonding`, `antibonding`, `imbalance`, `bonding_by_class`, `analyse_by_class`; or add a branch in `analyse_reaction` beside the MinPop one, keyed on a detection function, so the file type is recognised automatically.

**Invariants the tests enforce.** Contributions sum to n_TS; weights sum to 1; forming + breaking = n_TS; σ+π+δ+φ contributions sum to the total contributions and n_TS,c to n_TS; a TS on the straight R → P line gives a_excess = 0 and spread = 0 and a synchronous verdict; a class's own n_TS equals its own_progress; mixed file sources are rejected.
