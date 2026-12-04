# LOBSTER reader: design decisions and what did not fit the SynchroTS conventions

Branch `lobster-reader`, 2026-12-03. Usage and guidance are in `README_LOBSTER.md`; this
file records the choices and the open points for review.

## What was added

- `synchrots/lobster.py`: `read_lobster_dir`, `lobster_matrix`, `read_list_rows`,
  `pair_matrix`, `shell_matrices`, `classes_for_slab`, `pair_class_masks`, `noise_floor`,
  `read_scale`, `apply_scale`, `parse_select`, `read_poscar`, `read_charges`,
  `read_outcar_energy`, `read_spilling`, `unwrap_path`, `icoop_warning`.
- `decompose.py`: `bonding_by_class` and `analyze_by_class` now take any class names
  (`class_order` puts σ/π/δ/φ first, then the others in dict order); `analyze_reaction`
  detects LOBSTER directories, refuses to mix them with other files, takes
  `lobster={...}` reader options and `min_dp`, and returns `noise`, `lobster` (the
  three reader dicts) and `orbital_classes`; `analyze_files(kind="lobster", **kw)`;
  `summary` prints the noise-floor line and says "by class" for non-symmetry classes.
- `sources.py`: `load_three(..., kind="lobster", **kw)`.
- `report.py`: `--kind lobster` (also detected from directories), `--index`, `--select`,
  `--min-dp`, `--scale`, `--no-sum-translations`, `--metals`; `build_report(...,
  lobster=, min_dp=)`; `build_report_from_matrices(..., cell=, min_dp=, extra_warnings=)`;
  the page gets `D.cell`, `D.cell_inv`, `D.cell_origin`, `D.cell_frac`, `D.noise`,
  `D.classes`; the 3D view draws the cell footprint and minimum-image bonds; header
  tiles for the class shares and own progresses; CPK colours and radii for the metals.
- `tests/test_lobster.py`: 12 synthetic tests plus one on the real stretch data
  (skipped when `test_data/lobster/dz*` is absent). 54 tests pass.

## Design decisions

1. **Labels use LOBSTER's global numbering in POSCAR order** (`H1`, `Pt2`, ... `Pt37`),
   which is what the list files and lobsterin use. The stage-1 prototype numbered per
   species (`Pt1..Pt36`, `H1`), which does not match `cohpbetween atom 37`. `--select`
   keeps the original numbers.
2. **Periodic images are summed by default** (`sum_translations=True`); the matrix
   element is then the total bond order between two atoms, which is what bond-order
   conservation sums need. `--no-sum-translations` keeps the shortest image, which is the
   bonded one for an isolated adsorbate. The two agree on every pair of the stretch set
   except where a pair has two bonded images (small cells).
3. **A pair listed twice with the same translation is counted once.** lobsterin lists
   explicit `cohpbetween` lines before the generator; LOBSTER 6 does not duplicate them
   in the output (0 duplicates in the test data) but the reader guards against it and
   reports the count.
4. **−ICOHP is sign-flipped** so that larger = stronger, as in the prototype; ICOBI and
   ICOOP are taken as written. The antibonding channel is therefore meaningful for ICOOP
   only (ICOBI ≥ 0 and −ICOHP ≥ 0 for bonding pairs).
5. **Classes are a pair-type split, not a symmetry split.** `classes_for_slab` returns
   `{adsorbate, interface, lattice}` as masks of the total matrix, so the additive
   identity holds exactly. Empty classes are kept as zero matrices so that every image
   has the same class set (`bonding_by_class` iterates the TS dict). Its own-progress is
   NaN for a class with no product change and that class drops out of the Hammond
   channels. The spec's signature `classes_for_slab(labels, geometry)` became
   `classes_for_slab(matrix, labels, geometry=None, metals=METALS)`: the split needs
   the matrix, and the geometry is not needed for an element-based split (kept as an
   argument for a later layer-resolved split, which `inputs/stage2/tests/lobpairs.py`
   already does for the analysis scripts).
6. **The lattice class is a Hammond channel.** `imbalance` includes every class's own
   progress among the channels, so on a slab the verdict compares forming, breaking,
   interface and lattice. On the stretch pseudo-path this makes the test read
   "imbalanced" (lattice 0.34 vs interface 0.13 at dz +0.20): a physical statement
   (the Pt–Pt bonds recover faster than Pt–H decays), but it means a surface verdict is
   not comparable one-to-one with a molecular verdict that has no lattice channel. To
   get the adsorbate-only verdict, `--select` the adsorbate and its partners, or read the
   `forming`/`breaking` channels.
7. **The noise floor holds pairs at their reactant value** rather than deleting them:
   dP = dT = 0 for those pairs in every image, so they leave `n_TS`, the weights, the
   spread and the antibonding channel, while the bond orders still appear in the 3D
   view and the correlation diagram. A pair with |dP| below the floor but a large
   transient |dT| is also removed; that is intended for lattice noise but would hide a
   transient contact. The report's checks box carries the bookkeeping line.
8. **Scale is applied in the reader** (bond order divided by the element-pair factor),
   before classes, select and the noise floor, so every downstream number is in the
   scaled units; the orbital-shell split is scaled the same way. Unknown pairs keep 1
   and are listed. The `--min-dp` floor is then in scaled units too.
9. **OUTCAR energies enter only the report's energy layer**, converted eV → hartree
   because the page converts hartree → kcal/mol. The label on the page is
   "DFT (OUTCAR)". The analysis never reads them.
10. **ICOOP warning on Cu/Ni** is issued by the reader through `warnings.warn` (once
    per call site) and repeated in the page's checks box.
11. **3D view**: coordinates are unwrapped along the path (minimum image relative to the
    previous image), the cell footprint is drawn as a dashed box over the atoms' extent
    along c (not the full vacuum cell), and a bond across the boundary is drawn from each
    end to the nearest image of the partner. The Kabsch superposition of consecutive
    images is kept (it is ~identity for a slab with fixed layers); the cell is drawn in
    the frame of the first image.

## What did not fit SynchroTS conventions (for review)

- **`has_cls` on the page means "σ and π present"** (`has_sp` in Python). With the
  pair-type classes the σ/π switches and the σ-against-π map stay hidden; the class
  information is shown as header tiles (`share of n_TS by pair class`, `own progress`)
  and in the text report. The analysis dict is unchanged (`classes`, `class_analysis`
  carry all classes).
- **The reader returns a dict, not `(matrix, labels)`** like the other `sources.py`
  readers, because the side data (classes, charges, cell, energy, spilling) is needed by
  the report; `lobster_matrix` gives the two-tuple for `load_three`.
- **`analyze_reaction` grew two keyword arguments** (`lobster`, `min_dp`) and three
  result keys (`noise`, `lobster`, `orbital_classes`). `**kw` still goes to the
  antibonding thresholds as before.
- **`build_report_from_matrices` grew `cell`, `min_dp`, `extra_warnings`**, and the
  noise line is placed in the checks box ("warnings") because the page has no other
  slot for a statement about the analysis settings.
- **README.md** got the `lobster` rows in the tables of §3b and §7, a `synchrots.lobster`
  entry in §8 and the file in §9; the long text is in `README_LOBSTER.md` to keep the
  main README molecular.
- `inputs/`, the vendored BOnts copy and MinPop were not touched.

## Test data

`test_data/lobster/dz-0.10 ... dz+1.00` (eight Pt(111)/H fcc single points, LOBSTER
6.0.0, `basisfunctions Pt 6s 5d 6p`, `cohpGenerator from 0.1 to 3.5 orbitalwise`, 37
atoms, 198 atom pairs, spilling 1.31 %) and `test_data/lobster/lobster/` (a Cu36 H slab,
species order Cu then H; not used by the tests). The folder is outside the repository;
`tests/test_lobster.py` looks for it at `../test_data/lobster/[stretch_Pt_H_fcc/]dz*`
relative to the clone or at `$SYNCHROTS_LOBSTER_DATA`. The explicit pairs in lobsterin
(`cohpbetween atom 1 atom 35` etc.) appear in the lists with every image, including the
in-cell image at 12.9 Å; the bonded image is at translation (−1, −1, 0), 1.866 Å, which is
why summing (or taking the shortest image) matters. Note that dz +0.00 is the relaxed
geometry and lies 18 meV below dz −0.10; the task defined R as the smallest dz, and the
report was built that way. Output: `test_data/lobster/stretch.html`.

## Numbers from the end-to-end run (ICOBI, R = dz −0.10, TS = dz +0.20, P = dz +1.00)

- progress n_i, floor 0.02: 0.000 0.082 0.170 0.263 0.359 0.552 0.740 1.000
  (no floor: 0.000 0.083 0.167 0.256 0.348 0.570 0.750 1.000)
- Pt–H ratios at dz +0.20: Pt29 0.130, Pt31 0.132, Pt35 0.134 (dP −0.039 each)
- class split with the floor: interface +0.048 (18 %), lattice +0.215 (82 %), adsorbate 0
  (atomic H); weight shares 0.36 / 0.64; own progress interface 0.13, lattice 0.34
- 188 lattice pairs change, 6 by more than 0.02 (max 0.045), Σ dP(lattice) = +0.145
  against Σ dP(interface) = −0.172
- ICOOP and −ICOHP on the same bonds: 0.125 and 2.21 eV at R; orbital-shell split closes
  to 7e-5 (ICOBI), 6e-5 (ICOOP), 8e-5 (ICOHP)
- Pt–H shell split along the stretch: s–d 0.150 → 0.095, s–p 0.097 → 0.113, s–s flat 0.033;
  p–p, p–d, d–d are zero for an H partner

## Open points

- A layer-resolved lattice split (surface–surface, surface–subsurface, ...) would make
  the lattice channel easier to read; `lobpairs.py` has the layer clustering.
- The dedupe and the translation sum assume LOBSTER's list is complete for the
  generator range; pairs beyond `cohpGenerator ... to 3.5` are absent (zero) by design.
- Spin-polarised runs: both spin columns are summed; a per-spin matrix is a two-line
  change in `read_list_rows` if a spin-resolved n_TS is ever wanted.
- Nothing pushed; branch left local as `lobster-reader`.
