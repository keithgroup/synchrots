# SynchroTS for periodic DFT: the LOBSTER reader

`synchrots.lobster` reads the bond-order lists that LOBSTER writes after a VASP run
(ICOBILIST, ICOOPLIST, ICOHPLIST) so that a reaction on a metal slab, computed as a
CI-NEB path or as three images, goes through the same `n_TS` analysis and the same
interactive report as a molecular reaction. Nothing in the bond-order analysis uses
energies; the OUTCAR energy feeds only the report's separate energy layer.

## Usage

```bash
# R, TS, P as three LOBSTER directories (each holds POSCAR/CONTCAR and the I*LIST.lobster files,
# or a lobster/ subfolder with the lists)
synchrots-report --kind lobster --index icobi R/ TS/ P/ -o report.html

# a CI-NEB path, image 3 the saddle point; drop pairs whose |dB| is below 0.02
synchrots-report --kind lobster img00 img01 ... img06 --ts 3 --min-dp 0.02 -o neb.html

# only the adsorbate and the top layer; bond types put on one scale
synchrots-report --kind lobster --select 1-9,37,38 --scale scale.csv R/ TS/ P/ -o report.html
```

```python
import synchrots
res = synchrots.analyze_reaction("R/", "TS/", "P/", lobster={"index": "icobi"}, min_dp=0.02)
synchrots.summary(res)                      # n_TS, forming/breaking, class split, noise floor, Hammond test
r = synchrots.read_lobster_dir("R/")        # bo, labels, classes, orbital_classes, charges, cell, xyz, energy, ...
```

Directories are detected (`--kind` may be left out). Every image must have the same
POSCAR species order and counts; labels follow LOBSTER's numbering in POSCAR order
(`H1`, `Pt2`, ..., `Pt37`).

| Option | Default | Does |
|---|---|---|
| `--index icobi\|icoop\|icohp` | `icobi` | which LOBSTER index is the bond order (see below) |
| `--select 1-9,37,38` | all atoms | keep only these atoms (1-based); labels keep their numbers |
| `--min-dp 0.02` | 0 | noise floor: pairs with \|B_P − B_R\| below it are held at the reactant value in every image and drop out of `n_TS`; the report says how many pairs and how much Σ\|ΔB\| that removed |
| `--scale scale.csv` | none | CSV `elemA, elemB, factor`: every pair is divided by its element-pair factor; pairs without a factor keep 1 and are listed |
| `--no-sum-translations` | sum | keep only the shortest periodic image of every pair instead of summing the images |
| `--metals Cu,Ag,Au,Ni,Pd,Pt` | those six | lattice elements for the pair-type classes |

What is read from each directory: the chosen list file (spins summed, periodic images
summed, a pair listed twice with the same translation counted once), atom labels and
the cell from CONTCAR (else POSCAR), Mulliken and Loewdin charges from `CHARGE.lobster`,
the last `energy  without entropy` of OUTCAR (eV, converted to hartree for the energy
layer), and the charge spilling from `lobsterout`. Orbitalwise rows (labels like
`Pt1_5d_xy`) are not part of the atom-pair matrix; they give the orbital-shell split
described below.

## Which index

| `--index` | What it is | Use it for |
|---|---|---|
| `icobi` (default) | bond index, ≥ 0 | `n_TS` and every per-bond quantity. Symmetry-equivalent bonds agree to about 1 % on every metal tested, and the value is insensitive to the projection basis. |
| `icoop` | Mulliken overlap population, the extended-Hückel bond order, the only index with an antibonding sign | the antibonding channel (`a_excess`, antibonding classes), and energy models. Reliable on Pt, Pd, Ag and Au slabs. **On Cu and Ni it is not**: equivalent bonds scatter by factors of 2 to 4 for a projection reason that no LOBSTER setting (k-mesh, smearing, bands, basis) cures; the reader prints a warning on those systems and the recommendation is `icobi`. |
| `icohp` | −ICOHP in eV, sign-flipped so that larger means stronger | an energy-weighted bond index; a third view of the same path, not a bond order |

With `icobi` and `icohp` every matrix element is ≥ 0, so the antibonding channel is
empty by construction; only `icoop` can populate it.

## The classes: adsorbate, interface, lattice

A slab has hundreds of metal–metal pairs and each of them changes by 0.01 to 0.05 along
a surface reaction (the sum around an adsorbate is −0.25 to −0.5 ICOBI). The reader
therefore splits the total matrix by pair type, exactly and additively:

- `adsorbate`: pairs of two non-metal atoms (the adsorbate's own bonds),
- `interface`: metal–adsorbate pairs,
- `lattice`: metal–metal pairs.

These go through the same class machinery as MinPop's σ/π/δ/φ split
(`bonding_by_class`, `analyze_by_class`): the three class values of `n_TS` add to the
total, each class has its own progress, and the own progress of each class is one of
the channels of the bond-order Hammond test. The report shows the class shares and own
progresses in the header tiles; `synchrots.summary` prints them. Classes that happen to
be empty (an atomic adsorbate has no `adsorbate` pairs) are carried as zero matrices.

With `orbitalwise` in lobsterin the reader also builds an orbital-shell split
(`s-s`, `s-p`, `s-d`, `p-p`, `p-d`, `d-d`) from the orbital-pair rows, checks that it sums
to the atom-pair matrix within 1e-3 (it drops the split with a warning when it does
not), and returns it as `orbital_classes`. It is not used in the report, but
`bonding_by_class(R, TS, P, oc_R, oc_TS, oc_P)` splits `n_TS` by shell in the same way,
and `analyze_reaction` returns the three dicts under `orbital_classes`.

## The noise floor

The equivalent-pair spread of ICOBI on a slab is about 0.009 for metal–metal pairs and
0.003 for metal–H. Below that a change is noise, but 180 noisy lattice pairs still add
up in Σ dP². `--min-dp` removes them: a pair whose product change is below the floor is
held at its reactant value in every image, so it contributes nothing to `n_TS`, the
weights or the spread, while its bond order still appears in the 3D view. The report's
checks box states how many pairs were dropped, how many kept, the Σ|ΔB| of the dropped
pairs and their share of Σ ΔB² before dropping, so the choice can be judged. 0.02 is a
reasonable start for ICOBI on a close-packed metal. The same floor is available in
Python as `synchrots.noise_floor(mats, min_dp)` and as `analyze_reaction(..., min_dp=)`.

## The scale caveat (cross-metal comparison)

The per-bond progress ratios r_ij = dT_ij / dP_ij are scale-free. The weights
w_ij ∝ dP_ij² are not: `n_TS` weights each bond by the square of its change in whatever
units the matrix has. ICOBI per MinPop bond order (P_AB) is a constant for a bond type
only when the bond is metal-independent: 1.15 for C–H and 1.58 for O–H on every metal
tested, but pair-specific for metal–adsorbate bonds (Cu–H 1.05, Pt–H 1.49, Cu–C 1.45,
Pt–C 2.74). An `n_TS` for CH₄ activation on Pt and on Cu therefore weights the forming
M–C bond differently on the two metals unless the matrices are put on one scale.
`--scale` does that: a CSV

```
elemA,elemB,factor
Pt,H,1.49
Pt,C,2.74
Cu,H,1.05
Cu,C,1.45
C,H,1.15
O,H,1.58
```

divides every pair by its factor, so the result is in MinPop bond-order units. Pairs
with no factor keep 1 and are listed in the output; the lattice (Pt–Pt, Cu–Cu) is one
of them unless a row is given. The factors above come from the group's stage-2
calibration (Pt₁₀ / Cu₁₀ clusters by MinPop against the same bonds on slabs by LOBSTER)
and apply to that basis (`pbeVaspFit2015`, metal s p d); recalibrate for another setup.
Within one metal, comparing paths with each other, no scale is needed.

## The 3D view

Coordinates come from CONTCAR (else POSCAR). Along a path every image is unwrapped to
the minimum image of the previous one, so an adsorbate crossing the cell boundary does
not jump. The view draws the cell footprint (the a–b parallelogram over the height of
the atoms) as a dashed box, and a bond whose partner is across the boundary is drawn to
the nearest periodic image of that partner, from both ends. The structures are
superimposed image by image as for molecules; on a slab with fixed bottom layers that
transformation is close to the identity.

## Worked example: H on Pt(111), rigid stretch pseudo-path

Eight LOBSTER single points of H in the fcc hollow of a 3×3×4 Pt(111) slab, the H
displaced rigidly along the surface normal by dz = −0.10 ... +1.00 Å (R = dz −0.10,
P = dz +1.00, "TS" = dz +0.20):

```bash
synchrots-report --kind lobster --index icobi dz-0.10 dz+0.00 dz+0.10 dz+0.20 dz+0.30 dz+0.50 dz+0.70 dz+1.00 \
                 --ts 3 --min-dp 0.02 -o stretch.html
```

| image | dz −0.10 | 0.00 | +0.10 | +0.20 | +0.30 | +0.50 | +0.70 | +1.00 |
|---|---|---|---|---|---|---|---|---|
| progress n_i | 0.000 | 0.082 | 0.170 | 0.263 | 0.359 | 0.552 | 0.740 | 1.000 |

The progress rises monotonically and almost linearly in dz. The three Pt–H bonds have
ratios 0.130, 0.132, 0.134 at dz +0.20 (equivalent to 3 %). The Pt–H ICOBI falls only
from 0.279 to 0.240 over the 1.1 Å of stretch, while 188 Pt–Pt pairs change by up to
0.045 (sum +0.145: the lattice regains bond order as the H leaves). Without a floor the
lattice class carries 62 % of the weight and 80 % of `n_TS`; the floor of 0.02 keeps
nine pairs (the three Pt–H and six Pt–Pt around the site) and removes 8 % of Σ ΔB². The
lattice channel (0.34) runs ahead of the interface channel (0.13), so the bond-order
Hammond test reads "imbalanced": the Pt–Pt bonds recover faster than the Pt–H bonds
decay. In the orbital-shell split of one Pt–H bond, s–d falls (0.150 → 0.095) while s–p
rises (0.097 → 0.113) along the stretch.
