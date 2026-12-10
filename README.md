# SynchroTS

**How far along is the transition state, and are its bonds in step?** SynchroTS answers both from bond orders alone. It takes the bond-order matrices of a reactant, a transition state and a product, and reports the position of the transition state ($`n_{\mathrm{TS}}`$), the bonds that carry it, whether the bonding changes are synchronous or imbalanced, and whether antibonding builds up. No energies are used anywhere.

**Any bond order works.** The analysis needs only three matrices with the same atom order, so it runs on minimal-basis (MBS) populations from Gaussian or [MinPop](https://github.com/keithgroup/minpop) [1–3], Wiberg indices from natural atomic orbitals [10, 12] or intrinsic atomic orbitals [13], Mayer [11], Pauling [9] or ReaxFF [14] bond orders, or any matrix you save yourself (§7). MinPop is the useful choice when you want more than the totals: it splits every bond order into its $`\sigma`$, $`\pi`$, $`\delta`$ and $`\phi`$ parts, and SynchroTS then tells you how each of those systems behaves.

```bash
synchrots-report R.out TS.out P.out -o report.html
```

writes one self-contained, interactive HTML page: the pathway in 3D, the bond orders along the path, and a progress map of forming against breaking bonds (see [§3b](#3b-the-interactive-report)).

---

## Contents

1. [What SynchroTS does](#1-what-synchrots-does) (for everyone)
2. [Install](#2-install)
3. [Quick start](#3-quick-start)
3b. [The interactive report](#3b-the-interactive-report)
3c. [Other formats: PDF, Markdown, XYZ, CSV, JSON](#3c-other-formats-pdf-markdown-xyz-csv-json)
3d. [Example reports](#3d-example-reports)
4. [Reading the output](#4-reading-the-output) (for everyone)
5. [Concepts and definitions](#5-concepts-and-definitions) (for specialists)
6. [Balance and Hammond's postulate](#6-balance-and-hammonds-postulate)
6b. [Optional: the Leffler coefficient from Marcus theory](#6b-optional-the-leffler-coefficient-from-marcus-theory)
7. [Input files](#7-input-files)
8. [API reference](#8-api-reference) (for developers)
9. [Layout, tests, extending](#9-layout-tests-extending)
10. [Credits and how to cite](#10-credits-and-how-to-cite)
11. [References](#11-references)

---

## 1. What SynchroTS does

A bond-order matrix B gives one number per atom pair: how much electron density the two atoms share. Comparing B at the reactant (R), the transition state (TS) and the product (P) answers questions a geometry cannot:

| Question | SynchroTS quantity |
|---|---|
| How far along is the transition state? | $`n_{\mathrm{TS}}`$, the projection of the TS change $`B_{\mathrm{TS}} - B_{\mathrm{R}}`$ on the product change $`B_{\mathrm{P}} - B_{\mathrm{R}}`$; 0 reactant-like, 1 product-like |
| Which bonds carry the progress? | per-bond contributions that sum to $`n_{\mathrm{TS}}`$, with forming and breaking separated |
| Do all bonds progress together? | per-bond spread, forming versus breaking progress (the forming–breaking imbalance), leading and lagging bonds, and the 1989 measures of Moyano, Pericàs and Valentí [15] for comparison |
| Is the transition state a single point along R → P? | the balance test: balanced or imbalanced, from the spread among the channels |
| Does the position follow Hammond's postulate? (needs energies) | $`n_{\mathrm{TS}}`$ against the Leffler $`\alpha`$ from Marcus theory (§6b) |
| Does the answer depend on the bond-order definition? | the same analysis on Pauling, Wiberg, Mayer, ReaxFF or any saved matrix (`analyze_matrices`) |
| Is the $`\sigma`$ or the $`\pi`$ system doing the work? (needs a $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ decomposition, as MinPop gives) | $`n_{\mathrm{TS},\sigma} + n_{\mathrm{TS},\pi} + n_{\mathrm{TS},\delta} + n_{\mathrm{TS},\phi} = n_{\mathrm{TS}}`$ from MinPop `-symmetry` reports, and each class analyzed as a reaction of its own |
| Does antibonding build up at the TS? | the antibonding channel: excess antibonding relative to the straight R → P line, per bond, with a classification of each pair |

Everything is computed from the three matrices. Energies are not read and not needed.

---

## 2. Install

```bash
git clone https://github.com/keithgroup/synchrots.git
cd synchrots
pip install -e .          # numpy, pandas
pip install pytest        # optional, for the tests
```

To make MinPop reports, install MinPop separately: `github.com/keithgroup/minpop` [1]. If you use MinPop populations, cite MinPop as well (§11).

---

## 3. Quick start

Three MinPop reports with the same atom order, made with `-symmetry`:

```python
import synchrots

res = synchrots.analyze_reaction("R.out", "TS.out", "P.out")   # Gaussian or MinPop, auto-detected
synchrots.summary(res)                                           # scalars, imbalance, Hammond, per-class blocks

print(synchrots.bond_table(res["bonding"], res["labels"]))       # which bonds carry n_TS
print(synchrots.class_table(res["classes"], res["labels"]))      # the sigma/pi/delta/phi split per bond
print(synchrots.antibonding_table(res["anti"], res["BO_R"], res["BO_TS"], res["BO_P"], res["labels"]))
```

Gaussian logs (`Pop=(Full) IOp(6/27=122)`) work the same way, without the symmetry parts.

---

## 3b. The interactive report

```bash
synchrots-report R.out TS.out P.out --title "vinylidene to acetylene" -o report.html
synchrots-report p00.out p01.out ... p12.out --ts 6 -o report.html      # a computed path
```

The files are MinPop reports or Gaussian outputs in path order: reactant first, product last, with `--ts` giving the position of the transition state (counted from 0; default the middle file). Geometries come from the outputs, or from `--xyz` files, one per output. From Python: `synchrots.write_report([R, TS, P], out="report.html")`.

**Three ways to use it.**

| | You provide | Command |
|---|---|---|
| (i) | Populations for R, TS and P | `synchrots-report R.out TS.out P.out` |
| (ii) | The same, plus refined energies (DLPNO-CCSD(T), a composite method, another functional) | add `--energies E.txt --energy-label "DLPNO-CCSD(T)"` |
| (iii) | Either of these for a whole pathway | `synchrots-report p00.out ... p12.out --ts 6` (and `--energies` with one value per point, or three for R, TS, P) |

The bond orders can come from any of these, chosen with `--kind` (detected when left out, except where noted):

| `--kind` | Files | Also read from the files |
|---|---|---|
| `minpop` | MinPop reports | $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ matrices, charges, geometry, SCF energy |
| `gaussian` | Gaussian output with MBS populations | charges, geometry, SCF energy |
| `nao` | Gaussian output with NBO (Wiberg indices in the NAO basis; for an open shell, the total-density matrix and charges; for closed-shell ROHF, where NBO sees half the electrons, indices and charges are corrected) | natural charges, geometry, SCF energy |
| `mayer` | Gaussian output with the Mayer bond-order block (give `--kind mayer`) | geometry, SCF energy |
| `pauling` | `.xyz` geometries; bond orders from the distances | geometry |
| `reaxff` | LAMMPS `fix reaxff/bonds` files (give `--kind reaxff`; add `--xyz` for the 3D view) | none |
| `matrix` | saved matrices (`.npy`, `.csv`, `.json`, ...), for IAO [13] or any other scheme | none; `--charges` and `--xyz` add them |

**No bond orders in the files.** With `--kind auto` (the default), if any input file holds a geometry but no MinPop report, MBS section or NBO Wiberg matrix, the report uses Pauling bond orders from the geometries for every point, so that all points share one definition. The page and the command say so. Pauling bond orders follow distances only (H, C, N, O, F, S, Cl, Br). An explicit `--kind` still stops with an error when its block is missing.

Only MinPop reports carry the symmetry decomposition, so the $`\sigma`$/$`\pi`$ switches and the multiple-bond lines by class appear for them alone. Everything else on the page works for every kind.

**Energy layer.** In (i) the SCF energy printed in each file gives the barrier, the reaction energy and, through Marcus theory, the Leffler $`\alpha`$ (§6b). In (ii) the refined energies take their place. The page sets $`\alpha`$ beside $`n_{\mathrm{TS}}`$ and names the channel the energy follows. `--no-scf-energy` drops the layer. The bond-order analysis never uses the energies.

**Charges.** Atomic charges along the path are drawn like the bond orders: one line per atom against Reactant, TS and Product, colored by whether the atom gains or loses electrons.

The page needs no network access and opens in any browser. One slider drives three linked views:

| View | What it shows |
|---|---|
| The pathway in 3D | The structures played forwards and backwards. Each bond is drawn at a width set by its bond order at that point, blue when it forms, orange when it breaks, dashed when antibonding. |
| Bond orders along the path | Bond order along the path (Reactant, TS, Product), one line per bond, with a total / $`\sigma`$ / $`\pi`$ switch. The horizontal axis of this plot, the charges and the energy can be the path length (the default when geometries are given: the cumulative atomic displacement of the aligned structures, as a fraction of the total), equally spaced points, or the progress $`n`$. Read it like a correlation diagram: lines that cross between R and P are the bonds exchanged. |
| Progress map | In the style of a More O'Ferrall–Jencks diagram [7]. The fraction of change done by the forming bonds against the fraction done by the breaking bonds (or $`\sigma`$ against $`\pi`$). With MinPop $`\sigma`$/$`\pi`$ matrices two more choices plot the forming $`\sigma`$ bonds against the breaking $`\sigma`$ bonds (the pair that tells a tight sigmatropic transition state from a loose one) and the forming $`\pi`$ bonds against the breaking $`\pi`$ bonds. A choice is offered only when the reaction has both sets. A progress value is a ratio of bond-order changes, so it can pass 100 % where a bond order passes its product value on the way (a broken bond that turns more antibonding than it is in the product) and fall below 0 % where it first moves away from it. The page does not clip such values: the map shades the region outside 0 to 100 %, and a note under the verdict names the channel, the value and the path point. On the diagonal the two sets are in step. A transition state above it breaks bonds ahead of forming them (dissociative), below it the reverse (associative). Its distance from the diagonal is the forming–breaking imbalance. |

**Notation on the page.** Symbols are set in LaTeX notation by a small built-in renderer, so the file stays self-contained.

| Symbol | Meaning |
|---|---|
| $`n_{\mathrm{TS}}`$ | position of the transition state |
| $`n_{\mathrm{form}}`$, $`n_{\mathrm{break}}`$, $`n_{\sigma}`$, $`n_{\pi}`$ | own progress of the forming bonds, the breaking bonds, the $`\sigma`$ and the $`\pi`$ system |
| $`B_{AB}`$, $`B^{\sigma}_{AB}`$, $`B^{\pi}_{AB}`$ | bond order of the pair A–B and its $`\sigma`$ and $`\pi`$ parts |
| $`\Delta B_{AB}`$, $`r_{AB}`$, $`w_{AB}`$, $`c_{AB}`$ | change from R to P, fraction done at the TS, weight, share of $`n_{\mathrm{TS}}`$ |
| $`q_{A}`$ | atomic charge of atom A |
| $`\Delta E`$ | energy relative to the reactant |
| $`\Delta E^{\ddagger}_{\mathrm{f}}`$, $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | forward and reverse barriers; $`\Delta E^{\ddagger}_{\mathrm{r}} = \Delta E^{\ddagger}_{\mathrm{f}} - \Delta E_{\mathrm{rxn}}`$, so the two differ unless the reaction is thermoneutral |
| $`\Delta E_{\mathrm{rxn}}`$, $`\Delta E^{\ddagger}_{0}`$ | reaction energy and Marcus intrinsic barrier (the same for both directions) |
| $`\alpha_{\mathrm{f}}`$, $`\alpha_{\mathrm{r}}`$ | Leffler coefficients of the forward and reverse reactions, $`\alpha_{\mathrm{r}} = 1 - \alpha_{\mathrm{f}}`$ |
| $`\sigma`$, $`\pi`$ | the symmetry classes of the bonding |

The energy quantities are printed in a table under the energy curve, one row per energy source.

**Both directions.** A table under the header gives $`n_{\mathrm{TS}}`$, $`n_{\mathrm{form}}`$, $`n_{\mathrm{break}}`$, $`n_{\sigma}`$, $`n_{\pi}`$ and $`\alpha`$ for the forward and the reverse reaction. The reverse values follow from the same transition state: $`n_{\mathrm{TS}}^{\mathrm{rev}} = 1 - n_{\mathrm{TS}}^{\mathrm{fwd}}`$, and the forming and breaking sets swap.

**Bonds to track.** For anything larger than a few atoms, a page that draws every atom pair is unreadable. A panel under the header lists the bonds that carry the reaction as tick boxes, with their weight in $`n_{\mathrm{TS}}`$. Tick or untick them, add any other atom pair from two menus (a spectator bond, or a contact that forms and vanishes along the way), or pick a weight threshold of 1, 5, 10 or 25 %. The 3D view, the bond-order diagram, the bar chart and the charge diagram follow the selection, and "fade everything else" dims or hides the rest. Hovering a bond highlights it. `--track C1-H4,C2-H4` sets the selection the page opens with. Above 12 atoms the page opens with the rest faded and labels only on the tracked atoms.

**Checks on the path.** The report compares neighboring path points and puts what it finds in a box at the top of the page (the command prints it too):

- *Atom numbering.* If exchanging two atoms of the same element in one point makes its bond orders agree much better with the previous point, the two files probably number those atoms differently. Then the bond orders are compared between the wrong pairs and the numbers are wrong, so fix the numbering and rerun. Files whose elements are in a different order are refused outright.
- *Discontinuity.* Atoms that move more than 3 Å in one step mean the two structures are not neighboring points of one path: another conformer or orientation, or a fragment arriving. The analysis is unaffected, but the 3D view cuts there.

**Motion in the 3D view.** Between computed points the view glides in a straight line. Where that would push atoms through each other, or where the points are far apart, it cuts from one structure to the next. Untick "glide between points" to step through the computed structures only. The bar at the bottom of the page sets the playback speed (0.1× to 4×), and the ‹ and › buttons step one computed point at a time. The view has zoom buttons (and the mouse wheel) and a label menu.

**Single, double and triple bonds.** The 3D view draws one line for a $`\sigma`$ bond order of 0.6 and one more line for every further 0.5 of $`\pi`$ bond order, so a double bond shows two lines and a triple bond three. A partial bond is a thin dashed line, as in a hand-drawn transition state. `--sigma-unit` and `--pi-unit` change the two values. This is a drawing convention; no number on the page depends on it. Without $`\sigma`$/$`\pi`$ matrices the total bond order sets the number of lines: one line per 0.6 for Gaussian MBS populations, and one line per 1.0 for Wiberg, Mayer, Pauling, ReaxFF and saved matrices, whose scale puts a single bond near 1.

**The transition state is yours to name.** `--ts` is the optimized saddle point. The report never picks it from the energies: on an interpolated path the highest-energy point is usually not the saddle point, and $`n_{\mathrm{TS}}`$ computed there is meaningless.

**Other programs.** `synchrots.build_report_from_matrices(labels, points, ts=...)` takes bond-order matrices (and optionally $`\sigma`$/$`\pi`$ matrices, coordinates and energies) already in memory, for plug-ins and other codes.

The header gives $`n_{\mathrm{TS}}`$, the channel progresses and a plain-language verdict, and a bar chart shows the share of $`n_{\mathrm{TS}}`$ from each bond. Every number is the output of `analyze_matrices` on the same files. For the path points, the page applies the $`n_{\mathrm{TS}}`$ formulas to each point in place of the transition state. With three files only, the motion between R, TS and P is a straight-line interpolation of geometries and bond orders, and the page says so. The map uses no energies, so it carries no energy contours.

---

## 3c. Other formats: PDF, Markdown, XYZ, CSV, JSON

GitHub and most code hosts show the source of an HTML file, not the page. `--export` writes the same analysis in formats that render or load elsewhere, next to the HTML file:

```bash
synchrots-report R.out TS.out P.out --ts 1 -o reaction.html --export pdf,md
synchrots-report R.out TS.out P.out --ts 1 -o reaction.html --export all
synchrots-export reaction.html --formats pdf,md,xyz
```

| format | files | what it is for |
|---|---|---|
| `pdf` | `reaction.pdf` | The report page itself, printed by a headless Chrome, Chromium, Edge or Brave with the default print layout. GitHub shows it in the browser. |
| `md` | `reaction.md`, `reaction_files/*.png` | A Markdown page with the same content. GitHub renders it, mathematics included. |
| `xyz` | `reaction_path.xyz` | The path as one multi-structure XYZ file. The comment lines carry the point name, $`n`$ and $`\Delta E`$. Opens as an animation in Avogadro, VMD, Jmol, PyMOL, ChimeraX and ASE. |
| `csv` | `reaction_path.csv`, `reaction_summary.csv`, `reaction_bond_orders.csv`, `reaction_charges.csv` | Progress and energy at each point, one row with the key numbers, the verdict and its reason, the bond order of every atom pair at each point with its weight and share, and the charges. For pandas, Excel or a plotting program. |
| `json` | `reaction.json` | Everything the report holds. For scripts. |

**A PDF you set up yourself.** Every report page has a "Print / save as PDF" button. The PDF shows the page as you left it: the bonds you track, the rotation, zoom and labels of the 3D view, and the diagram modes. "Print layout" next to the button chooses the sections to include, the structure pictures (reactant, transition state and product; every path point; or the point on screen), portrait or landscape, one or two columns, and a note under the title. Click the title to edit it. Controls and the playback bar do not print, and the diagrams stay vector graphics. In the browser's print dialog choose "Save as PDF".

**Colors and the element key.** "Colors" beside the print button sets the color of each element in the 3D view and the color of forming bonds, breaking bonds, other bonds, antibonding contacts, and atoms that gain or lose electrons in the diagrams. It has ready-made sets (SynchroTS, Jmol and light-gray carbon for atoms; SynchroTS, color-blind safe Okabe-Ito, and red and blue for lines) and a reset button. The browser remembers the choice for other reports. The 3D view shows a key of element symbols and their sphere colors in its top-left corner; "element key" above the view turns it off. "background" next to it sets the background of the 3D picture: white (the default), light gray, gray, dark gray or black. Labels, outlines and bond-order numbers switch to light colors on a dark background, so the picture stays readable. Colors and the key carry over to printed pages and saved figures.

**One figure at a time.** Under the 3D view and under every diagram, "save this figure" writes that picture as it looks on screen: PNG or PDF at a resolution you type (300 dpi by default, 72 to 1200), or SVG for the diagrams. The file keeps the size the figure has on screen, so a wider browser window gives a wider figure. The PNG carries its resolution, so Word, PowerPoint and LaTeX place it at that size. The PDF holds the picture at the chosen resolution; choose SVG when you need lines and text as vectors. The same menu offers "GIF (animation)" for the 3D view and for every diagram that has a moving marker (bond orders, progress map, charges, energy). The animation runs along the path with the direction and speed set on the playback bar, loops, and is at most 1000 pixels wide. Everything runs in the browser, with no internet connection.

The Markdown figures show the tracked bonds (`--track`, or the same default as the page). For more than 12 atoms the structure pictures show the atoms within 4 Å of the tracked bonds. `md` needs matplotlib: `pip install "synchrots[export]"`. `pdf` needs a Chrome-family browser on the machine; set `SYNCHROTS_BROWSER` to its path if it is not found. `--pdf-options landscape,two,all,table` (with `synchrots-export`) chooses landscape pages, two columns, a picture of every path point, and the bond table. From Python: `synchrots.export_report(html, "reaction", formats="all")`.

**Reports made by an earlier version.** A report carries its bond orders, $`\sigma`$ and $`\pi`$ matrices, geometries, charges and energies, so it can be made again with the present code without the calculation outputs: `synchrots-report --rebuild old1.html old2.html --export pdf,md` rewrites each file in place (`synchrots.rebuild_report(html)` from Python). Energies come back at the 0.01 kcal/mol the page stored.

The folder `examples/reports/` holds each example report in HTML, PDF and Markdown (next section). To see a report page itself online, turn on GitHub Pages for the repository and open the HTML file there.

## 3d. Example reports

`examples/reports/` holds eight reports. All use MinPop bond orders from the STO-3G minimal-basis projection of an RHF/cc-pVTZ wave function. The molecules are closed shell; the file names keep `rohf`, the name of the program option that was run. The Cope and Diels–Alder reports follow 13-point reaction paths at r2SCAN-3c geometries, with r2SCAN-3c energies in the energy layer. The vinylidene report follows a 13-point path at ωB97M-V geometries, and the second 2,5-dicyano report uses the reactant, transition state and product at ωB97M-V geometries; both carry ωB97M-V/def2-TZVP energies. "page" is the Markdown version, which GitHub renders; download the HTML file and open it in a browser for the interactive report.

| Reaction | Report | Atoms | Points | $`n_{\mathrm{TS}}`$ | $`n_{\mathrm{form}}`$ | $`n_{\mathrm{break}}`$ | $`n_{\mathrm{break}}-n_{\mathrm{form}}`$ | $`n_{\sigma}`$ | $`n_{\pi}`$ | spread | imbalance from | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\alpha`$ | Hammond–Leffler |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---|
| Vinylidene → acetylene (1,2-H shift) | [page](examples/reports/vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html) | 4 | 13 | 0.55 | 0.40 | 0.83 | +0.43 | 0.64 | 0.34 | 0.24 | channels | 3.1 | −41.8 | 0.21 | no (later by 0.34) |
| Cope rearrangement of 1,5-hexadiene | [page](examples/reports/cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 16 | 13 | 0.50 | 0.44 | 0.56 | +0.12 | 0.50 | 0.50 | 0.09 | channels | 28.6 | 0.0 | 0.50 | passed |
| Cope rearrangement, 2,5-dicyano-1,5-hexadiene | [page](examples/reports/cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 18 | 13 | 0.65 | 0.65 | 0.65 | +0.01 | 0.66 | 0.64 | 0.11 | bonds | 19.0 | 0.0 | 0.50 | one step of two, see note |
| Cope rearrangement, 2,5-dicyano-1,5-hexadiene, ωB97M-V geometries | [page](examples/reports/cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html) | 18 | 3 | 0.50 | 0.48 | 0.52 | +0.04 | 0.50 | 0.50 | 0.07 | balanced | 31.6 | 0.0 | 0.50 | passed |
| Cope rearrangement, 1,3,4,6-tetracyano-1,5-hexadiene | [page](examples/reports/cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 20 | 13 | 0.49 | 0.36 | 0.62 | +0.25 | 0.50 | 0.48 | 0.28 | channels | 21.4 | −0.7 | 0.50 | passed |
| Diels–Alder, butadiene + ethylene | [page](examples/reports/da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 16 | 13 | 0.21 | 0.18 | 0.26 | +0.08 | 0.16 | 0.29 | 0.07 | channels | 13.7 | −42.9 | 0.33 | no (earlier by 0.12) |
| Diels–Alder, isoprene + maleic anhydride, endo | [page](examples/reports/da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 22 | 13 | 0.20 | 0.17 | 0.27 | +0.09 | 0.16 | 0.29 | 0.08 | channels | 8.1 | −43.1 | 0.28 | passed |
| Diels–Alder, isoprene + maleic anhydride, exo | [page](examples/reports/da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.md) · [PDF](examples/reports/da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.pdf) · [HTML](examples/reports/da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) | 22 | 13 | 0.21 | 0.18 | 0.27 | +0.09 | 0.17 | 0.30 | 0.08 | channels | 9.3 | −42.7 | 0.30 | passed |

Energies are in kcal/mol. Seven come out imbalanced at the default tolerance of 0.10; the 2,5-dicyano Cope rearrangement at ωB97M-V geometries is balanced. Hammond–Leffler is the separate energy test of §6: passed when $`n_{\mathrm{TS}}`$ is within 0.10 of $`\alpha`$. Four imbalanced transition states pass it, which is why the two statements are reported apart. "Imbalance from" is the `reason` field: `channels` when the channels disagree, `bonds` when the channels agree and individual bonds do not.

- **Vinylidene.** The channels span 0.49: the migrating hydrogen is 83 % detached while the C–C $`\pi`$ bond is 34 % formed. The ωB97M-V surface is very flat on the vinylidene side: the IRC from the transition state stops on a shoulder 1.4 kcal/mol above vinylidene, which a relaxed scan joins to the minimum over a rise of 0.03 kcal/mol. The path therefore takes its first three points after the reactant from that scan of the forming H–C distance and the rest from the IRC. After the transition state the breaking channel passes 100 % (up to 105 %): the bond order between the hydrogen and the carbon it left turns negative, more so along the way than in acetylene. That overshoot is an antibonding interaction, which a signed bond order shows and a Wiberg index cannot.
- **Diels–Alder reactions.** Early transition states ($`n_{\mathrm{TS}}`$ of 0.20 to 0.21, $`\alpha`$ of 0.28 to 0.33). The $`\pi`$ system (0.29 to 0.30) runs ahead of the $`\sigma`$ system (0.16 to 0.17), a range of 0.13. Endo and exo differ by 0.01 in every channel.
- **Cope rearrangement of 1,5-hexadiene.** A central transition state (0.50) with the breaking bonds (0.56) ahead of the forming bonds (0.44).
- **2,5-Dicyano (stepwise at r2SCAN-3c).** This is an identity reaction, so a symmetric transition state must give $`n_{\mathrm{TS}} = 0.50`$ and $`n_{\mathrm{form}} + n_{\mathrm{break}} = 1`$. The r2SCAN-3c structure labelled TS gives 0.65 and 1.30: its two partial $`\sigma`$ bonds are unequal (1.67 and 1.86 Å). The report shows the identity-reaction warning. The structure is a true saddle point (one imaginary mode, 310i cm$`^{-1}`$), and the reaction is stepwise at this level: the symmetric midpoint (both bonds 1.72 Å) optimizes to a minimum 0.2 kcal/mol below it, and the IRC from the saddle runs to the product on one side and to that intermediate on the other. The path is reactant, saddle, intermediate, mirror-image saddle, product, and the report holds the second saddle, so its $`n_{\mathrm{TS}}`$ of 0.65 belongs to one step (the mirror saddle gives 0.35). The well is shallower than the accuracy of the method, so read this as a flat plateau with two saddles on its rim. The ωB97M-V structure of the same reaction is symmetric (both partial $`\sigma`$ bonds 1.83 Å): its report gives $`n_{\mathrm{TS}} = 0.50`$ and $`n_{\mathrm{form}} + n_{\mathrm{break}} = 1.00`$, a balanced transition state, with no warning. The two geometry levels disagree on the mechanism (the barriers are 19.0 and 31.6 kcal/mol), and the identity test is what brought the difference to light.
- **1,3,4,6-Tetracyano.** The most imbalanced Cope case: breaking 0.62 against forming 0.36. The C5–C8 bond is 83 % broken while the C3–C12 bond is 15 % formed.

## 4. Reading the output

`summary(res)` for vinylidene → acetylene, from the small example data set (PBE/6-31G*, STO-3G projection, `examples/data/vinylidene/`):

```
n_TS             : 0.5153
  forming        : 0.2436  (weight 0.666)
  breaking       : 0.2717  (weight 0.334)
n_TS by symmetry : sigma: +0.4663  pi: +0.0490  delta: +0.0000  phi: +0.0000
  (sum 0.5153; own-channel progress sigma: 0.606  pi: 0.302)
a_excess         : -0.0044
--- balance of the transition state (bond orders only) -----------
n_TS                 : 0.52
per-bond spread      : 0.25   (0 = every bond at the same progress)
channel progress     : forming 0.37  breaking 0.81  sigma 0.61  pi 0.30
f/b imbalance        : +0.45   (breaking minus forming progress)
leading bond         : C1-H4 at 0.81 (weight 0.33);  lagging bond: C1-C2 at 0.17 (weight 0.26)
balance              : imbalanced; channels span 0.51 (pi 0.30 to breaking 0.81). n_TS = 0.52 is
                       their weighted mean; at least one channel is 0.26 away from any single
                       position.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha
                       (synchrots.leffler).
1989 measures        : degree of advancement 0.49, absolute asynchronicity 0.33 (Moyano, Pericas,
                       Valenti; 3 bonds)
--- sigma channel as its own reaction ---
n_TS,sigma (own) : 0.6055   forming 0.2552 (weight 0.570)   breaking 0.3504 (weight 0.430)
f/b imbalance     : +0.366   spread 0.216   imbalanced (channels span 0.37)
--- pi channel as its own reaction ---
n_TS,pi    (own) : 0.3018   forming 0.3018 (weight 1.000)   breaking 0.0000
f/b imbalance     : n/a (one set only)   spread 0.000   balanced
```

How to read it, line by line:

- **$`n_{\mathrm{TS}} = 0.52`$**: on the single number, a halfway transition state.
- **forming / breaking**: of that 0.52, 0.24 comes from bonds that form and 0.27 from bonds that break; the forming set carries two thirds of the total product change (weight 0.67).
- **$`n_{\mathrm{TS}}`$ by symmetry**: 0.47 of the progress is $`\sigma`$, 0.05 is $`\pi`$, and these add to $`n_{\mathrm{TS}}`$ exactly. The $`\pi`$ share is small because the C≡C $`\pi`$ bond has barely started.
- **own-channel progress**: the $`\sigma`$ system is 61 % of the way to its own product, the $`\pi`$ system 30 %. These do not add; they are paces, not shares.
- **per-bond spread 0.25**: the bonds are far from progressing together (0 would mean all at the same fraction).
- **channel progress / forming–breaking imbalance +0.45**: the breaking bonds are 81 % done, the forming ones 37 %. Breaking runs far ahead of forming: a dissociative transition state.
- **leading / lagging**: C1–H4 (the old C–H bond) is 81 % broken; C1–C2 is 17 % of the way from double to triple.
- **balance: imbalanced**: the channels disagree by 0.51, so no single position describes them all. Whatever position is chosen, at least one channel is 0.26 away. This is a statement about the bonds. It is not a test of Hammond's postulate. See §6.
- **Hammond-Leffler**: the postulate relates the position to the reaction energy, so the test needs energies (§6b).
- **1989 measures**: the degree of advancement and the absolute asynchronicity of Moyano, Pericàs and Valentí [15], over the bonds that carry at least 1 % of the change. The advancement (0.49) is the plain average of the per-bond progress; $`n_{\mathrm{TS}}`$ (0.52) is the weighted average.
- **$`\sigma`$ channel as its own reaction**: inside the $`\sigma`$ system alone the same imbalance appears (the C–H shift is far ahead of the C–C $`\sigma`$ change). The $`\pi`$ channel has one bond and is trivially balanced at 30 %.
- **$`a_{\mathrm{excess}} = -0.004`$**: no antibonding build-up at the TS beyond the straight R → P reference.

The tables add the per-bond detail: `bond_table` (`dP`, `dT`, `ratio` = progress of that bond, `weight`, contribution, forming/breaking), `class_table` ($`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ contribution per bond), `antibonding_table` (antibonding magnitudes at R, TS, P and the pattern class of each pair).

---

## 5. Concepts and definitions

All matrices have zero diagonal. $`B_{\mathrm{R}}`$, $`B_{\mathrm{TS}}`$ and $`B_{\mathrm{P}}`$ are bond-order matrices of any definition (for MBS populations, the condensed off-diagonal elements $`\times 2`$). The change at the transition state is $`dT = B_{\mathrm{TS}} - B_{\mathrm{R}}`$ and the change at the product is $`dP = B_{\mathrm{P}} - B_{\mathrm{R}}`$. Sums run over atom pairs $`ij`$.

**Progress, $`n_{\mathrm{TS}}`$.**

```math
n_{\mathrm{TS}} = \frac{\sum_{ij} dT_{ij} dP_{ij}}{\sum_{ij} dP_{ij}^{2}}
```

This is the projection of the TS change on the reaction direction. $`n_{\mathrm{TS}} = 0`$ means $`B_{\mathrm{TS}} = B_{\mathrm{R}}`$, and $`n_{\mathrm{TS}} = 1`$ means $`B_{\mathrm{TS}} = B_{\mathrm{P}}`$. Each bond has a contribution, a weight and a ratio:

```math
c_{ij} = \frac{dT_{ij} dP_{ij}}{\sum_{kl} dP_{kl}^{2}}, \qquad w_{ij} = \frac{dP_{ij}^{2}}{\sum_{kl} dP_{kl}^{2}}, \qquad r_{ij} = \frac{dT_{ij}}{dP_{ij}}
```

The contributions sum to $`n_{\mathrm{TS}}`$ and the weights sum to 1. The ratio $`r_{ij}`$ is the progress of that one bond, and $`n_{\mathrm{TS}} = \sum_{ij} w_{ij} r_{ij}`$ is the weighted mean of the ratios.

The per-bond progress ratio was introduced by Moyano, Pericàs and Valentí [15] with Wiberg bond indices from semiempirical calculations. They averaged it into a degree of advancement of the transition state and defined an asynchronicity from the scatter of the per-bond values. SynchroTS weights each bond by its share of the total change, accepts any bond-order definition, and separates $`\sigma`$ from $`\pi`$ and bonding from antibonding contributions.

**Forming and breaking.**
Pairs with $`dP_{ij} > 0`$ are forming (bond order increases, including bond-order increases of existing bonds such as C=C → C≡C), and pairs with $`dP_{ij} < 0`$ are breaking. `forming` and `breaking` in the bonding channel are the sums of the contributions over each set and add to $`n_{\mathrm{TS}}`$. Each set has its own progress, the weighted mean of the ratios inside the set:

```math
n_{\mathrm{form}} = \frac{\sum_{dP_{ij}>0} dT_{ij} dP_{ij}}{\sum_{dP_{ij}>0} dP_{ij}^{2}}, \qquad n_{\mathrm{break}} = \frac{\sum_{dP_{ij}<0} dT_{ij} dP_{ij}}{\sum_{dP_{ij}<0} dP_{ij}^{2}}
```

With $`w_{\mathrm{f}}`$ and $`w_{\mathrm{b}}`$ the weight shares of the two sets, $`n_{\mathrm{TS}} = w_{\mathrm{f}} n_{\mathrm{form}} + w_{\mathrm{b}} n_{\mathrm{break}}`$.

**Forming–breaking imbalance** is $`n_{\mathrm{break}} - n_{\mathrm{form}}`$ (`fb_imbalance`). Positive: the bonds being broken are further along than the bonds being formed (dissociative TS). Negative: associative. Zero: both sets at the same fraction. Undefined when one set is empty. Releases before 0.16 called this number "asynchronicity"; the result still carries it under that key. The name changed because "asynchronicity" has meant the scatter of the per-bond progress since the 1989 paper [15], and in pericyclic chemistry it means two forming bonds of unequal length.

**The 1989 measures.** For comparison, `imbalance()` also returns the two measures of Moyano, Pericàs and Valentí [15] over the $`n`$ bonds that carry at least 1 % of the change (`mpv`):

```math
\delta B_{\mathrm{av}} = \frac{1}{n}\sum_{i} r_{i}, \qquad A = \frac{1}{2n-2}\sum_{i}\frac{\left|r_{i} - \delta B_{\mathrm{av}}\right|}{\delta B_{\mathrm{av}}}
```

$`\delta B_{\mathrm{av}}`$ is their degree of advancement and $`A`$ their absolute asynchronicity (0 when all bonds are in step). The 1989 paper chooses the bonds "directly involved" by hand; here the weight threshold chooses them. $`n_{\mathrm{TS}}`$ differs from $`\delta B_{\mathrm{av}}`$ by its weights: for vinylidene → acetylene in the example report the per-bond progress is 0.83, 0.51 and 0.21, which gives $`\delta B_{\mathrm{av}} = 0.52`$, $`A = 0.30`$ and $`n_{\mathrm{TS}} = 0.55`$.

**Per-bond spread.**

```math
\mathrm{spread} = \sqrt{\sum_{ij} w_{ij}\left(r_{ij} - n_{\mathrm{TS}}\right)^{2}}
```

This is the weighted standard deviation of the per-bond progress ratios. It is computed as $`\sqrt{\sum_{ij}(dT_{ij} - n_{\mathrm{TS}}dP_{ij})^{2} / \sum_{ij} dP_{ij}^{2}}`$, the same number, so that a pair whose bond order moves at the transition state and returns ($`dP_{ij} = 0`$, where $`r_{ij}`$ is undefined) still counts, and the value does not depend on how many decimals the bond orders were stored with. It is zero when every bond is at the same fraction of its change (in step) and large when some bonds are nearly done and others barely started. `leading` and `lagging` are the significant bonds (weight $`\geq`$ 1 %) with the largest and smallest ratios.

**Symmetry split.** MinPop resolves $`B = B_{\sigma} + B_{\pi} + B_{\delta} + B_{\phi}`$ at every geometry ($`\sigma`$: $`|m| = 0`$, $`\pi`$: 1, $`\delta`$: 2, $`\phi`$: 3 in the local diatomic frame; $`\phi`$ requires f functions on both atoms). Because $`dT = \sum_{c} dT_{c}`$, the additive split is exact:

```math
n_{\mathrm{TS},c} = \frac{\sum_{ij} dT_{c,ij} dP_{ij}}{\sum_{ij} dP_{ij}^{2}}, \qquad n_{\mathrm{TS}} = n_{\mathrm{TS},\sigma} + n_{\mathrm{TS},\pi} + n_{\mathrm{TS},\delta} + n_{\mathrm{TS},\phi}
```

Every class is projected on the same direction $`dP`$, which is what makes the parts add. A negative class means its bonding moves against the overall direction at the TS.

**Own progress of a class.**

```math
n_{c} = \frac{\sum_{ij} dT_{c,ij} dP_{c,ij}}{\sum_{ij} dP_{c,ij}^{2}}
```

This is the class projected on its own product change (printed as `own_progress`; $`n_{\sigma}`$ and $`n_{\pi}`$ in the report). It is not additive. It is the pace of that class; the additive part $`n_{\mathrm{TS},c}`$ is its share. `analyze_by_class` runs the entire analysis (bonding, antibonding, imbalance, balance test) on each class's matrices, so the class also gets its own forming/breaking split, forming–breaking imbalance and leading/lagging bonds; its $`n_{\mathrm{TS}}`$ there equals $`n_{c}`$.

**Antibonding channel.** Negative bond orders are antibonding. At each state X, $`m_{\mathrm{X}} = \max(-B_{\mathrm{X}}, 0)`$; the reference is the straight line $`B_{\mathrm{R}} + n_{\mathrm{TS}} dP`$, with antibonding magnitude $`m_{\mathrm{lin}}`$.

```math
a_{\mathrm{excess}} = \frac{\sum_{ij} \left(m_{\mathrm{TS},ij} - m_{\mathrm{lin},ij}\right)}{\sum_{ij} \left|dP_{ij}\right|}
```

This measures antibonding at the TS beyond what the linear path gives; it vanishes identically when the TS lies on the line. Every pair is classified: `becomes_antibonding`, `loses_antibonding`, `persistent_antibonding`, `transient_antibonding` (near zero at R and P, antibonding at the TS, negligible weight), `transient_any`.

**Bond orders from MBS matrices.** The MBS condensed-to-atoms matrix holds shared electron populations; its off-diagonal elements $`\times 2`$ are the bond orders used here (`factor=2.0`, Gaussian MinPop convention). The diagonal (gross atomic populations) is dropped.

---

## 6. Balance and Hammond's postulate

SynchroTS asks two separate questions about a transition state. Releases before 0.16 answered both with one line, which read as "Hammond's postulate is violated" whenever the channels differed. They are now reported apart.

**Question 1: are the bonding changes in step? (the balance test, bond orders only.)** `imbalance()` measures the own progress of several channels: the forming set, the breaking set, and each symmetry class when MinPop class matrices are present. `hammond_bond_order()` (also available as `balance_test()`) takes their range (largest minus smallest) and the per-bond spread.

- **`range` $`\leq`$ `tol` and `spread` $`\leq`$ `tol`** (default `tol = 0.10`): verdict **balanced**. The channels agree, and $`n_{\mathrm{TS}}`$ is one position that every channel and bond shares.
- **`range` $`>`$ `tol`**: verdict **imbalanced**, `reason = "channels"`. The channels sit at different positions, and $`n_{\mathrm{TS}}`$ is their weighted mean. Whatever single position is chosen, at least one channel is half of `range` away (`half_range`). The early and late channels are named.
- **`range` $`\leq`$ `tol` but `spread` $`>`$ `tol`**: verdict **imbalanced**, `reason = "bonds"`. The channels agree, and the imbalance is between individual bonds inside them. The report gives the least and most advanced bond.

**Question 2: does the position follow Hammond's postulate? (needs energies.)** The postulate [4] relates the position of the transition state to the reaction energy: early for an exothermic step, late for an endothermic one. The Leffler coefficient $`\alpha`$ from Marcus theory puts a number on that position (§6b). The Hammond–Leffler test compares $`n_{\mathrm{TS}}`$ with $`\alpha`$ and passes when they agree within the tolerance. Without energies the test is not made, and the report says so.

**The two answers are independent.** An imbalanced transition state can pass the Hammond–Leffler test, and many do. In the example reports the Cope rearrangement of 1,5-hexadiene is imbalanced (breaking 0.56, forming 0.44) with $`n_{\mathrm{TS}} = \alpha = 0.50`$, and both isoprene + maleic anhydride Diels–Alder reactions are imbalanced with $`n_{\mathrm{TS}}`$ within 0.10 of $`\alpha`$. Vinylidene is imbalanced and does not pass ($`n_{\mathrm{TS}} = 0.55`$, $`\alpha = 0.21`$). Imbalance is Bernasconi's nonperfect synchronization [8]: the reaction coordinate is several coordinates moving at different rates.

Moyano, Pericàs and Valentí [15] already related the average bond-index progress to the Hammond postulate for one reaction family. SynchroTS adds the comparison with the Leffler coefficient (§6b) and a test of whether one position describes all channels.

**Vinylidene as the worked case.** In the example report (RHF/cc-pVTZ wave function, STO-3G projection, ωB97M-V geometries) the channels span 0.49 ($`\pi`$ 0.34, forming 0.40, $`\sigma`$ 0.64, breaking 0.83). The migrating hydrogen is 83 % detached from one carbon and 51 % attached to the other, while the C–C $`\pi`$ bond that becomes the triple bond is 34 % formed. $`n_{\mathrm{TS}} = 0.55`$ averages them. The C–C bond itself is 21 % of the way from double to triple, equal to $`\alpha`$.

**Identity reactions.** When reactant and product are the same species with the atoms relabeled (the same sorted bond orders and the same bond graph, element by element), a symmetric transition state must sit at $`n_{\mathrm{TS}} = 0.50`$ with $`n_{\mathrm{form}} + n_{\mathrm{break}} = 1`$. `identity_check()` tests this, and the report shows a warning when it fails. A failure means the structure given as the transition state is not the symmetric saddle point. Either the reaction is stepwise at that level, and the structure is one of a mirror pair of saddle points with an intermediate between them (the 2,5-dicyano Cope example of §3d), or the structure is a path point next to the saddle or a wrong structure. An IRC from the structure and an optimization of the symmetric midpoint tell these apart.

**Choosing `tol`.** 0.10 is a reasonable default: MinPop bond orders are reproducible to about 0.01 across references and basis sets, and bond-order progress ratios of two bonds that move in step (an SN2 at carbon, for instance) typically agree to a few hundredths. Lower it for very clean systems, raise it for noisy ones; the `range` and `spread` values are reported so the verdict can be re-read at any threshold.

---

## 6b. Optional: the Leffler coefficient from Marcus theory

Everything above uses bond orders only. When reaction energies and barriers are available (for example DLPNO-CCSD(T) single points), `synchrots.leffler` gives the energy-based transition-state position (the Leffler coefficient [5]), which is the one quantity the bond-order flag cannot provide: which channel the energy follows.

Marcus [6] relates the barrier to the reaction energy through an intrinsic barrier $`\Delta E^{\ddagger}_{0}`$ (the barrier the reaction would have if it were thermoneutral):

```math
\Delta E^{\ddagger} = \Delta E^{\ddagger}_{0} + \frac{\Delta E}{2} + \frac{\Delta E^{2}}{16 \Delta E^{\ddagger}_{0}} \qquad (1)
```

With $`\Delta E = E_{\mathrm{P}} - E_{\mathrm{R}}`$ and $`\Delta E^{\ddagger} = E_{\mathrm{TS}} - E_{\mathrm{R}}`$ known, (1) is a quadratic in $`\Delta E^{\ddagger}_{0}`$:

```math
\Delta E^{\ddagger}_{0} = \frac{1}{2}\left[\left(\Delta E^{\ddagger} - \frac{\Delta E}{2}\right) \pm \sqrt{\left(\Delta E^{\ddagger} - \frac{\Delta E}{2}\right)^{2} - \frac{\Delta E^{2}}{4}}\right] \qquad (2)
```

The physical root is the one in the normal region, $`|\Delta E| \leq 4 \Delta E^{\ddagger}_{0}`$. The Leffler coefficient is the slope of the barrier with respect to the reaction energy at fixed intrinsic barrier, which is also the position of the crossing of the two Marcus parabolas:

```math
\alpha = \frac{\partial \Delta E^{\ddagger}}{\partial \Delta E} = \frac{1}{2} + \frac{\Delta E}{8 \Delta E^{\ddagger}_{0}} \qquad (3)
```

$`\alpha = 0.5`$ for a thermoneutral reaction, $`\alpha < 0.5`$ for exothermic (early transition state), $`\alpha > 0.5`$ for endothermic (late). This is Hammond's postulate as a number. Outside the normal region (the Marcus inverted region) $`\alpha`$ leaves $`[0, 1]`$ and the single-reaction estimate should not be used.

```python
a = synchrots.leffler_alpha(dE, dE_act, unit="hartree")          # scalars or arrays; 'kcal', 'ev', 'kj' too
a["alpha"], a["dE0_kcal"], a["region"]

df = synchrots.alpha_table(dE_array, dE_act_array, ids=reaction_ids, unit="hartree")   # a dataset at once

res = synchrots.analyze_reaction("R.out", "TS.out", "P.out")
synchrots.compare_with_alpha(res, a["alpha"])    # n_TS vs alpha; which channel the energy follows
```

**Energetics tables.** A CSV with the columns `rxn`, `method`, `reaction_energy_eV`, `forward_barrier_eV`, `reverse_barrier_eV`, `barrier_top_point` and `flag` (`ok`, or `TS_NOT_MAX` when the TS is not the maximum of the path) is read directly. `examples/data/energetics/example_energetics_eV.csv` shows the format with illustrative numbers (not computed data):

```python
df  = synchrots.leffler_from_csv("example_energetics_eV.csv")                         # all methods, forward
df  = synchrots.leffler_from_csv(path, method="CCSD(T)/CBS [PBE] CPS(6/7)", direction="reverse")
piv = synchrots.alpha_pivot(df)                                                          # reactions x methods
```

or from the shell, `synchrots-leffler example_energetics_eV.csv -o alpha.csv --pivot alpha_by_method.csv` (`-m METHOD` to select, `-d reverse`, `--keep-flagged`). Rows flagged `TS_NOT_MAX` are dropped by default. For the reverse direction the reaction energy changes sign and the reverse barrier is used; the intrinsic barrier is the same and $`\alpha_{\mathrm{r}} = 1 - \alpha_{\mathrm{f}}`$, which the tests check. The reverse barrier is $`\Delta E^{\ddagger}_{\mathrm{r}} = \Delta E^{\ddagger}_{\mathrm{f}} - \Delta E`$, so it differs from the forward one unless the reaction is thermoneutral.

For the vinylidene example report (ωB97M-V/def2-TZVP energies): $`\Delta E = -41.8`$, $`\Delta E^{\ddagger} = 3.1`$ and $`\Delta E^{\ddagger}_{0} = 17.8`$ kcal/mol, and $`\alpha = 0.21`$. $`n_{\mathrm{TS}} = 0.55`$ is later than $`\alpha`$ by 0.34; of the channels, $`\pi`$ (0.34) is closest to $`\alpha`$ and the breaking set (0.83) farthest. So the energy follows the C–C $`\pi`$ coordinate and the hydrogen shift carries the deviation, which is what the bond-order flag suspected but could not decide. For the three Cope rearrangements, which are thermoneutral or nearly so, $`\alpha = 0.50`$; $`n_{\mathrm{TS}}`$ agrees with it for the parent (0.50) and the tetracyano case (0.49) and is later for the 2,5-dicyano case (0.65).

Two cautions. The relation assumes the Marcus parabolic model; for reactions with $`\Delta E^{\ddagger}`$ close to zero or $`|\Delta E|`$ near $`4 \Delta E^{\ddagger}_{0}`$ the root is sensitive to the energies. And $`\alpha`$ from a single reaction is a model estimate; the classical Leffler $`\alpha`$ is the slope $`d\Delta E^{\ddagger}/d\Delta E`$ over a reaction series, which the dataset form of `alpha_table` makes easy to fit as a check.

## 7. Input files and other bond orders

| Source | What SynchroTS reads | Requirements |
|---|---|---|
| Gaussian log | `MBS Condensed to atoms (all electrons)` (from `Pop=(Full) IOp(6/27=122)`), geometry for labels | Plain text or `.bz2`; Link1 multi-job files are split and the last job used |
| MinPop report | the same block; with `-symmetry`, the `MBS σ/π/δ/φ Condensed to atoms (all electrons)` blocks and their spin-density counterparts; atom labels from the matrix rows; Mulliken charges and spins | Any MinPop driver (`minpop-rohf/uhf/rks/uks/gvbpp`). Use `-symmetry` to get the class analysis |

The three files of a reaction must have the same atoms in the same order. SynchroTS refuses to mix a Gaussian log with MinPop reports in one reaction.

**Other bond orders.** The analysis works on any three $`(N, N)`$ matrices, so every bond order below goes through the same code and gets $`n_{\mathrm{TS}}`$, the per-bond contributions, the imbalance and the Hammond test. What they do not carry is the $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ decomposition, which MinPop provides; you can also pass your own class matrices to `analyze_matrices(..., cls=...)`.

| Bond order | Reader | Input |
|---|---|---|
| Pauling [9], $`n = \exp[(D_{1} - D)/b]`$ | `pauling_from_xyz(path)` (built in, `synchrots.pauling`) | `.xyz` geometry (H, C, N, O, F, S, Cl, Br) |
| Wiberg [10] (NBO, NAO basis [12]) | `wiberg_from_gaussian(path_or_text)` | Gaussian output with `Pop=NBO` |
| Mayer [11] | `mayer_from_gaussian(path_or_text)` | Gaussian output with `Pop=(Full) IOp(6/27=122)` |
| ReaxFF [14] | `reaxff_from_lammps(path)` | LAMMPS `fix reaxff/bonds` file (last frame by default) |
| any saved matrix | `load_matrix(path, key=None, index=None)` | `.npy`, `.npz`, `.csv`, `.txt`, `.json`, `.h5` |

```python
R, T, P, labels = synchrots.load_three("R.xyz", "TS.xyz", "P.xyz", kind="pauling")
res = synchrots.analyze_matrices(R, T, P, labels)      # or synchrots.analyze_files(..., kind="pauling")
synchrots.summary(res)
```

These readers return bond orders directly; only MBS condensed populations are doubled (`factor=2`). On vinylidene (the PBE/6-31G* example data), Pauling bond orders give $`n_{\mathrm{TS}} = 0.54`$ with a channel range of only 0.12: a distance-based bond order places the C–C bond 42 % of the way from double to triple and cannot see that the $`\pi`$ population is at 17 %, so the imbalance that MinPop resolves is largely invisible to it (`examples/run_vinylidene_example.py` prints both).

---

## 8. API reference

### `synchrots.gaussian`

| Function | Does |
|---|---|
| `read_output(path)` | Read a Gaussian output file. Plain text; `.bz2` also accepted. |
| `split_jobs(text)` | Split a Link1 multi-job output into per-job texts. |
| `parse_mbs_condensed(text, occurrence=-1)` | Extract the `MBS Condensed to atoms` matrix as a full symmetric `(N, N)` array. Returns `None` if absent. Also works on MinPop reports. |
| `mbs_bond_orders(mbs, factor=2.0)` | Bond orders: off-diagonals $`\times`$ `factor`, diagonal zero. |
| `parse_geometry(text)` | `(atomic_numbers, symbols, coordinates)` from the last orientation block. |
| `load_bond_orders(path, factor=2.0, job=-1, occurrence=-1)` | File path to `(bond_order_matrix, labels, atomic_numbers)`. |

### `synchrots.minpop`

| Function | Does |
|---|---|
| `is_minpop_output(text)` | True for a MinPop report. |
| `load_minpop(path, factor=2.0)` | `bo`, `labels` (from the matrix rows), `numbers`, `classes` (`{'sigma','pi','delta','phi'} -> (N, N)` bond-order matrices, or `None` without `-symmetry`), `spin_classes`, `charges`, `spins`, `mbs`. |
| `parse_labels(text)` | `['O1', 'H2', ...]`. |
| `parse_symmetry_matrices(text, spin=False)` | The class matrices as printed (condensed, unscaled); an empty class is all zeros. |
| `parse_charges(text)` | Mulliken charges and spin populations. |

### `synchrots.sources`

| Function | Does |
|---|---|
| `pauling_from_xyz(path, bonds=None, scale=1.25)` | `(matrix, labels)`; bonded pairs detected from covalent radii or given. |
| `wiberg_from_gaussian(text_or_path, occurrence=-1, total=True)` | `(matrix, labels)` from the NBO Wiberg block, or `(None, None)`. An open-shell output prints three matrices per job (total density, alpha spin, beta spin); by default only the total-density ones count, and `total=False` counts every matrix as printed. For a closed-shell ROHF job, Gaussian gives NBO the alpha density only (NBO prints "Computed number of electrons N/2 does not match expected value of N"); the printed matrix is then a quarter of the total-density one and is returned multiplied by 4. |
| `mayer_from_gaussian(text_or_path, occurrence=-1)` | `(matrix, valencies)`; the block's diagonal is the atomic valency. |
| `reaxff_from_lammps(path, natoms=None, frame=-1)` | `(matrix, types)` from a LAMMPS bonds file. |
| `load_matrix(path, key=None, index=None)` | Square matrix from npy/npz/csv/txt/json/h5; diagonal zeroed, symmetrized. |
| `load_three(R, TS, P, kind=...)` | The three matrices of a reaction from one source kind, with labels when the reader provides them. |

### `synchrots.leffler` (optional, needs energies)

| Function | Does |
|---|---|
| `intrinsic_barrier(dE, dE_act, unit)` | Marcus intrinsic barrier from eq. (2), with the region (`normal`, `inverted`, `none`). Vectorized. |
| `leffler_alpha(dE, dE_act, unit="kcal")` | `alpha` (clipped to $`[0, 1]`$), `alpha_raw`, `dE0_kcal`, `region`; NaN where no barrier exists. Vectorized. |
| `alpha_table(dE, dE_act, ids, unit)` | DataFrame for a dataset of reactions. |
| `compare_with_alpha(res, alpha, tol=0.1)` | $`n_{\mathrm{TS}}`$ vs alpha, the channel the energy follows (`controlling`) and the one carrying the deviation. |
| `leffler_from_csv(path, method=None, direction="forward", drop_flagged=True, unit="ev")` | Long table (`rxn`, `method`, `dE`, `dE_act`, `dE0`, `region`, `alpha`, `direction`, `flag`) from an energetics CSV. |
| `alpha_pivot(df)` | Reactions $`\times`$ methods table of alpha. |
| `synchrots-leffler` (command line) | The same from the shell; writes long and pivot CSVs. |

### `synchrots.decompose`

Releases before 0.14.0 spelled four functions `analyse_...`. Those names still work and point to `analyze_reaction`, `analyze_matrices`, `analyze_files` and `analyze_by_class`.

| Function | Does |
|---|---|
| `bonding(BO_R, BO_TS, BO_P)` (alias `decompose`) | `n_ts`, `contrib` (sums to `n_ts`), `weight` (sums to 1), `ratio`, `dT`, `dP`, `per_atom`, `forming`, `breaking`, `w_forming`, `w_breaking`. |
| `bond_table(res, labels, min_weight=1e-3)` | Per-bond DataFrame; `contrib` sums to `n_ts`. |
| `bonding_by_class(BO_R, BO_TS, BO_P, cls_R, cls_TS, cls_P=None)` | Additive symmetry split: `n_class` (sums to `n_ts`), `share`, per-class `contrib`, `dT_class`, `own_progress`, `residual` (max deviation of $`\sigma`$+$`\pi`$+$`\delta`$+$`\phi`$ from the total at the TS). |
| `class_table(res_cls, labels, min_abs=1e-3)` | Per-bond $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ contributions; class columns sum to `n_TS,c`, `total` to `n_TS`. |
| `analyze_by_class(cls_R, cls_TS, cls_P)` | Each class as a reaction of its own: `{cls: {'bonding', 'anti', 'imbalance', 'hammond'}}`. Classes with no product change are skipped. |
| `class_summary(res)` | Print the per-class analysis. |
| `imbalance(BO_R, BO_TS, BO_P, cls=None, min_weight=1e-2)` | `spread`, `ratio`, `weight`, `n_forming_own`, `n_breaking_own`, `fb_imbalance` (also under its old name `asynchronicity`), `leading`, `lagging`, `bonds`, `class_own`, `class_form_own`, `class_break_own`, `mpv`. |
| `mpv_measures(progress)` | The 1989 measures [15] from a list of per-bond progress values: `advancement`, `asynchronicity`, `n_bonds`. |
| `identity_check(BO_R, BO_TS, BO_P, tol=0.02, tol_n=0.03, elements=None)` | `identity`, `n_ts`, `sum`, `ok`, `message`: is an identity reaction's transition state symmetric? |
| `hammond_bond_order(im, tol=0.10)` (alias `balance_test`) | The balance test: `channels`, `range`, `half_range` (= range/2; also under its old name `violation`), `verdict` (`balanced` / `imbalanced`; `balanced` was `synchronous` before 0.16), `reason` (`channels` / `bonds` / `None`), `tol`, `early`, `late`. |
| `imbalance_report(res)` | Text report of the imbalance and the balance test. |
| `antibonding(BO_R, BO_TS, BO_P, n_ts=None, zero_tol=2e-2, min_anti=2e-2, w_frac=1e-2)` | `a_excess`, per-pair `excess`, `m_R/m_TS/m_P`, `a_R/a_TS/a_P`, `crossing`, `crossed_early`, `classes`, `patterns`, `a_progress`. |
| `antibonding_table(res, BO_R, BO_TS, BO_P, labels, min_abs=1e-4)` | Per-pair antibonding DataFrame; `excess` sums to `a_excess`. |
| `analyze_matrices(BO_R, BO_TS, BO_P, labels=None, cls=None, **kw)` | The full analysis on three matrices from any source; same return dict as `analyze_reaction`. |
| `analyze_files(path_R, path_TS, path_P, kind="matrix")` | `load_three` + `analyze_matrices` for one source kind. |
| `analyze_reaction(path_R, path_TS, path_P, factor=2.0, labels=None, **kw)` | Everything in one call. Returns `labels`, `BO_R`, `BO_TS`, `BO_P`, `bonding`, `anti`, `source` (`gaussian` / `minpop`), `classes` (additive split or `None`), `class_analysis` (per-class results, `{}` without class matrices), `imbalance`, `hammond`. `**kw` goes to `antibonding`. |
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
synchrots/
  gaussian.py     Gaussian output reader, MBS matrix extraction
  minpop.py       MinPop report reader: total and sigma/pi/delta/phi matrices, charges, spins
  report.py       synchrots-report: the interactive HTML report of a pathway
  pauling.py      Pauling bond orders from a geometry
  leffler.py      optional: Leffler alpha from Marcus theory (needs energies), comparison with n_TS
  sources.py      other bond orders: Pauling (xyz), Wiberg and Mayer (Gaussian), ReaxFF (LAMMPS),
                  saved matrices (npy/csv/json/h5)
  decompose.py    n_TS; bonding, antibonding, symmetry-resolved and per-class analysis;
                  imbalance and the bond-order Hammond test; analyze_reaction, summary
examples/
  run_example.py              Gaussian logs (synthetic model data)
  run_minpop_example.py       MinPop reports, SN2 model: symmetry split, imbalance
  run_vinylidene_example.py   vinylidene -> acetylene, ROHF and PBE: the full analysis
  data/                       sn2_{R,TS,P}.log (synthetic), minpop/, vinylidene/ (with nts_analysis.txt),
                              energetics/ (example_energetics_eV.csv, illustrative numbers)
  reports/                    eight example reports (vinylidene, three Cope rearrangements, one of
                              them at two geometry levels, three Diels-Alder reactions) as HTML,
                              PDF and Markdown
tests/
  test_synchrots.py               56 tests: parsing, identities, synthetic cases, vinylidene verdicts
```

```bash
python -m pytest tests/ -q
```

**Adding a reader for another program.** Return a full symmetric `(N, N)` bond-order matrix (diagonal values are ignored), labels, and optionally a `{class: matrix}` dict for the symmetry split. Feed the matrices to `bonding`, `antibonding`, `imbalance`, `bonding_by_class`, `analyze_by_class`; or add a branch in `analyze_reaction` beside the MinPop one, keyed on a detection function, so the file type is recognized automatically.

**Invariants the tests enforce.** Contributions sum to $`n_{\mathrm{TS}}`$; weights sum to 1; forming + breaking $`= n_{\mathrm{TS}}`$; the $`\sigma`$, $`\pi`$, $`\delta`$ and $`\phi`$ contributions sum to the total contributions and the $`n_{\mathrm{TS},c}`$ to $`n_{\mathrm{TS}}`$; a TS on the straight R → P line gives $`a_{\mathrm{excess}} = 0`$, zero spread and a synchronous verdict; a class's own $`n_{\mathrm{TS}}`$ equals its `own_progress`; mixed file sources are rejected.

---

## 10. Credits and how to cite

SynchroTS was written by Chinmay V. Mhatre, Barbaro Zulueta and John A. Keith (University of Pittsburgh). See `AUTHORS.md`.

The code is open source under the MIT license: use it, change it and build on it. If you use SynchroTS, or a program derived from it, in published work, please cite it:

```bibtex
@software{synchrots,
  author  = {Mhatre, Chinmay V. and Zulueta, Barbaro and Keith, John A.},
  title   = {{SynchroTS}: Transition-State Progress and Synchronicity from Bond Orders},
  year    = {2026},
  version = {0.16.7},
  url     = {https://github.com/keithgroup/synchrots}
}
```

**MinPop.** Results that rest on MinPop populations should also cite MinPop [1] and the papers that define the minimal-basis population analysis [2, 3]:

```bibtex
@software{minpop,
  author = {Zulueta, Barbaro},
  title  = {{MinPop}: Minimal Basis Set Population Analysis},
  url    = {https://github.com/keithgroup/minpop}
}
```

GitHub shows the same reference under "Cite this repository" (from `CITATION.cff`). A modified version should keep the copyright notice (the license requires it) and carry a line such as "based on SynchroTS (Mhatre, Zulueta, Keith)" in its README.

---

## 11. References

1. Zulueta, B. *MinPop: Minimal Basis Set Population Analysis*. [github.com/keithgroup/minpop](https://github.com/keithgroup/minpop)
2. Montgomery Jr., J. A.; Frisch, M. J.; Ochterski, J. W.; Petersson, G. A. *J. Chem. Phys.* **1999**, *110*, 2822. [10.1063/1.477924](https://doi.org/10.1063/1.477924)
3. Montgomery Jr., J. A.; Frisch, M. J.; Ochterski, J. W.; Petersson, G. A. *J. Chem. Phys.* **2000**, *112*, 6532. [10.1063/1.481224](https://doi.org/10.1063/1.481224)
4. Hammond, G. S. A Correlation of Reaction Rates. *J. Am. Chem. Soc.* **1955**, *77*, 334–338. [10.1021/ja01607a027](https://doi.org/10.1021/ja01607a027)
5. Leffler's relation. *IUPAC Compendium of Chemical Terminology* (Gold Book). [10.1351/goldbook.08183](https://doi.org/10.1351/goldbook.08183)
6. Marcus, R. A. Theoretical relations among rate constants, barriers, and Brønsted slopes of chemical reactions. *J. Phys. Chem.* **1968**.
7. More O'Ferrall, R. A. Relationships between E2 and E1cB mechanisms of β-elimination. *J. Chem. Soc. B* **1970**, 274–277. [10.1039/J29700000274](https://doi.org/10.1039/J29700000274)
8. Bernasconi, C. F. The principle of nonperfect synchronization: recent developments. *Adv. Phys. Org. Chem.* **2010**, *44*, 223–324. [10.1016/S0065-3160(08)44005-4](https://doi.org/10.1016/S0065-3160%2808%2944005-4)
9. Pauling, L. Atomic Radii and Interatomic Distances in Metals. *J. Am. Chem. Soc.* **1947**, *69*, 542–553.
10. Wiberg, K. B. Application of the Pople-Santry-Segal CNDO method to the cyclopropylcarbinyl and cyclobutyl cation and to bicyclobutane. *Tetrahedron* **1968**, *24*, 1083–1096. [10.1016/0040-4020(68)88057-3](https://doi.org/10.1016/0040-4020%2868%2988057-3)
11. Mayer, I. Charge, bond order and valence in the ab initio SCF theory. *Chem. Phys. Lett.* **1983**, *97*, 270–274. [10.1016/0009-2614(83)80005-0](https://doi.org/10.1016/0009-2614%2883%2980005-0)
12. Reed, A. E.; Weinstock, R. B.; Weinhold, F. Natural population analysis. *J. Chem. Phys.* **1985**, *83*, 735–746. [10.1063/1.449486](https://doi.org/10.1063/1.449486)
13. Knizia, G. Intrinsic Atomic Orbitals: An Unbiased Bridge between Quantum Theory and Chemical Concepts. *J. Chem. Theory Comput.* **2013**, *9*, 4834–4843. [10.1021/ct400687b](https://doi.org/10.1021/ct400687b)
14. van Duin, A. C. T.; Dasgupta, S.; Lorant, F.; Goddard III, W. A. ReaxFF: A Reactive Force Field for Hydrocarbons. *J. Phys. Chem. A* **2001**, *105*, 9396–9409. [10.1021/jp004368u](https://doi.org/10.1021/jp004368u)
15. Moyano, A.; Pericàs, M. A.; Valentí, E. A Theoretical Study on the Mechanism of the Thermal and the Acid-Catalyzed Decarboxylation of 2-Oxetanones (β-Lactones). *J. Org. Chem.* **1989**, *54*, 573–582. [10.1021/jo00264a014](https://doi.org/10.1021/jo00264a014)
