# Transition-state analysis from bond orders: what BOnts does now

Executive summary for collaborators. October 31, 2026. Barbaro Zulueta.

## The idea in one paragraph

A chemical reaction breaks some bonds and forms others. If we know how strong every bond is in the reactant, in the transition state and in the product, we can ask where the transition state sits between the two: has it barely left the reactant, or is it almost a product? The single number that answers this is n_TS, between 0 and 1. BOnts computes n_TS from bond-order matrices, says which bonds carry the progress, and, new in this version, says whether the bonds move together or at different rates, and whether the σ or the π part of the bonding is doing the work. All of this comes from the bond orders alone; no energies are needed.

## What was added

**1. MinPop reports as input.** BOnts used to read only Gaussian output. It now reads MinPop reports, the group's own minimal-basis population code (github.com/BLZ11/minpop), and detects the file type by itself. MinPop prints the same bond-population block as Gaussian, so the existing numbers are unchanged; what MinPop adds is the symmetry-resolved blocks.

**2. n_TS split into σ, π, δ and φ.** MinPop resolves every bond population into its symmetry parts, which sum to the total. Because n_TS is linear in the bond changes, that split carries straight through: n_TS = n_TS,σ + n_TS,π + n_TS,δ + n_TS,φ, exactly. Each part says how much of the progress is carried by that kind of bonding. A second, non-additive number per class is the class's own pace: how far the σ system has moved toward its own product, how far the π system has. The budget and the pace answer different questions and both are printed.

**3. Each symmetry class analysed as a reaction of its own.** The σ matrices alone (reactant, TS, product) go through the whole machinery: their own n_TS, their own forming and breaking bonds, their own imbalance. Likewise for π, δ, φ.

**4. Imbalance.** n_TS is an average over bonds. Two transition states can have the same n_TS while one has every bond at the same fraction of its change and the other has some bonds nearly done and others barely started. The new imbalance measures separate these: a spread (zero when all bonds move together), the progress of the forming bonds versus the breaking bonds and their difference (asynchronicity: positive means bonds break ahead of bonds forming), and the names of the leading and lagging bonds.

**5. A Hammond test from bond orders only.** Hammond's postulate, stated in bond orders, says the transition state has one position along the reaction path, so all bonding changes should be at the same fraction. BOnts checks this directly. If the forming set, the breaking set and the symmetry classes all agree within a tolerance, the verdict is "synchronous": n_TS is a single position and the postulate can hold. If they disagree, the verdict is "imbalanced": no single position exists, the postulate can hold for at most one of the coordinates, and every other one is off by at least half the disagreement. The test names the early and the late coordinates. What it does not claim is which coordinate the energy follows; that needs energies (see §7).

**6. Other bond-order definitions.** The same analysis runs on Pauling bond orders (from geometry), Wiberg indices (NBO), Mayer bond orders (Gaussian), ReaxFF bond orders (LAMMPS), or any saved matrix. These lack the symmetry resolution, which exists only for MinPop, but n_TS, imbalance and the Hammond flag work for all of them, so the dependence of the conclusions on the bond-order definition can be tested.

**7. Optional: the energy-based position (Leffler α).** When reaction energies and barriers exist, the Marcus relation gives the position of the transition state from energetics alone, α. Comparing α with the bond-order channels tells which coordinate the energy follows. This is kept in a separate module so that the core analysis stays energy-free. Details in the next section.

## Worked example: vinylidene → acetylene

H₂C=C: → HC≡CH is a 1,2-hydrogen shift: one H leaves one carbon, attaches to the other, and the C=C double bond becomes a triple bond. ROHF and PBE with 6-31G*, projected onto STO-3G, give the same picture to within 0.02:

| | value | meaning |
|---|---|---|
| n_TS | 0.52 | "halfway" on the single number |
| C1–H4 (old C–H) | 81 % broken | far along |
| C2–H4 (new C–H) | 49 % formed | about half |
| C1–C2 (double → triple) | 17 % formed, all of it π | barely started |
| n_TS,σ + n_TS,π | 0.47 + 0.05 | the progress is almost all σ, i.e. the hydrogen |
| asynchronicity | +0.45 | bond breaking far ahead of bond forming |
| Hammond flag | imbalanced; channels span 0.51; violation ≥ 0.26 | no single TS position |

So the "halfway" transition state is nothing of the kind: the hydrogen has mostly moved and the new triple bond has barely begun. This is Bernasconi's nonperfect synchronization, read off the bond orders. For comparison, Pauling (distance-based) bond orders on the same geometries give n_TS = 0.54 with almost no imbalance (range 0.12), because a shortened C–C distance looks like 42 % of a triple bond to a distance formula while the π population says 17 %. The bond-order definition matters, and the tool now makes that comparison routine.

## The Leffler coefficient from Marcus theory

With DLPNO-CCSD(T) reaction energies ΔE = E_P − E_R and barriers ΔE‡ = E_TS − E_R for the Transition1x set, the energy-based transition-state position follows from two equations.

Marcus relates the barrier to the reaction energy through an intrinsic barrier ΔE‡₀, the barrier the reaction would have if it were thermoneutral:

ΔE‡ = ΔE‡₀ + ΔE/2 + ΔE² / (16 ΔE‡₀)  (1)

Given ΔE and ΔE‡, (1) is a quadratic in ΔE‡₀:

ΔE‡₀ = [ (ΔE‡ − ΔE/2) ± √((ΔE‡ − ΔE/2)² − ΔE²/4) ] / 2  (2)

The physical root is the one in the normal region, |ΔE| ≤ 4 ΔE‡₀. The Leffler coefficient is the slope of the barrier with respect to the reaction energy at fixed intrinsic barrier, which is also where the two Marcus parabolas cross along the reaction coordinate:

α = ∂ΔE‡ / ∂ΔE = ½ + ΔE / (8 ΔE‡₀)  (3)

α = 0.5 for a thermoneutral reaction, below 0.5 for an exothermic one (early transition state), above 0.5 for an endothermic one (late). This is Hammond's postulate as a number.

The Transition1x table (`examples/data/transition1x/reaction_energetics_eV.csv`: 472 reactions, 23 methods, reaction energy and forward and reverse barriers in eV, with a flag for paths whose TS is not the maximum) is read directly: `BOnts.leffler_from_csv(path)` or `bonts-leffler path -o alpha.csv --pivot alpha_by_method.csv`. Forward α over the set runs from 0.41 to 0.87, mean 0.60, and agrees across all 23 methods to the second decimal; α for the reverse reaction is 1 − α forward.

How to get it for any dataset, in three steps:

1. For each reaction, ΔE and ΔE‡ in a consistent unit (hartree, eV, kJ/mol or kcal/mol all accepted).
2. `df = BOnts.alpha_table(dE, dE_act, ids=reaction_ids, unit="hartree")` returns ΔE‡₀, the Marcus region and α per reaction. Reactions with no barrier (ΔE‡ ≤ 0, or E_TS below E_P) get NaN; reactions in the inverted region (|ΔE| > 4 ΔE‡₀) are flagged and should be excluded from α statistics.
3. For each reaction with MinPop reports, `BOnts.compare_with_alpha(res, alpha)` sets α against n_TS and against the channel progresses, and names the channel the energy follows (closest to α) and the one carrying the deviation.

Vinylidene with PBE energies: ΔE = −43.6, ΔE‡ = 2.3 kcal/mol, ΔE‡₀ = 17.1, α = 0.18. The π channel (0.30) is nearest to α, the hydrogen (breaking set, 0.81) farthest. The energy follows the C–C π bond; the bond-order flag had said a violation was forced and this identifies where. Across Transition1x the same comparison will sort reactions into synchronous ones (α ≈ n_TS ≈ every channel), imbalanced ones where α tracks one identifiable channel, and the residue where neither description fits, which is the interesting set.

Two cautions. Equation (1) is a model; when ΔE‡ is close to zero or |ΔE| is close to 4 ΔE‡₀ the root in (2) is sensitive to the energies, and the region flag should be respected. The classical Leffler α is a slope over a reaction series, dΔE‡/dΔE; the single-reaction α from (3) is the Marcus estimate of that slope. With a dataset the two can be compared: fit ΔE‡ against ΔE within a reaction family and set the fitted slope against the mean of (3).

## Where things are

- Package: `Bonts/BOnts` (folder renamed from gnts) (readers: `gaussian.py`, `minpop.py`, `sources.py`; analysis: `decompose.py`; energies: `leffler.py`). 30 tests.
- Examples: `Bonts/examples/run_vinylidene_example.py` with the MinPop reports, geometries and full output in `examples/data/vinylidene/`; `run_minpop_example.py` for the SN2 model.
- Documentation: `Bonts/README.md`, this summary in `Bonts/docs/EXECUTIVE_SUMMARY.md`, written for both users (§1, §4) and developers (§8, §9).
- MinPop itself: github.com/BLZ11/minpop, run with `-symmetry` to get the class matrices.
