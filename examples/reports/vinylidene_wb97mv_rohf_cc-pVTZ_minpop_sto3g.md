# vinylidene: MinPop bond orders, RHF/cc-pVTZ wave function (STO-3G minimal-basis projection), ωB97M-V geometries

4 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.55 | 0.45 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.40 | 0.17 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.83 | 0.60 |
| forming-breaking imbalance, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.43 | +0.43 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.64 | 0.36 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.34 | 0.66 |

Imbalanced transition state: the bonding changes are not in step, so n_TS is a weighted mean of channels at different progress.

Balance says whether the bonds move together. It is not a test of Hammond's postulate, which compares n_TS with the Leffler alpha from the energies.

Progress outside 0 to 100%: the breaking bonds reach 105% at path point 9. This is not an error. A progress value is a ratio of bond-order changes, and a bond order can pass its product value on the way (a broken bond that turns more antibonding than it is in the product). Read such a value as past the product value, not as a percentage done.

Hammond-Leffler test: not passed. n_TS = 0.55 is later than the Leffler alpha = 0.21 by 0.34.

Measures of Moyano, Pericàs and Valentí (1989) over the 3 bonds with a weight of at least 1%: degree of advancement 0.52, absolute asynchronicity 0.30.

![Reactant, transition state and product](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| H1-C4 | forming | +0.82 | 40% | 0.21 | 51% |
| H1-C2 | breaking | -0.77 | 35% | 0.29 | 83% |
| C2-C4 | forming | +0.65 | 25% | 0.05 | 21% |

## Charges along the path

![Atomic charges](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](vinylidene_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| ωB97M-V/def2-TZVP | 3.1 | 44.8 | -41.8 | 17.8 | 0.21 | 0.79 |

## Text report

```
n_TS                 : 0.55
per-bond spread      : 0.24   (0 = every bond at the same progress)
channel progress     : forming 0.40  breaking 0.83  sigma 0.64  pi 0.34
f/b imbalance        : +0.43   (breaking minus forming progress)
leading bond         : H1-C2 at 0.83 (weight 0.35);  lagging bond: C2-C4 at 0.21 (weight 0.25)
balance              : imbalanced; channels span 0.49 (pi 0.34 to breaking 0.83). n_TS = 0.55 is their weighted mean; at least one channel is 0.24 away from any single position.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha (synchrots.leffler).
1989 measures        : degree of advancement 0.52, absolute asynchronicity 0.30 (Moyano, Pericas, Valenti; 3 bonds)
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
