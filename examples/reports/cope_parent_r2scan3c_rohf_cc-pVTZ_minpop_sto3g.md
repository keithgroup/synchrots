# cope_parent: MinPop, STO-3G projection, ROHF/cc-pVTZ, r2scan3c geometries

16 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.50 | 0.50 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.44 | 0.44 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.56 | 0.56 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.12 | +0.12 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.50 | 0.50 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.50 | 0.50 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C3-C4 | breaking | -0.72 | 28% | 0.17 | 60% |
| C1-C6 | forming | +0.72 | 28% | 0.11 | 40% |
| C4-C5 | forming | +0.44 | 10% | 0.05 | 50% |
| C1-C2 | breaking | -0.44 | 10% | 0.05 | 50% |
| C5-C6 | breaking | -0.44 | 10% | 0.05 | 50% |
| C2-C3 | forming | +0.44 | 10% | 0.05 | 50% |

## Charges along the path

![Atomic charges](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](cope_parent_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 28.6 | 28.6 | 0.0 | 28.6 | 0.50 | 0.50 |

## Text report

```
n_TS                 : 0.50
per-bond spread      : 0.09   (0 = every bond at the same progress)
channel progress     : forming 0.44  breaking 0.56  sigma 0.50  pi 0.50
asynchronicity       : +0.12   (breaking minus forming)
leading bond         : C3-C4 at 0.60 (weight 0.28);  lagging bond: C1-C6 at 0.40 (weight 0.28)
Hammond              : imbalanced; channels span 0.12 (forming 0.44 to breaking 0.56). No single TS position exists; the postulate is violated by at least 0.06 for every channel but at most one. n_TS = 0.50 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
