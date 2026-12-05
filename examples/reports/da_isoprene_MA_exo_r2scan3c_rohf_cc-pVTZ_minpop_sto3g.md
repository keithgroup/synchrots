# da_isoprene_MA_exo: MinPop, STO-3G projection, ROHF/cc-pVTZ, r2scan3c geometries

22 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.21 | 0.79 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.18 | 0.73 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.27 | 0.82 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.09 | +0.09 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.17 | 0.83 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.30 | 0.70 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C20 | forming | +0.70 | 29% | 0.05 | 18% |
| C5-C19 | forming | +0.70 | 29% | 0.04 | 14% |
| C19-C20 | breaking | -0.43 | 11% | 0.03 | 30% |
| C1-C2 | breaking | -0.42 | 10% | 0.03 | 29% |
| C4-C5 | breaking | -0.42 | 10% | 0.03 | 26% |
| C2-C4 | forming | +0.38 | 8% | 0.03 | 34% |

## Charges along the path

![Atomic charges](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](da_isoprene_MA_exo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 9.3 | 52.0 | -42.7 | 26.3 | 0.30 | 0.70 |

## Text report

```
n_TS                 : 0.21
per-bond spread      : 0.08   (0 = every bond at the same progress)
channel progress     : forming 0.18  breaking 0.27  sigma 0.17  pi 0.30
asynchronicity       : +0.09   (breaking minus forming)
leading bond         : C2-C4 at 0.34 (weight 0.08);  lagging bond: C5-C19 at 0.14 (weight 0.29)
Hammond              : imbalanced; channels span 0.13 (sigma 0.17 to pi 0.30). No single TS position exists; the postulate is violated by at least 0.07 for every channel but at most one. n_TS = 0.21 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
