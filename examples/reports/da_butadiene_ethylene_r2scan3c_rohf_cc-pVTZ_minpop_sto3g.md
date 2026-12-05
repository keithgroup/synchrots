# da_butadiene_ethylene: MinPop, STO-3G projection, ROHF/cc-pVTZ, r2scan3c geometries

16 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.21 | 0.79 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.18 | 0.74 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.26 | 0.82 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.08 | +0.08 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.16 | 0.84 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.29 | 0.71 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C12 | forming | +0.72 | 29% | 0.04 | 15% |
| C4-C11 | forming | +0.72 | 29% | 0.04 | 15% |
| C11-C12 | breaking | -0.48 | 13% | 0.03 | 26% |
| C1-C2 | breaking | -0.42 | 10% | 0.03 | 27% |
| C3-C4 | breaking | -0.42 | 10% | 0.03 | 26% |
| C2-C3 | forming | +0.37 | 8% | 0.03 | 35% |

## Charges along the path

![Atomic charges](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](da_butadiene_ethylene_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 13.7 | 56.6 | -42.9 | 31.5 | 0.33 | 0.67 |

## Text report

```
n_TS                 : 0.21
per-bond spread      : 0.07   (0 = every bond at the same progress)
channel progress     : forming 0.18  breaking 0.26  sigma 0.16  pi 0.29
asynchronicity       : +0.08   (breaking minus forming)
leading bond         : C2-C3 at 0.35 (weight 0.08);  lagging bond: C4-C11 at 0.15 (weight 0.29)
Hammond              : imbalanced; channels span 0.13 (sigma 0.16 to pi 0.29). No single TS position exists; the postulate is violated by at least 0.06 for every channel but at most one. n_TS = 0.21 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
