# da_isoprene_MA_endo: MinPop bond orders, RHF/cc-pVTZ wave function (STO-3G minimal-basis projection), r2SCAN-3c geometries

22 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.20 | 0.80 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.17 | 0.73 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.27 | 0.83 |
| forming-breaking imbalance, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.09 | +0.09 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.16 | 0.84 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.29 | 0.71 |

Imbalanced transition state: the bonding changes are not in step, so n_TS is a weighted mean of channels at different progress.

Balance says whether the bonds move together. It is not a test of Hammond's postulate, which compares n_TS with the Leffler alpha from the energies.

Hammond-Leffler test: passed. n_TS = 0.20 agrees with the Leffler alpha = 0.28 (within 0.10).

Measures of Moyano, Pericàs and Valentí (1989) over the 6 bonds with a weight of at least 1%: degree of advancement 0.24, absolute asynchronicity 0.15.

![Reactant, transition state and product](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C20 | forming | +0.71 | 30% | 0.05 | 17% |
| C5-C19 | forming | +0.70 | 29% | 0.04 | 13% |
| C19-C20 | breaking | -0.43 | 11% | 0.03 | 28% |
| C1-C2 | breaking | -0.41 | 10% | 0.03 | 30% |
| C4-C5 | breaking | -0.41 | 10% | 0.03 | 26% |
| C2-C4 | forming | +0.37 | 8% | 0.03 | 33% |

## Charges along the path

![Atomic charges](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](da_isoprene_MA_endo_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 8.1 | 51.1 | -43.1 | 25.0 | 0.28 | 0.72 |

## Text report

```
n_TS                 : 0.20
per-bond spread      : 0.08   (0 = every bond at the same progress)
channel progress     : forming 0.17  breaking 0.27  sigma 0.16  pi 0.29
f/b imbalance        : +0.09   (breaking minus forming progress)
leading bond         : C2-C4 at 0.33 (weight 0.08);  lagging bond: C5-C19 at 0.13 (weight 0.29)
balance              : imbalanced; channels span 0.13 (sigma 0.16 to pi 0.29). n_TS = 0.20 is their weighted mean; at least one channel is 0.07 away from any single position.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha (synchrots.leffler).
1989 measures        : degree of advancement 0.24, absolute asynchronicity 0.15 (Moyano, Pericas, Valenti; 6 bonds)
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
