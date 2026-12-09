# cope_1346tetraCN: MinPop bond orders, RHF/cc-pVTZ wave function (STO-3G minimal-basis projection), r2SCAN-3c geometries

20 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.49 | 0.51 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.36 | 0.38 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.62 | 0.64 |
| forming-breaking imbalance, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.25 | +0.25 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.50 | 0.50 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.48 | 0.52 |

Imbalanced transition state: the bonding changes are not in step, so n_TS is a weighted mean of channels at different progress.

Balance says whether the bonds move together. It is not a test of Hammond's postulate, which compares n_TS with the Leffler alpha from the energies.

Hammond-Leffler test: passed. n_TS = 0.49 agrees with the Leffler alpha = 0.50 (within 0.10).

Measures of Moyano, Pericàs and Valentí (1989) over the 6 bonds with a weight of at least 1%: degree of advancement 0.49, absolute asynchronicity 0.22.

![Reactant, transition state and product](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C5-C8 | breaking | -0.68 | 28% | 0.23 | 83% |
| C3-C12 | forming | +0.67 | 27% | 0.04 | 15% |
| C3-C4 | breaking | -0.42 | 11% | 0.04 | 39% |
| C11-C12 | breaking | -0.42 | 11% | 0.04 | 39% |
| C8-C11 | forming | +0.42 | 10% | 0.06 | 59% |
| C4-C5 | forming | +0.42 | 10% | 0.06 | 59% |

## Charges along the path

![Atomic charges](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](cope_1346tetraCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 21.4 | 22.2 | -0.7 | 21.8 | 0.50 | 0.50 |

## Text report

```
n_TS                 : 0.49
per-bond spread      : 0.28   (0 = every bond at the same progress)
channel progress     : forming 0.36  breaking 0.62  sigma 0.50  pi 0.48
f/b imbalance        : +0.25   (breaking minus forming progress)
leading bond         : C5-C8 at 0.83 (weight 0.28);  lagging bond: C3-C12 at 0.15 (weight 0.27)
balance              : imbalanced; channels span 0.25 (forming 0.36 to breaking 0.62). n_TS = 0.49 is their weighted mean; at least one channel is 0.13 away from any single position.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha (synchrots.leffler).
1989 measures        : degree of advancement 0.49, absolute asynchronicity 0.22 (Moyano, Pericas, Valenti; 6 bonds)
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
