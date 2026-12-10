# cope_25diCN: MinPop bond orders, RHF/cc-pVTZ wave function (STO-3G minimal-basis projection), r2SCAN-3c geometries

18 atoms, 13 path points, bond orders from MinPop reports. Interactive version: [cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.65 | 0.35 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.65 | 0.35 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.65 | 0.35 |
| forming-breaking imbalance, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.01 | +0.01 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.66 | 0.34 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.64 | 0.36 |

Imbalanced transition state: the channels agree, but individual bonds are at different progress (per-bond spread above the tolerance), so n_TS is their weighted mean, not a position that every bond shares.

Balance says whether the bonds move together. It is not a test of Hammond's postulate, which compares n_TS with the Leffler alpha from the energies.

Hammond-Leffler test: not passed. n_TS = 0.65 is later than the Leffler alpha = 0.50 by 0.15.

Measures of Moyano, Pericàs and Valentí (1989) over the 6 bonds with a weight of at least 1%: degree of advancement 0.64, absolute asynchronicity 0.09.

> **Check:** Identity reaction (reactant and product are the same species), but the transition state is not symmetric: n_TS = 0.65 where 0.50 is expected, and forming plus breaking progress = 1.30 where 1.00 is expected. Two causes are possible. The reaction is stepwise at this level: the structure is one of two mirror-image saddle points with an intermediate between them, and its n_TS belongs to one step. Or the structure labelled TS is not the saddle point. An IRC from it and an optimization of the symmetric midpoint tell the two apart.

![Reactant, transition state and product](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C10 | forming | +0.72 | 29% | 0.21 | 73% |
| C5-C6 | breaking | -0.72 | 29% | 0.17 | 59% |
| C1-C2 | breaking | -0.42 | 10% | 0.07 | 74% |
| C2-C5 | forming | +0.42 | 10% | 0.05 | 53% |
| C6-C7 | forming | +0.42 | 10% | 0.05 | 53% |
| C7-C10 | breaking | -0.42 | 10% | 0.07 | 74% |

## Charges along the path

![Atomic charges](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](cope_25diCN_r2scan3c_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| r2SCAN-3c | 19.0 | 19.0 | 0.0 | 19.0 | 0.50 | 0.50 |

## Text report

```
n_TS                 : 0.65
per-bond spread      : 0.11   (0 = every bond at the same progress)
channel progress     : forming 0.65  breaking 0.65  sigma 0.66  pi 0.64
f/b imbalance        : +0.01   (breaking minus forming progress)
leading bond         : C7-C10 at 0.74 (weight 0.10);  lagging bond: C6-C7 at 0.53 (weight 0.10)
balance              : imbalanced; the channels agree (they span 0.02) but the bonds do not: per-bond spread 0.11, from C6-C7 at 0.53 to C7-C10 at 0.74. n_TS = 0.65 is their weighted mean, not a position that every bond shares.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha (synchrots.leffler).
1989 measures        : degree of advancement 0.64, absolute asynchronicity 0.09 (Moyano, Pericas, Valenti; 6 bonds)
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
