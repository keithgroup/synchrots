# cope_25diCN: MinPop bond orders, RHF/cc-pVTZ wave function (STO-3G minimal-basis projection), ωB97M-V geometries

18 atoms, 3 path points, bond orders from MinPop reports. Interactive version: [cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.50 | 0.50 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.48 | 0.48 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.52 | 0.52 |
| forming-breaking imbalance, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.04 | +0.04 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.50 | 0.50 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.50 | 0.50 |

Balanced transition state: every channel is at about the same progress, so one position describes it.

Balance says whether the bonds move together. It is not a test of Hammond's postulate, which compares n_TS with the Leffler alpha from the energies.

Hammond-Leffler test: passed. n_TS = 0.50 agrees with the Leffler alpha = 0.50 (within 0.10).

Measures of Moyano, Pericàs and Valentí (1989) over the 6 bonds with a weight of at least 1%: degree of advancement 0.50, absolute asynchronicity 0.05.

![Reactant, transition state and product](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/bond_orders.png)

## Progress map

![Progress map](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C10 | forming | +0.72 | 29% | 0.15 | 51% |
| C5-C6 | breaking | -0.72 | 29% | 0.14 | 49% |
| C1-C2 | breaking | -0.43 | 10% | 0.06 | 55% |
| C2-C5 | forming | +0.43 | 10% | 0.05 | 45% |
| C7-C10 | breaking | -0.43 | 10% | 0.06 | 55% |
| C6-C7 | forming | +0.43 | 10% | 0.05 | 45% |

## Charges along the path

![Atomic charges](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/charges.png)

## Energy along the path

![Energy profile](cope_25diCN_wb97mv_rohf_cc-pVTZ_minpop_sto3g_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| ωB97M-V/def2-TZVP | 31.6 | 31.6 | 0.0 | 31.6 | 0.50 | 0.50 |

## Text report

```
n_TS                 : 0.50
per-bond spread      : 0.07   (0 = every bond at the same progress)
channel progress     : forming 0.48  breaking 0.52  sigma 0.50  pi 0.50
f/b imbalance        : +0.04   (breaking minus forming progress)
leading bond         : C7-C10 at 0.55 (weight 0.10);  lagging bond: C6-C7 at 0.45 (weight 0.10)
balance              : balanced; the channels agree within 0.04, so n_TS = 0.50 is one position that every channel shares.
Hammond-Leffler      : not tested here; it needs energies. Compare n_TS with the Leffler alpha (synchrots.leffler).
1989 measures        : degree of advancement 0.50, absolute asynchronicity 0.05 (Moyano, Pericas, Valenti; 6 bonds)
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
