# SN2 model reaction (synthetic data)

7 atoms, 3 path points, bond orders from MinPop reports. Interactive version: [sn2_model.html](sn2_model.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.35 | 0.65 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.35 | 0.69 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.31 | 0.65 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | -0.04 | -0.04 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.41 | 0.59 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.93 | 0.07 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](sn2_model_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](sn2_model_files/bond_orders.png)

## Progress map

![Progress map](sn2_model_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](sn2_model_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| O1-C3 | forming | +0.49 | 84% | 0.26 | 31% |
| C3-F7 | breaking | -0.12 | 5% | 0.02 | 33% |

## Charges along the path

![Atomic charges](sn2_model_files/charges.png)

## Energy along the path

![Energy profile](sn2_model_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| SCF | -97.0 | 48.1 | -145.1 | n/a | n/a | n/a |

## Text report

```
n_TS                 : 0.35
per-bond spread      : 0.18   (0 = every bond at the same progress)
channel progress     : forming 0.35  breaking 0.31  sigma 0.41  pi 0.93
asynchronicity       : -0.04   (breaking minus forming)
leading bond         : H4-F7 at 0.85 (weight 0.02);  lagging bond: O1-C3 at 0.31 (weight 0.84)
Hammond              : imbalanced; channels span 0.62 (breaking 0.31 to pi 0.93). No single TS position exists; the postulate is violated by at least 0.31 for every channel but at most one. n_TS = 0.35 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
