# Vinylidene to acetylene (PBE/6-31G*, STO-3G projection)

4 atoms, 3 path points, bond orders from MinPop reports. Interactive version: [vinylidene_pbe.html](vinylidene_pbe.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.52 | 0.48 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.37 | 0.19 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.81 | 0.63 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.45 | +0.45 |
| $`\sigma`$ system done, $`n_{\sigma}`$ | 0.61 | 0.39 |
| $`\pi`$ system done, $`n_{\pi}`$ | 0.30 | 0.70 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](vinylidene_pbe_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](vinylidene_pbe_files/bond_orders.png)

## Progress map

![Progress map](vinylidene_pbe_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](vinylidene_pbe_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C2-H4 | forming | +0.82 | 40% | 0.20 | 49% |
| C1-H4 | breaking | -0.75 | 33% | 0.27 | 81% |
| C1-C2 | forming | +0.66 | 26% | 0.04 | 17% |

## Charges along the path

![Atomic charges](vinylidene_pbe_files/charges.png)

## Energy along the path

![Energy profile](vinylidene_pbe_files/energy.png)

| kcal/mol | $`\Delta E^{\ddagger}_{\mathrm{f}}`$ | $`\Delta E^{\ddagger}_{\mathrm{r}}`$ | $`\Delta E_{\mathrm{rxn}}`$ | $`\Delta E^{\ddagger}_{0}`$ | $`\alpha_{\mathrm{f}}`$ | $`\alpha_{\mathrm{r}}`$ |
|---|---:|---:|---:|---:|---:|---:|
| SCF | 2.3 | 45.9 | -43.6 | 17.1 | 0.18 | 0.82 |

## Text report

```
n_TS                 : 0.52
per-bond spread      : 0.25   (0 = every bond at the same progress)
channel progress     : forming 0.37  breaking 0.81  sigma 0.61  pi 0.30
asynchronicity       : +0.45   (breaking minus forming)
leading bond         : C1-H4 at 0.81 (weight 0.33);  lagging bond: C1-C2 at 0.17 (weight 0.26)
Hammond              : imbalanced; channels span 0.51 (pi 0.30 to breaking 0.81). No single TS position exists; the postulate is violated by at least 0.26 for every channel but at most one. n_TS = 0.52 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
