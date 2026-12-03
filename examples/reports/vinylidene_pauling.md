# Vinylidene to acetylene (Pauling bond orders)

4 atoms, 3 path points, bond orders from Pauling bond orders (from the geometries). Interactive version: [vinylidene_pauling.html](vinylidene_pauling.html) (download and open in a browser).

## Transition state from bond orders

| | forward | reverse |
|---|---:|---:|
| position of the TS, $`n_{\mathrm{TS}}`$ | 0.54 | 0.46 |
| forming bonds done, $`n_{\mathrm{form}}`$ | 0.50 | 0.38 |
| breaking bonds done, $`n_{\mathrm{break}}`$ | 0.62 | 0.50 |
| asynchronicity, $`n_{\mathrm{break}}`$ - $`n_{\mathrm{form}}`$ | +0.12 | +0.12 |

Imbalanced transition state: the bonding changes are not in step, so a single early-or-late label (Hammond's postulate) cannot describe it.

![Reactant, transition state and product](vinylidene_pauling_files/structures.png)

Blue: bond order rises from reactant to product. Orange: it falls. Dashed: partial bond. Numbers are bond orders.

## Bond orders along the path

![Bond orders](vinylidene_pauling_files/bond_orders.png)

## Progress map

![Progress map](vinylidene_pauling_files/progress_map.png)

## Which bonds carry the progress

![Share of each bond](vinylidene_pauling_files/bars.png)

| bond | change | $`\Delta B_{\mathrm{P}}`$ | weight | share $`c_{AB}`$ | done at the TS |
|---|---|---:|---:|---:|---:|
| C1-C2 | forming | +1.05 | 37% | 0.16 | 42% |
| C2-H4 | forming | +0.99 | 33% | 0.20 | 59% |
| C1-H4 | breaking | -0.93 | 29% | 0.18 | 62% |

## Text report

```
n_TS                 : 0.54
per-bond spread      : 0.09   (0 = every bond at the same progress)
channel progress     : forming 0.50  breaking 0.62
asynchronicity       : +0.12   (breaking minus forming)
leading bond         : C1-H4 at 0.62 (weight 0.29);  lagging bond: C1-C2 at 0.42 (weight 0.37)
Hammond              : imbalanced; channels span 0.12 (forming 0.50 to breaking 0.62). No single TS position exists; the postulate is violated by at least 0.06 for every channel but at most one. n_TS = 0.54 is their weighted mean, not a Hammond position.
```

Made with [SynchroTS](https://github.com/keithgroup/synchrots) (C. V. Mhatre, B. Zulueta, J. A. Keith).
