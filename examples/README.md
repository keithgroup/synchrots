# Examples

| Script | Data | What it shows |
|---|---|---|
| `run_example.py` | `data/sn2_{R,TS,P}.log` | Parsing Gaussian logs; bonding and antibonding channels. The logs are synthetic model files (fake energies, rounded coordinates) that exercise the parser; do not read chemistry into them. |
| `run_minpop_example.py` | `data/minpop/sn2_{R,TS,P}.out` | The same geometries analyzed from MinPop reports (ROHF/6-31+G*, STO-3G projection, `-symmetry`): auto-detection, the additive $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ split of $`n_{\mathrm{TS}}`$, imbalance. |
| `run_vinylidene_example.py` | `data/vinylidene/{rohf,pbe}_{R,TS,P}.out` | Vinylidene → acetylene (H₂C=C: → HC≡CH) with ROHF and PBE, 6-31G* → STO-3G. Full analysis: $`n_{\mathrm{TS}}`$, additive split, each class as its own reaction, imbalance, asynchronicity, the bond-order Hammond flag. `nts_analysis.txt` is the complete output for reference; the `.xyz` files are the geometries. |

Run from the repository root, e.g. `python examples/run_vinylidene_example.py`.

To analyze your own reaction: produce MinPop reports for R, TS and P with the same atom order and `-symmetry` (for the class analysis), then

```python
import synchrots
res = synchrots.analyze_reaction("R.out", "TS.out", "P.out")
synchrots.summary(res)
```
