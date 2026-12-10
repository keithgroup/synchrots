# Examples

| Script | Data | What it shows |
|---|---|---|
| `run_example.py` | `data/sn2_{R,TS,P}.log` | Parsing Gaussian logs; bonding and antibonding channels. The logs are synthetic model files (fake energies, rounded coordinates) that exercise the parser; do not read chemistry into them. |
| `run_minpop_example.py` | `data/minpop/sn2_{R,TS,P}.out` | The same geometries analyzed from MinPop reports (ROHF/6-31+G*, STO-3G projection, `-symmetry`): auto-detection, the additive $`\sigma`$/$`\pi`$/$`\delta`$/$`\phi`$ split of $`n_{\mathrm{TS}}`$, imbalance. |
| `run_vinylidene_example.py` | `data/vinylidene/{rohf,pbe}_{R,TS,P}.out` | Vinylidene → acetylene (H₂C=C: → HC≡CH) with ROHF and PBE, 6-31G* → STO-3G. Full analysis: $`n_{\mathrm{TS}}`$, additive split, each class as its own reaction, imbalance, asynchronicity, the bond-order Hammond flag. `nts_analysis.txt` is the complete output for reference; the `.xyz` files are the geometries. |

Run from the repository root, e.g. `python examples/run_vinylidene_example.py`.

## Reports

`reports/` holds eight finished reports as HTML (interactive; download and open in a browser), PDF and Markdown (both shown by GitHub): vinylidene → acetylene, the Cope rearrangements of 1,5-hexadiene and its 2,5-dicyano and 1,3,4,6-tetracyano derivatives, and the Diels–Alder reactions of butadiene with ethylene and of isoprene with maleic anhydride (endo and exo). All use MinPop bond orders from the STO-3G minimal-basis projection of an RHF/cc-pVTZ wave function (closed-shell molecules; the file names keep `rohf`, the program option that was run). The vinylidene report follows a 13-point path at ωB97M-V geometries (IRC points, with a relaxed scan on the flat vinylidene side). The 2,5-dicyano report at r2SCAN-3c geometries carries an identity-reaction warning because the reaction is stepwise at that level (its transition state is one of two mirror-image saddle points); the report of the same reaction at ωB97M-V geometries (reactant, transition state and product only) is the symmetric case, without the warning. The main README, section 3d, lists their numbers.

To analyze your own reaction: produce MinPop reports for R, TS and P with the same atom order and `-symmetry` (for the class analysis), then

```python
import synchrots
res = synchrots.analyze_reaction("R.out", "TS.out", "P.out")
synchrots.summary(res)
```
