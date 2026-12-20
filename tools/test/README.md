# Tests of the fit pipeline

Run on lxplus, from any directory. Each script tests the current production code of this repository and of
`flashggFinalFit`; production files are only read. Output goes to `studies/pipeline_test/` (change with `TEST_OUT`), not to git.
Run them after a change of the signal, datacard, workspace or limit steps.

| Script | What it checks |
|---|---|
| `test_pipeline_mA10.sh` | `1_grand.sh` from the signal files to the limits at 10 GeV: same cards and limits as production, and a stop for wrong, missing or out-of-date inputs |
| `test_closure_ws_check.sh` | workspace check in the pseudo-data closure (`run_limits_pseudodata.sh`) with good and with wrong signal files |
| `compare_limits.sh` | expected limits from the text card, from the workspace and in production |

The wrong signal files are the ones from before the muon fix (electron and muon objects with the same names). They are read
from `studies/mu_norm_fix_20261218/work/backup/`, which is not in git; without them the first two scripts stop with exit code 2.
The signal fits and `makeDatacard.py` are not run by these tests.
