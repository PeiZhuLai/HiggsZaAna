#!/usr/bin/env bash
# Install the photon ID and electron-veto SFs measured with the EGM photon ID (Run 2 + Run 3) in this checkout.
# The TnP maps go to <era>_UL/custom_SF_raw under the names 2_merge_custom_sf.py expects; hza_phid_* and
# hza_phcsev_* are rebuilt from them and compared with the TnP maps bin by bin.
# Every other JSON under systematics/data must stay byte-identical. Dry run by default; --go writes.
set -euo pipefail
GO=0; [ "${1:-}" = "--go" ] && GO=1
D=$(cd "$(dirname "$0")/.." && pwd); H=$D/higgs_dna/systematics/data
E=${TNP_OUT:-/eos/home-p/pelai/HZa}
ERAS=(2016preVFP 2016postVFP 2017 2018 2022preEE 2022postEE 2023preBPix 2023postBPix 2024 2025 2026)
pairs=()
for era in "${ERAS[@]}"; do
  tags=("$era"); if [ "$era" = 2023postBPix ]; then tags+=("${era}Hole"); fi
  for t in "${tags[@]}"; do
    raw=$H/${era}_UL/custom_SF_raw
    for x in "" lowpt_; do n=hza_resolve_phid_egm_${x}${t}_sf
      pairs+=("$E/root_TnP_phidZee_egm/$n/$n.json|$raw/hza_resolve_phid_${x}${t}_sf.json"); done
    for r in lr9 hr9; do n=hza_resolve_phcsev_${r}_summary_${t}_sf
      pairs+=("$E/root_TnP_phcsev_egm/$n/$n.json|$raw/$n.json"); done
  done
done
echo "target: $H"
for p in "${pairs[@]}"; do
  [ -s "${p%%|*}" ] || { echo "missing source ${p%%|*}"; exit 2; }
  echo "$(stat -c %y "${p%%|*}" | cut -c1-16)  $(basename "${p%%|*}") -> ${p#*|$H/} $([ -f "${p#*|}" ] && echo '(replace)' || echo '(new)')"
done
[ "$GO" -eq 1 ] || { echo "DRY RUN: ${#pairs[@]} raw maps, 24 merged files"; exit 0; }
snap() { (cd "$H" && find . -name "*.json" -type f | sort | xargs md5sum); }
before=$(snap)
for p in "${pairs[@]}"; do mkdir -p "$(dirname "${p#*|}")"; cp "${p%%|*}" "${p#*|}"; done
set +eu; source /cvmfs/sft.cern.ch/lcg/views/LCG_107_swan/x86_64-el9-gcc13-opt/setup.sh; set -eu
python3 - "$D/scripts/2_merge_custom_sf.py" "$H" "$E" "${ERAS[@]}" <<'P'
import importlib.util, itertools, sys
from pathlib import Path
import correctionlib
spec = importlib.util.spec_from_file_location("merge", sys.argv[1]); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
base, E = Path(sys.argv[2]), sys.argv[3]
outs, n, bad = [], 0, 0
load = lambda f: correctionlib.CorrectionSet.from_file(str(f))
for era in sys.argv[4:]:
    for hole in ([False, True] if era == "2023postBPix" else [False]):
        t = era + ("Hole" if hole else "")
        for kind, out, srcs in (
            ("phid", m.merge_photon(base, era, hole), [(f"root_TnP_phidZee_egm/hza_resolve_phid_egm_{x}{t}_sf", None) for x in ("", "lowpt_")]),
            ("phcsev", m.merge_photon_csev(base, era, hole), [(f"root_TnP_phcsev_egm/hza_resolve_phcsev_{r}_summary_{t}_sf", v) for r, v in (("lr9", .5), ("hr9", .98))])):
            outs.append(out); new = load(out)
            for s, r9 in srcs:
                f = f"{E}/{s}/{s.split('/')[-1]}.json"; src = load(f)
                data = m.correction_by_name(m.load_json(Path(f)))["sf_pass"]["data"]
                for c in itertools.product(*[[(a + b) / 2 for a, b in zip(e, e[1:])] for e in data["edges"]]):
                    p = dict(zip(data["inputs"], c), r9=r9)
                    for name in ("sf_pass", "unc_pass") + (("unc_pass_stat", "unc_pass_syst") if kind == "phid" else ()):
                        a, b = (cs[name].evaluate(*[p[i.name] for i in cs[name].inputs]) for cs in (src, new)); n += 1
                        if abs(a - b) > 1e-9: bad += 1; print("DIFF", t, kind, p, name, a, b)
assert None not in outs and len(outs) == 24
m.validate_with_correctionlib(outs)
print(f"compared {n} values with the TnP maps, mismatches {bad}"); sys.exit(bad > 0)
P
ch=$( { diff <(echo "$before") <(snap) || true; } | awk '/^[<>]/{print $3}' | sort -u)
echo "changed or new: $(echo "$ch" | wc -l)"
other=$(echo "$ch" | grep -vE 'custom_SF_raw/hza_resolve_ph(id|csev)_|/hza_ph(id|csev)_[0-9A-Za-z]+_scalefactors\.json$' || true)
[ -z "$other" ] || { echo "unexpected changes: $other"; exit 5; }
echo INSTALL_OK
