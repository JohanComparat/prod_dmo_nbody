#!/usr/bin/env bash
# Benchmark of PKDGRAV3's snapshot writes on one GPU node: one HDF5 writer (bParaWrite = False, as production)
# against several (bParaWrite = True, one file per writer, snap.<step>.<i>).
#
#   oarsub --project <project> -l /nodes=1/gpu=1,walltime=2:00:00 -p "gpumodel='H100'" \
#     "bash tools/bench_pkd_write.sh <run.par> <work dir> [<nParaWrite> ...]"
#
# Each case runs PKDGRAV3 from the given run.par (that of a production run) to its first output only: it makes the
# initial conditions, writes them (output 0) and writes output 1 after one step, on the node-local disk as
# production does.  The time of each write is PKDGRAV3's own ("successfully written, Wallclock"); the files of each
# case are then read back with h5py (particles, IDs 0 to N-1 once each) and deleted.
# Writes bench_pkd_write.json in <work dir>.  A <nParaWrite> of 0 means one writer per thread.
set -euo pipefail
par="$1" work="$2"; shift 2
paras=("$@"); [[ ${#paras[@]} -gt 0 ]] || paras=(0 8)
source "$(dirname "${BASH_SOURCE[0]}")/../jobs/_env.sh"
pdn_activate
pdn_export
exe="$PDN_CODES/pkdgrav3/build/pkdgrav3"
threads="${PDN_CORES_PER_NODE:-$(nproc)}"
local_dir="/var/tmp/$USER/pdn/bench_pkd_write"
mkdir -p "$work"
cases=(serial); for n in "${paras[@]}"; do cases+=("para$n"); done
for c in "${cases[@]}"; do
  d="$work/$c" raw="$local_dir/$c"
  rm -rf "$d" "$raw"; mkdir -p "$d/maps" "$d/chk" "$raw"
  suffix=""; para=False; npara=""
  if [[ $c == para* ]]; then suffix=".{i}"; para=True; npara="nParaWrite = ${c#para}"; fi
  python - "$par" "$d/run.par" "$d" "$raw" "$suffix" "$para" "$npara" <<'EOF'
import re, sys
src, dst, d, raw, suffix, para, npara = sys.argv[1:]
out = []
for line in open(src):
    key = line.split("=", 1)[0].strip()
    if key == "achOutPath":
        line = f"achOutPath = '{d}/maps/{{name}}.{{step:05d}}{{type}}'\n"
    elif key == "achIoPath":
        line = f"achIoPath = '{raw}/{{name}}.{{step:05d}}{{type}}{suffix}'\n"
    elif key == "achCheckpointPath":
        line = f"achCheckpointPath = '{d}/chk/{{name}}.{{step:05d}}{{type}}'\n"
    elif key == "dRedTo":
        first = re.search(r"\[\s*([0-9.eE+-]+)", line).group(1)
        line = f"dRedTo = [{first}]\n"
    elif key == "nSteps":
        line = "nSteps = [1]\n"
    elif key == "bParaWrite":
        line = f"bParaWrite = {para}\n" + (npara + "\n" if npara else "")
    elif key in ("bLightCone", "iWallRunTime"):
        line = f"{key} = {'False' if key == 'bLightCone' else 0}\n"
    out.append(line)
open(dst, "w").write("".join(out))
EOF
  ( cd "$d" && /usr/bin/time -v "$exe" -sz "$threads" run.par > pkdgrav.log 2> pkdgrav.time ) || echo "$c: PKDGRAV3 failed" >&2
  python - "$d/pkdgrav.log" "$raw" "$d/result.json" "$c" <<'EOF'
import json, re, sys, time
from pathlib import Path
import h5py, numpy as np
log, raw, res, case = sys.argv[1:]
text = Path(log).read_text(errors="replace")
secs = [float(s) for s in re.findall(r"successfully written, Wallclock: ([0-9.]+) secs", text)]
out = {"case": case, "write_s": secs, "outputs": {}}
for step in sorted({p.name.split(".")[1] for p in Path(raw).glob("snap.*")}):
    files = sorted(Path(raw).glob(f"snap.{step}*"))
    t0 = time.time()
    ids, total = [], None
    for f in files:
        with h5py.File(f, "r") as h:
            total = int(np.asarray(h["Header"].attrs["NumPart_Total"]).sum())
            ids.append(h["PartType1"]["ParticleIDs"][:])
    ids = np.concatenate(ids)
    ok = ids.size == total and np.array_equal(np.bincount(ids.astype(np.int64), minlength=total), np.ones(total, np.int64))
    out["outputs"][step] = {"files": len(files), "bytes": sum(f.stat().st_size for f in files),
                            "particles": int(ids.size), "header_total": total, "ids_once_each": bool(ok),
                            "read_ids_s": round(time.time() - t0, 2)}
Path(res).write_text(json.dumps(out, indent=1))
print(json.dumps(out))
EOF
  rm -rf "$raw"
done
python - "$work" "${cases[@]}" <<'EOF'
import json, sys
from pathlib import Path
work, cases = Path(sys.argv[1]), sys.argv[2:]
r = {c: json.loads((work / c / "result.json").read_text()) for c in cases if (work / c / "result.json").exists()}
(work / "bench_pkd_write.json").write_text(json.dumps(r, indent=1))
EOF
echo "wrote $work/bench_pkd_write.json"
