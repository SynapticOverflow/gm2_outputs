"""
make_manifest.py -- Step 6 deliverable 5: sha256 of v2 (must be unchanged), v3,
every driver used (repo copy and staged copy), package versions, and SLURM
node counts / wall-clock times for every job of this rerun.

Usage: python3 make_manifest.py V3_RUNDIR V2_RUNDIR OUT_JSON JOBID [JOBID ...]
"""
import hashlib
import json
import os
import subprocess
import sys
from datetime import datetime, timezone
from importlib.metadata import version

import numpy
import scipy

V2_SHA = "6693427fa909a0a95093cf6797890c6c4004912fd2a54b7c9e9966e77fa8a4a6"
REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

v3dir, v2dir, out, jobs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
v2 = os.path.join(REPO, "gm2_analysis", "gm2_model_v2.py")
man = {
    "generated_utc": datetime.now(timezone.utc).isoformat(),
    "git_head": subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip(),
    "git_branch": subprocess.run(["git", "-C", REPO, "branch", "--show-current"], capture_output=True, text=True).stdout.strip(),
    "gm2_model_v2_sha256": sha(v2), "gm2_model_v2_unchanged": sha(v2) == V2_SHA,
    "gm2_model_v3_sha256": sha(os.path.join(REPO, "gm2_analysis", "gm2_model_v3.py")),
    "gm2_model_v3_acoustic_fus_sha256": sha(os.path.join(REPO, "gm2_analysis", "acoustic_robustness_check", "gm2_model_v3_acoustic_fus.py")),
    "versions": {"python": sys.version.split()[0], "numpy": numpy.__version__, "scipy": scipy.__version__,
                 "SALib": version("SALib"), "pandas": version("pandas")},
    "staged_rundirs": {},
    "v3_rerun_scripts": {f: sha(os.path.join(REPO, "gm2_analysis", "v3_rerun", f))
                         for f in sorted(os.listdir(os.path.join(REPO, "gm2_analysis", "v3_rerun")))
                         if f.endswith((".py", ".slurm", ".sh"))},
    "job_scripts": {f: sha(os.path.join(REPO, "gm2_analysis", "v3_rerun", "jobs", f))
                    for f in sorted(os.listdir(os.path.join(REPO, "gm2_analysis", "v3_rerun", "jobs")))},
    "slurm_jobs": [],
}
for d in (v2dir, v3dir):
    sm = json.load(open(os.path.join(d, "STAGING_MANIFEST.json")))
    man["staged_rundirs"][d] = {
        "model": sm["model"],
        "files": {n: {"source": m["source"], "source_sha256": m["source_sha256"], "staged_sha256": m["staged_sha256"],
                      "staged_sha256_now": sha(os.path.join(d, n)),
                      "n_substitutions": len(m["substitutions"])} for n, m in sm["files"].items()},
    }
fmt = "JobID,JobName,Partition,NNodes,NCPUS,State,ExitCode,Start,End,Elapsed,NodeList"
for j in jobs:
    r = subprocess.run(["sacct", "-X", "-n", "-P", "-j", j, "-o", fmt], capture_output=True, text=True).stdout.strip()
    for line in r.splitlines():
        man["slurm_jobs"].append(dict(zip(fmt.split(","), line.split("|"))))
def secs(e):
    d, _, hms = e.rpartition("-")
    h, m, s = (int(x) for x in hms.split(":"))
    return (int(d) if d else 0) * 86400 + h * 3600 + m * 60 + s
man["total_node_hours"] = sum(int(j["NNodes"]) * secs(j["Elapsed"]) for j in man["slurm_jobs"]) / 3600
json.dump(man, open(out, "w"), indent=1)
print(json.dumps({k: man[k] for k in ("gm2_model_v2_unchanged", "gm2_model_v3_sha256", "versions", "total_node_hours")}, indent=1))
for j in man["slurm_jobs"]:
    print(j["JobID"], j["JobName"], j["Partition"], j["NNodes"], j["State"], j["Elapsed"], j["NodeList"])
