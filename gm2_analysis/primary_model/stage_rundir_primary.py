"""
stage_rundir_primary.py DEST -- flat run directory for the Step-1 primary model (M3).

1. Runs v3_rerun/stage_rundir.py v3 DEST (the exact staging used for the v3 suite).
2. Copies gm2_model_v3_m3.py and gm2_model_v3_m3_acoustic_fus.py in.
3. In every staged DRIVER (not the model files), replaces the module name "gm2_model_v3" with
   "gm2_model_v3_m3" (this also maps gm2_model_v3_acoustic_fus -> gm2_model_v3_m3_acoustic_fus) and
   task10's expected v3 sha prefix with the M3 one. No configuration value (N, seeds, dt, tmax,
   bounds, sample seeds, bootstrap B/seed) is touched. Each substitution and diff is recorded in
   PRIMARY_STAGING_MANIFEST.json; afterwards no driver may import plain gm2_model_v3 or v2.
"""
import difflib, hashlib, json, os, re, shutil, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
GA = os.path.abspath(os.path.join(HERE, ".."))
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
MODELS = {"gm2_model_v3_m3.py": os.path.join(GA, "gm2_model_v3_m3.py"),
          "gm2_model_v3_m3_acoustic_fus.py": os.path.join(GA, "acoustic_robustness_check", "gm2_model_v3_m3_acoustic_fus.py")}
KEEP = {"gm2_model_v2.py", "gm2_model_v3.py", "gm2_model_v2_acoustic_fus.py", "gm2_model_v3_acoustic_fus.py"} | set(MODELS)
BAD = re.compile(r"^\s*(from\s+gm2_model_v[23](_acoustic_fus)?\s+import|import\s+gm2_model_v[23](_acoustic_fus)?\b)", re.M)


def main():
    dest = os.path.abspath(sys.argv[1])
    subprocess.run([sys.executable, os.path.join(GA, "v3_rerun", "stage_rundir.py"), "v3", dest], check=True)
    for n, src in MODELS.items():
        shutil.copy2(src, os.path.join(dest, n))
    v3_16 = sha(os.path.join(GA, "gm2_model_v3.py"))[:16]
    m3_16 = sha(MODELS["gm2_model_v3_m3.py"])[:16]
    man = {"primary_model": "M3 (v3 with sigma_g 0.01)", "gm2_model_v3_m3_sha256": sha(MODELS["gm2_model_v3_m3.py"]),
           "gm2_model_v3_m3_acoustic_fus_sha256": sha(MODELS["gm2_model_v3_m3_acoustic_fus.py"]), "files": {}}
    for n in sorted(os.listdir(dest)):
        p = os.path.join(dest, n)
        if not n.endswith(".py") or n in KEEP:
            continue
        old = open(p).read()
        new = old.replace("gm2_model_v3", "gm2_model_v3_m3").replace(f'"{v3_16}"', f'"{m3_16}"')
        if BAD.findall(new):
            sys.exit(f"ABORT: {n} still imports a v2/v3 model: {BAD.findall(new)}")
        if new != old:
            open(p, "w").write(new)
            man["files"][n] = {"n_module_refs": old.count("gm2_model_v3"),
                               "diff": "".join(difflib.unified_diff(old.splitlines(True), new.splitlines(True), n, n))}
    json.dump(man, open(os.path.join(dest, "PRIMARY_STAGING_MANIFEST.json"), "w"), indent=1)
    print(f"primary staging: {len(man['files'])} drivers repointed to gm2_model_v3_m3 ({m3_16})")
    for n, m in man["files"].items():
        print(f"  {n}: {m['n_module_refs']} refs")


if __name__ == "__main__":
    main()
