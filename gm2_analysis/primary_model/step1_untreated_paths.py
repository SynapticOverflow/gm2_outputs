"""
step1_untreated_paths.py OUTDIR [N_SEEDS]

Untreated Tay-Sachs brain GM2 paths (dt 0.2, day 0-365) for the six noise variants of the
variability sweep (v3_rerun/variability_sweep/gm2_model_v3_noise.py, imported read-only),
seeds 0..N_SEEDS-1 (default 200, the sweep's seeds). Saves G_B at every step (float32) plus
the day-365 value, which is asserted equal to the sweep's factorial untreated arm.
Needed for Step 1's "above 890 at ALL times" (monotone) check, which the sweep did not save.
"""
import json, os, sys, time
import multiprocessing as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SW = os.path.join(HERE, "..", "v3_rerun", "variability_sweep")
RUNDIR_V3 = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/rundir_v3"
sys.path.insert(0, SW); sys.path.insert(0, RUNDIR_V3)
import gm2_model_v3_noise as nz  # noqa: E402

VO = "/scratch/11502/kartheek_nekkanti/gm2_v3_outputs/variability_sweep"


def _path(args):
    variant, seed = args
    p, nm = nz.variant_params(variant, None, seed)
    P = nz.simulate(p, tmax_days=365.0, dt=0.2, dose_mg_per_day=0.0, t4_admin_day=30.0, t4_dose_total=0.0,
                    t4_pulse_width_days=1.0, fus_events=None, seed=seed, noise_model=nm, record="path")
    return P[:, 6].astype(np.float64)


def main():
    out = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    os.makedirs(out, exist_ok=True)
    nw = int(os.environ.get("SLURM_CPUS_ON_NODE", os.cpu_count()))
    for v in nz.VARIANTS:
        t0 = time.time()
        with mp.Pool(nw) as pool:
            G = np.array(pool.map(_path, [(v, s) for s in range(n)], chunksize=1))
        fact = json.load(open(os.path.join(VO, f"factorial_{v}.json")))
        u = np.array([a for a in fact["arms"] if a["SRT"] == 0 and a["AAV"] == 0 and a["FUS"] == 0][0]["gm2_brain"])
        m = min(n, len(u))
        dmax = float(np.max(np.abs(G[:m, -1] - u[:m])))
        assert dmax == 0.0, f"{v}: day-365 differs from sweep factorial untreated arm by {dmax}"
        np.save(os.path.join(out, f"untreated_GB_paths_{v}_n{n}.npy"), G.astype(np.float32))
        print(f"{v}: n={n} d365>890 {np.mean(G[:, -1] > 890):.4f}  all t>0 >890 {np.mean(np.all(G[:, 1:] > 890, axis=1)):.4f}"
              f"  (match sweep d365 max|diff|={dmax}) {time.time()-t0:.0f}s", flush=True)


if __name__ == "__main__":
    main()
