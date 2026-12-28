"""
export_rigor.py -- copy the Sobol-rigor CSVs into results/paper_inputs and build the summary.

  python3 export_rigor.py ANALYSIS_DIR

* copies ANALYSIS_DIR/rigor_*.csv -> results/paper_inputs/ (refuses to overwrite)
* writes results/paper_inputs/sobol_rigor_summary.csv from summary_rows.json (written by hand
  after reading the item CSVs; every number in it is quoted from those CSVs)
* builds a NEW tarball results_paper_inputs_rigor.tar.gz (paper_inputs + paper_inputs_v3default);
  the earlier results_paper_inputs.tar.gz is left untouched.
"""
import glob
import json
import os
import shutil
import sys
import tarfile

import pandas as pd

REPO = "/home1/11502/kartheek_nekkanti/gm2_outputs"
PI = os.path.join(REPO, "results", "paper_inputs")
HERE = os.path.dirname(os.path.abspath(__file__))


def main():
    an = sys.argv[1]
    for f in sorted(glob.glob(os.path.join(an, "rigor_*.csv"))):
        dst = os.path.join(PI, os.path.basename(f))
        if os.path.exists(dst):
            sys.exit(f"ABORT: {dst} exists")
        shutil.copy2(f, dst)
        print("copied", os.path.basename(f), os.path.getsize(dst), "bytes")
    rows = json.load(open(os.path.join(HERE, "summary_rows.json")))
    dst = os.path.join(PI, "sobol_rigor_summary.csv")
    if os.path.exists(dst):
        sys.exit(f"ABORT: {dst} exists")
    pd.DataFrame(rows).to_csv(dst, index=False)
    print("wrote sobol_rigor_summary.csv")
    tb = os.path.join(REPO, "results_paper_inputs_rigor.tar.gz")
    if os.path.exists(tb):
        sys.exit(f"ABORT: {tb} exists")
    with tarfile.open(tb, "w:gz") as t:
        for d in ("paper_inputs", "paper_inputs_v3default"):
            t.add(os.path.join(REPO, "results", d), arcname=d)
    print("wrote", tb, os.path.getsize(tb), "bytes")


if __name__ == "__main__":
    main()
