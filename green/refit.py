"""Run the three caudate analyses from Data S1 in an isolated temporary copy."""
from pathlib import Path
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import pandas as pd

here = Path(__file__).resolve().parent
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--s1", type=Path, required=True, help="Extracted Data S1 root")
parser.add_argument("--inputs", type=Path, required=True, help="Prepared array directory")
args = parser.parse_args()
inputs = args.inputs.resolve()
src = args.s1.resolve() / "caudate"
for name in ["SEA.npz", "genes.csv", "local.csv", "local.npz", "green_wide.npz"]:
    if not (inputs / name).is_file():
        raise FileNotFoundError(name + " missing from the prepared input directory")

env = dict(os.environ, CAUDATE_INPUT=str(inputs), OPENBLAS_NUM_THREADS="1",
           OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
with tempfile.TemporaryDirectory(prefix="caudate_") as folder:
    root = Path(folder)
    for name in ["transfer.py", "inference.py"]:
        shutil.copyfile(here / name, root / name)
    (root / "out").mkdir()
    (root / "caudate" / "halves").mkdir(parents=True)
    weights = src / "data/STR.csv"
    shutil.copyfile(weights, root / "out/BICAN_reselected.csv")
    for code in ("derive.py", "within_class.py", "halves/green_halves.py"):
        local = root / "caudate" / code
        shutil.copyfile(src / code, local)
        subprocess.run([sys.executable, "-B", str(local), str(root)], env=env,
                       cwd=root, check=True, stdout=subprocess.DEVNULL)
    for name in ("data/STR.csv", "data/correlations.csv", "data/contrasts.csv",
                 "data/split.csv", "data/within_class.csv", "halves/sensitivity.csv",
                 "halves/reliability.csv", "halves/coverage.csv"):
        actual = pd.read_csv(root / "caudate" / name)
        expected = pd.read_csv(src / name)
        pd.testing.assert_frame_equal(actual, expected, rtol=1e-7, atol=1e-15)
        print("Matched", name, len(actual), "rows")
