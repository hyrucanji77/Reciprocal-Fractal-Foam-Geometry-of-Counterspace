"""Run the complete registered scalar reference benchmark in this directory."""
import os
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SCRIPTS = (
    "fourier_verification.py",
    "literal_lsq_check.py",
    "experiments.py",
    "fv_response.py",
    "fv_response_precision.py",
    "central_witness.py",
    "plot_response.py",
)


def main():
    environment = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                       MKL_NUM_THREADS="1", MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
    for script in SCRIPTS:
        print(f"Running {script}", flush=True)
        subprocess.run([sys.executable, script], cwd=HERE, env=environment, check=True)


if __name__ == "__main__":
    main()
