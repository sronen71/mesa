"""Use bench.py with additional native MESA fluxes on every accepted step."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import bench


def run():
    extras = "energy total_energy pressure radius_cm lum_erg_s log_sig_mix dwork_dm velocity csound dE"
    bench.PROFILE = bench.PROFILE.replace("burn_num_iters", extras + " burn_num_iters")
    bench.main()


if __name__ == "__main__":
    run()
