"""Run the 20-solar-mass comparison with the test suite overshoot rules switched off."""

from profile_run import bench, run

original = bench.namelist


def no_overshoot(text, block, values):
    if block == "controls":
        # All four rules in 20M_pre_ms_to_core_collapse/inlist_common.
        overrides = {f"overshoot_scheme({i})": "'none'" for i in range(1, 5)}
        values = {**values, **overrides}
    return original(text, block, values)


if __name__ == "__main__":
    bench.namelist = no_overshoot
    run()
