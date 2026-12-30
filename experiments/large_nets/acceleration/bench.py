"""Run one short MESA restart or a pair with a shared elapsed-time budget."""

import argparse
import hashlib
import json
import math
import os
import re
import shutil

import subprocess
import time
from pathlib import Path

from compare import compare, inspect_run
from retain import retained_network

MESA = Path(os.environ["MESA_DIR"])
CASES = {
    "pms": ("inlist_make_late_pre_zams", None),
    "hydrogen": ("inlist_make_late_pre_zams", "late_pre_zams.mod"),
    "main": ("inlist_to_end_core_he_burn", "zams.mod"),
    "helium_exhausted": ("inlist_to_end_core_c_burn", "removed_envelope.mod"),
    "carbon": ("inlist_to_lgTmax", "after_core_c_burn.mod"),
    "hot": ("inlist_to_cc", "lgTmax.mod"),
    "silicon": ("inlist_big_net", "lgTmax_9.5.mod"),
}
MODES = ("stock", "schur", "fast", "conservative", "damped", "combined")
HISTORY = """model_number star_age time_step_sec num_zones num_iters num_retries
rel_E_err rel_run_E_err fe_core_infall fe_core_mass compactness_parameter
center_ye log_center_T log_center_Rho center_entropy center:o16 center:si28
log_Lnuc log_Lneu radius v_surf_km_s burn_solver_maxsteps"""
PROFILE = """zone mass dm logT logRho radius logP luminosity v_div_cs ye entropy
eps_nuc eps_nuc_neu_total non_nuc_neu mixing_type burn_num_iters add_abundances"""


def columns(path, names):
    path.write_text("".join(name.replace(":", " ") + "\n" for name in names.split()))


def namelist(text, block, values):
    """Apply overrides last, after the test-suite defaults."""
    start = text.index("&" + block)
    end = text.index("\n/", start)
    items = [f"    {k} = {v}" for k, v in values.items()]
    return text[:end] + "\n" + "\n".join(items) + text[end:]


def real(v):
    return f"{v:.16e}".replace("e", "d")


def read_model(path):
    with path.open() as f:
        prefix = "".join(next(f) for _ in range(16))
    number = int(re.search(r"model_number\s+(\d+)", prefix)[1])
    age = float(re.search(r"star_age\s+(\S+)", prefix)[1].replace("D", "e"))
    network = re.search(r"\bnet_name\s+['\"]([^'\"]+)['\"]", prefix)
    return number, age * 31557600, network[1] if network else None


def prepare(folder, a, mode, bdf2=False, retry_search=False, newton="full", precheck=False, mlt_predictor=False):
    folder.mkdir(parents=True)
    silicon = a.case == "silicon"
    suite = MESA / "star/test_suite" / ("split_burn_big_net" if silicon else "20M_pre_ms_to_core_collapse")
    phase, filename = CASES[a.case]
    for src in suite.glob("inlist*"):
        if src.is_file():
            shutil.copyfile(src, folder / src.name)
    shutil.copyfile(suite / (phase + "_header"), folder / "inlist")
    columns(folder / "history_columns.list", HISTORY)
    columns(folder / "profile_columns.list", PROFILE + (" velocity" if a.retry_validation else ""))
    net = a.net or (80 if silicon else 128)
    net_file = {21: "approx21.net", 22: "approx21_cr60_plus_co56.net"}.get(net, f"mesa_{net}.net")
    source = a.model or (suite / ("standard_" + filename) if filename else None)
    if a.mapping == "retain":
        output = folder / f"carry{net}.net"
        net = retained_network(source, MESA / "data/net_data/nets" / net_file, output)
        net_file = output.name
    common = folder / "inlist_common"
    text = common.read_text().replace("pgstar_flag = .true.", "pgstar_flag = .false.")
    text = text.replace(
        "save_pgstar_files_when_terminate = .true.", "save_pgstar_files_when_terminate = .false."
    )
    if not silicon:
        text = re.sub(r"(?ms)^ *num_special_rate_factors = 2.*?filename_of_special_rate\(2\)[^\n]*", "", text)
        text = text.replace("approx21_cr60_plus_co56.net", net_file)
    common.write_text(text)

    job = dict(report_retries=".true.", save_model_when_terminate=".true." if a.save else ".false.")
    if a.mapping in ("unseeded", "retain"):
        job["adjust_abundances_for_new_isos"] = ".false."
    ctrl = dict(
        set_min_D_mix=".false.",
        report_dt_hard_limit_retries=".true.",
        hydro_matrix_solver="'bcyclic'" if mode == "stock" else "'block_schur'",
        history_interval=1,
        terminal_interval=1,
        profile_interval=25 if a.retry_validation else 1,
        photo_interval=10000,
        limit_for_rel_error_in_energy_conservation="1d-4",
        hard_limit_for_rel_error_in_energy_conservation="1d-3",
        time_delta_coeff="1d0",
        min_timestep_limit="1d-12",
    )
    if mode in ("fast", "conservative", "combined"):
        ctrl["op_split_burn_fast"] = ".true."
    if mode in ("conservative", "combined"):
        ctrl["op_split_burn_conservative"] = ".true."
    if mode in ("damped", "combined"):
        ctrl["solver_aitken_damping"] = ".true."
    if mlt_predictor:
        ctrl["solver_mlt_predictor"] = ".true."
    if precheck:
        ctrl["op_split_burn_precheck"] = ".true."
    if newton in ("reduced", "linearized"):
        ctrl["solver_inexact_chemistry"] = ".true."
    if newton == "linearized":
        ctrl["solver_linearize_net"] = ".true."
    if a.mlt:
        ctrl.update(MLT_option=repr(a.mlt), steps_before_use_TDC=-1)
    if a.infall_kms is not None:
        ctrl.update(fe_core_infall_limit=real(a.infall_kms*1e5), profile_interval=1)
    if a.refine_infall:
        ctrl["refine_fe_core_infall"] = ".true."
    if a.collapse:
        # The research endpoint, distinct from the test-suite 100 km/s stop.
        # Keep a profile for each accepted state to check the first crossing.
        ctrl.update(fe_core_infall_limit="1d8", fe_core_infall_mass="0d0",
                    report_max_infall_inside_fe_core=".true.",
                    fe_core_boundary_si28_fraction="1d-2", min_boundary_fraction="1d-1",
                    profile_interval=1, energy_eqn_option="'dedt'")
    if a.mass is not None:
        ctrl["initial_mass"] = real(a.mass)
    if retry_search:
        ctrl["x_logical_ctrl(96)"] = ".true."
    if bdf2:
        ctrl["x_logical_ctrl(97)"] = ".true."
    if a.time_tol is not None:
        ctrl["x_ctrl(97)"] = real(a.time_tol)
    if a.bisect_after is not None:
        ctrl["x_integer_ctrl(97)"] = a.bisect_after
    if a.mesh == "fixed":
        ctrl["okay_to_remesh"] = ".false."
    elif a.mesh == "retry":
        # Revert the remap when retrying a failed step. The next accepted
        # model is again eligible for the usual adaptive mesh.
        ctrl["restore_mesh_on_retry"] = ".true."
    elif a.mesh in ("front", "sources", "gradients", "padded"):
        ctrl["use_other_mesh_delta_coeff_factor"] = ".true."
        ctrl["x_logical_ctrl(100)"] = ".true." if a.mesh != "front" else ".false."
        ctrl["x_logical_ctrl(99)"] = ".true." if a.mesh in ("gradients", "padded") else ".false."
        ctrl["x_logical_ctrl(98)"] = ".true." if a.mesh == "padded" else ".false."
    elif a.mesh == "fine":
        ctrl.update(mesh_delta_coeff="0.75d0" if silicon else "1.25d0", mesh_delta_coeff_for_highT="0.75d0")
    if a.split is not None:
        ctrl["op_split_burn"] = ".true." if a.split > 0 else ".false."
        if a.split > 0:
            ctrl["op_split_burn_min_T"] = real(a.split)
    if a.variable_t is not None:
        ctrl["op_split_burn_min_T_for_variable_T_solver"] = real(a.variable_t)
    if a.eps is not None:
        ctrl.update(op_split_burn_eps=real(a.eps), op_split_burn_odescal=real(a.eps))
    if a.late_controls:
        # Laplace et al. 2021, inlists_cc_largenet. The star extras set
        # these three drop controls on startup and on steps with an O core.
        ctrl.update(
            dX_nuc_drop_limit="5d-2",
            dX_nuc_drop_limit_at_high_T="5d-3",
            dX_nuc_drop_min_X_limit="5d-2",
            dX_nuc_drop_max_A_limit=52,
            varcontrol_target="5d-4",
            delta_Ye_highT_limit="1d-3",
        )
    if a.dt is not None:
        job.update(set_initial_dt=".true.", seconds_for_initial_dt=real(a.dt))
        ctrl["max_timestep"] = real(a.dt)
    if a.initial_dt is not None:
        job.update(set_initial_dt=".true.", seconds_for_initial_dt=real(a.initial_dt))
    if a.save:
        job["save_model_filename"] = "'final.mod'"

    number = 0
    age = 0.0
    digest = None
    initial_net = None
    stop = "max_model_number"
    if filename:
        number, age, initial_net = read_model(source)
        digest = hashlib.sha256(source.read_bytes()).hexdigest()
        shutil.copyfile(source, folder / filename)
    if silicon:
        if a.model:
            job.update(set_initial_age=".false.", set_initial_model_number=".false.")
        else:
            number, age = 0, 0.0
        job["new_net_name"] = repr(net_file)
        ctrl["x_integer_ctrl(1)"] = 0
    if a.case in ("pms", "hydrogen"):
        job.update(change_net=".true.", new_net_name=repr(net_file))
        ctrl["max_age"] = "1d7"
        if filename:
            job.update(
                create_pre_main_sequence_model=".false.",
                pre_ms_relax_to_start_radiative_core=".false.",
                load_saved_model=".true.",
                load_model_filename=repr(filename),
            )
        else:
            stop = "Lnuc_div_L_zams_limit"
            ctrl.update(stop_near_zams=".true.", Lnuc_div_L_zams_limit="0.9d0", profile_interval=50)
    if a.same_network:
        if not initial_net or initial_net.partition("#keep=")[0] != net_file:
            raise ValueError(f"Checkpoint uses {initial_net}, requested {net_file}")
        if "#keep=" in initial_net:
            net += len(initial_net.split("#keep=")[1].split(","))
        job.update(change_initial_net=".false.", change_net=".false.")
    boundary = None
    if a.snapshot:
        # A reconstructed terminal profile has already passed the usual infall
        # stop. Use a fresh elapsed clock so the final microseconds are resolved.
        # These short stress tests cannot be interpreted as a new collapse time.
        job.update(set_initial_age=".true.", initial_age="0d0")
        age = 0.0
        ctrl["fe_core_infall_limit"] = "1d10"
        if a.snapshot == "fixed-surface":
            data = json.loads(source.with_suffix(".json").read_text())
            if data["model"] != number or data["net"] != initial_net:
                raise ValueError("Mismatched profile and surface metadata")
            boundary = [data["surface_pressure"], data["surface_temperature"]]
            if not all(0 < x < math.inf for x in boundary):
                raise ValueError("Invalid outer cell pressure or temperature")
            ctrl.update(
                atm_option="'fixed_Psurf_and_Tsurf'",
                atm_fixed_Psurf=real(boundary[0]),
                atm_fixed_Tsurf=real(boundary[1]),
                velocity_logT_lower_bound="8d0",
                max_dt_yrs_for_velocity_logT_lower_bound="0.1d0",
            )
    if a.duration is not None:
        if age + a.duration <= age:
            raise ValueError("Duration is shorter than the resolution of the saved stellar clock")
        stop = "max_age"
        ctrl["max_age_in_seconds"] = real(age + a.duration)
    if a.duration is not None or a.retry_validation:
        if silicon:
            # Replace the test suite's arbitrary X(Si28)=0.55 endpoint
            # with the requested duration, including on later restarts.
            ctrl["xa_central_lower_limit_species(1)"] = "''"
            ctrl["xa_central_lower_limit(1)"] = "0d0"
    if a.si_end is not None:
        stop = "xa_central_lower_limit"
        ctrl["xa_central_lower_limit(1)"] = real(a.si_end)
        ctrl.update(when_to_stop_rtol=real(a.rtol), when_to_stop_atol="0d0")
    job.update(required_termination_code_string=repr(stop), first_model_for_timing=number)
    if a.retry_validation and a.case == "hot":
        # The test-suite infall target may be reached before the model cap.
        # Keep the target and the standard endpoint refinement in force.
        job["required_termination_code_string(2)"] = "'fe_core_infall_limit'"
    ctrl["max_model_number"] = number + a.steps
    active = folder / phase
    active.write_text(namelist(namelist(active.read_text(), "star_job", job), "controls", ctrl))
    if a.zones:
        shutil.copyfile(a.zones, folder / "zones.in")
    elif a.initial:
        (folder / "zones.in").touch()
    metadata = dict(
        case=a.case,
        model_sha256=digest,
        initial_model=number,
        initial_net=initial_net,
        requested_net=net_file,
        same_network=a.same_network,
        age=age,
        duration=a.duration,
        age_resolution=math.ulp(age),
        net=net,
        mapping=a.mapping,
        mass=a.mass,
        mode=mode,
        newton=newton,
        precheck=precheck,
        mlt_predictor=mlt_predictor,
        threads=a.threads,
        wait=a.wait,
        start_cpu=a.cpu,
        stop=stop,
        split=a.split,
        variable_t=a.variable_t,
        mesh=a.mesh,
        mlt=a.mlt,
        retry_search=retry_search,
        bdf2=bdf2,
        time_tol=a.time_tol,
        bisect_after=a.bisect_after,
        dt=a.dt,
        late_controls=a.late_controls,
        initial_dt=a.initial_dt,
        snapshot=a.snapshot,
        boundary=boundary,
        gpu_mode=os.environ.get("MESA_GPU_MODE", "cpu"),
        eps=a.eps,
        steps=a.steps,
        retry_validation=a.retry_validation,
        collapse=a.collapse,
        infall_kms=a.infall_kms,
        refine_infall=a.refine_infall,
    )
    (folder / "run.json").write_text(json.dumps(metadata, indent=2))
    return metadata


def run(folder, binaries, a, mode, deadline, bdf2=False, retry_search=False):
    time_test = bdf2 or a.time_tol is not None or a.bisect_after is not None
    if time_test and not (binaries / "time-methods").is_file():
        raise ValueError("This experiment requires the special time-methods build")
    if (retry_search or a.mapping != "default") and not (binaries / "transfer-and-retry").is_file():
        raise ValueError("This experiment requires the instrumented candidate build")
    capable = (binaries / "inexact-chemistry").is_file()
    newton = a.newton
    if mode == "stock":
        newton = "full"
    elif newton == "auto":
        newton = "linearized" if capable and mode == "combined" else "full"
    if newton != "full" and not capable:
        raise ValueError("Missing inexact Newton support in this binary")
    precheck = mode == "combined" and not a.no_precheck and (binaries / "split-precheck").is_file()
    predict = mode == "combined" and not a.no_mlt_predictor and (binaries / "mlt-predictor").is_file()
    meta = prepare(folder, a, mode, bdf2, retry_search, newton, precheck, predict)
    binary = "star25" if a.case == "silicon" else "star20"
    if a.audit:
        binary = "audit"
    env = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_WAIT_POLICY=a.wait,
        OMP_PROC_BIND="close",
        OMP_NUM_THREADS=str(a.threads),
        OMP_PLACES=f"{{{a.cpu}}}:{a.threads}:1",
        GFORTRAN_UNBUFFERED_PRECONNECTED="1",
    )
    env.pop("CAPTURE", None)
    if a.capture:
        env["CAPTURE"] = str(meta["initial_model"] + 1)
    remaining = deadline - time.monotonic()
    if remaining <= 0:
        raise TimeoutError("Budget exhausted")
    cmd = [
        "timeout",
        "-k",
        "2s",
        str(remaining),
        "/usr/bin/time",
        "-f",
        "wall %e user %U sys %S RSS %M",
        "taskset",
        "-c",
        f"{a.cpu}-{a.cpu + a.threads - 1}",
        str((binaries / binary).resolve()),
    ]
    with (folder / "log").open("w") as f:
        subprocess.run(cmd, env=env, cwd=folder, stdout=f, stderr=subprocess.STDOUT, check=True)
    log = (folder / "log").read_text()
    # A lossless expansion can add a chain of retained isotopes. Never
    # label that run with the originally requested, smaller network size.
    changes = re.findall(r'change to "([^"]+)"\s+number of species\s+(\d+)', log)
    meta["effective_net"] = meta["initial_net"] if a.same_network else meta["requested_net"]
    if changes:
        name, count = changes[-1]
        if name.partition("#keep=")[0] != meta["requested_net"]:
            raise RuntimeError(f"Unexpected network change to {name}")
        meta["effective_net"] = name
        meta["net"] = int(count)
    (folder / "run.json").write_text(json.dumps(meta, indent=2))
    if a.same_network:
        if 'change to "' in log or f"net name {meta['initial_net']}" not in log:
            raise RuntimeError(f"Unexpected network selection during restart in {folder}")
    if a.initial:
        initial = folder / "initial.data"
        with initial.open() as f:
            model, nz, n, *_ = map(int, next(f).split())
            if n != meta["net"] or sum(1 for _ in f) != nz + n:
                raise RuntimeError(f"Incomplete initial state in {folder}")
        return dict(run=str(folder), model=model, zones=nz, species=n, initial=str(initial))
    if a.zones:
        if len((folder / "zones.in").read_text().splitlines()) != sum(
            line.startswith("BATCH ") for line in (folder / "log").read_text().splitlines()
        ):
            raise RuntimeError(f"Missing zone results in {folder}")
        return dict(run=str(folder), zones=str(folder / "burns.data"))
    result = inspect_run(folder)
    infall = (a.retry_validation and a.case == "hot"
              and result["termination"] == "fe_core_infall_limit")
    if result["termination"] != meta["stop"] and not infall:
        raise RuntimeError(f"Unexpected termination in {folder}: {result['termination']}")
    if a.save and not (folder / "final.mod").is_file():
        raise RuntimeError("Missing checkpoint")
    return result


def main():
    start = time.monotonic()
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=CASES)
    p.add_argument("out", type=Path)
    p.add_argument("binaries", type=Path)
    p.add_argument("--ref", type=Path, help="Optional reference binary directory")
    p.add_argument("--mode", choices=MODES, default="schur")
    p.add_argument("--no-mlt-predictor", action="store_true", help="Use unmodified luminosity corrections")
    p.add_argument("--no-precheck", action="store_true", help="Disable early split-core hard-limit rejection")
    p.add_argument("--newton", choices=("auto", "full", "reduced", "linearized"), default="auto",
                   help="Use a partial Newton solve for split burning. Auto enables both checks in combined mode")
    p.add_argument("--base-mode", choices=MODES, default="stock")
    p.add_argument("--reverse", action="store_true")
    p.add_argument("--model", type=Path, help="Saved star with the chosen test-suite physics")
    p.add_argument("--same-network", action="store_true", help="Require the saved network and disable network conversion")
    p.add_argument("--net", type=int, choices=(21, 22, 80, 128, 204))
    p.add_argument("--mass", type=float, help="Initial solar masses for pre-MS or hydrogen runs")
    p.add_argument(
        "--mapping",
        choices=("default", "unseeded", "retain"),
        default="default",
        help="Default transfer, no deposits into newly introduced species, or explicit retained network",
    )
    p.add_argument(
        "--retry-search",
        action="store_true",
        help="Bracket repeated negative abundance failures in the candidate",
    )
    p.add_argument("--mlt", choices=("Cox", "Henyey", "TDC"), help="Set convection in both binaries")
    p.add_argument("--save", action="store_true")
    p.add_argument("--steps", type=int, default=2, help="Accepted steps or safety cap when using an endpoint")
    p.add_argument("--late-controls", action="store_true",
                   help="Use the published post-O-core abundance, variation and Ye controls")
    dt = p.add_mutually_exclusive_group()
    dt.add_argument("--dt", type=float, help="Initial and maximum dt in seconds for controlled comparisons")
    dt.add_argument("--initial-dt", type=float, help="Initial dt in seconds, preserving MESA's adaptive controller")
    p.add_argument(
        "--snapshot", choices=("terminal", "fixed-surface"),
        help="Stress test an infalling profile with a fresh clock. The fixed-surface option reads adjacent JSON",
    )
    endpoint = p.add_mutually_exclusive_group()
    endpoint.add_argument(
        "--duration",
        type=float,
        help="Target interval in seconds. Check the actual sum of accepted timesteps",
    )
    endpoint.add_argument("--si-end", type=float, help="Stop on a given central Si28 mass fraction")
    p.add_argument("--rtol", type=float, default=1e-4)
    p.add_argument("--bdf2", action="store_true", help="Request BDF2 in the candidate time-methods binary")
    p.add_argument("--time-tol", type=float, help="Local time error target in both time-methods binaries")
    p.add_argument(
        "--bisect-after", type=int, help="Bisect the next step after N accepted steps for validation"
    )
    p.add_argument(
        "--mesh",
        choices=("fixed", "default", "retry", "fine", "front", "sources", "gradients", "padded"),
        default="default",
    )
    p.add_argument("--split", type=float, help="Split above this temperature (K), zero for fully coupled")
    p.add_argument("--variable-t", type=float,
                   help="Use the MESA self-heating split solver at or above this temperature (K)")
    p.add_argument("--eps", type=float, help="Set both split burn tolerances")
    p.add_argument("--capture", action="store_true", help="Dump the first BCYCLIC matrix")
    replay = p.add_mutually_exclusive_group()
    replay.add_argument("--zones", type=Path)
    replay.add_argument("--initial", action="store_true", help="Dump the initial state without evolving")
    p.add_argument(
        "--audit", action="store_true", help="Check all LU solves and shared RHS calls in a zone test"
    )
    p.add_argument("--threads", type=int, default=20)
    p.add_argument("--wait", choices=("ACTIVE", "PASSIVE"), default="PASSIVE")
    p.add_argument("--cpu", type=int, default=0)
    p.add_argument("--retry-validation", action="store_true",
                   help="Validate rejection frequencies on one continuous adaptive track. No timing pairs.")
    p.add_argument("--collapse", action="store_true",
                   help="Use the plan's iron-core definition and 1000 km/s infall stop")
    p.add_argument("--infall-kms", type=float,
                   help="Change only the iron-core infall stop in a continuous hot validation track")
    p.add_argument("--refine-infall", action="store_true",
                   help="Estimate the shorter infall step from its velocity bracket and recompute it")
    p.add_argument("--budget", type=float, default=285, help="Elapsed seconds for the entire command")
    a = p.parse_args()
    if a.collapse and (a.case != "hot" or not a.retry_validation):
        p.error("Use --collapse for a continuous hot --retry-validation track")
    if a.refine_infall and not (a.collapse or a.infall_kms):
        p.error("Use --refine-infall with --collapse or --infall-kms")
    if a.infall_kms is not None and (not a.retry_validation or a.case != "hot" or a.collapse
                                     or not (0 < a.infall_kms < math.inf)):
        p.error("Use a positive finite --infall-kms with hot --retry-validation and without --collapse")
    if a.retry_validation and (
        a.case not in ("silicon", "hot") or not a.same_network or not a.model or a.ref
        or a.snapshot or a.duration or a.si_end or a.dt or a.bdf2 or a.zones or a.initial or a.capture
        or a.audit or a.bisect_after or a.retry_search or a.time_tol or a.initial_dt
    ):
        p.error("Retry validation requires a single uninterrupted adaptive track from a late checkpoint")
    if not 0 < a.budget or not math.isfinite(a.budget) or a.steps < 1 or a.threads < 1:
        p.error("Invalid budget, number of steps or number of threads")
    if not a.retry_validation and a.budget > 295:
        p.error("Speed comparisons have a five-minute budget including setup and checks")
    if a.case == "pms" and (a.ref or a.model or a.zones or a.initial):
        p.error("Use pms alone to generate the native initial model")
    if a.case == "hydrogen" and not a.model:
        p.error("Supply the native model generated by pms")
    if a.same_network and (not a.model or a.mapping != "default"):
        p.error("Use --same-network with --model for a restart without transfer options")
    if a.late_controls and a.case not in ("hot", "silicon"):
        p.error("Use --late-controls on a post-O-core restart")
    if a.snapshot and (a.case != "hot" or not a.same_network):
        p.error("Use --snapshot with hot, --model and --same-network")
    if a.mass is not None and (a.case not in ("pms", "hydrogen") or not 0 < a.mass < float("inf")):
        p.error("An initial mass override requires a pre-MS or hydrogen run and positive finite mass")
    if a.mapping != "default" and (a.case not in ("carbon", "hot", "silicon") or a.net in (21,22)):
        p.error("Mapping experiments require an expanded network on a carbon, hot or silicon restart")
    if a.mapping == "retain" and (a.case == "silicon" or a.net not in (None, 128, 204)):
        p.error(
            "The retained network expands the carbon or hot model into 128 or 204 species plus missing nuclei"
        )
    if a.retry_search and (a.case == "pms" or a.mesh != "fixed" or a.split != 0 or a.zones or a.initial):
        p.error("The retry experiment requires a whole-star restart, --mesh fixed and --split 0")
    if a.duration is not None and a.case == "pms":
        p.error("An elapsed-time endpoint requires a restart")
    if a.si_end is not None and a.case != "silicon":
        p.error("The central Si28 endpoint is supported on the silicon test only")
    if a.bisect_after is not None and (a.bisect_after < 1 or a.steps != a.bisect_after + 2):
        p.error("Use --bisect-after N with --steps N+2, for positive N")
    if a.bdf2 or a.time_tol is not None or a.bisect_after is not None:
        if a.case == "pms" or a.mesh != "fixed" or a.split != 0 or a.mlt not in ("Cox", "Henyey"):
            p.error("Use a restart, --mesh fixed, --split 0 and steady --mlt for the time experiments")
        if a.capture or a.zones or a.initial or a.audit or a.retry_search or a.mapping != "default":
            p.error("Time integration tests require a whole stellar step with ordinary retries and mapping")
    if a.time_tol is not None and not 0 < a.time_tol < 1:
        p.error("Time tolerance must be strictly between zero and one")
    if ((a.zones or a.initial) and (a.ref or a.save or a.capture)) or (
        a.audit and (not a.zones or a.case == "silicon")
    ):
        p.error("Zone comparisons run within one binary. Audit uses the 20 solar mass driver")
    if a.variable_t is not None and (not a.split or not a.split <= a.variable_t < math.inf):
        p.error("Set --split to a positive temperature at or below --variable-t")
    if a.split is not None and a.split < 0:
        p.error("Use zero for coupled burning or a positive split temperature")
    if any(v is not None and not 0 < v < math.inf for v in [a.dt, a.initial_dt, a.duration, a.eps, a.si_end, a.rtol]):
        p.error("dt, duration, tolerances and Si28 goal must be positive")
    if a.out.exists():
        p.error("Use a fresh output directory")
    deadline = start + a.budget
    if a.ref:
        left, right = a.out / "reference", a.out / "candidate"
        jobs = [(left, a.ref, a.base_mode), (right, a.binaries, a.mode)]
        for folder, binaries, mode in jobs[::-1] if a.reverse else jobs:
            run(
                folder,
                binaries,
                a,
                mode,
                deadline,
                bdf2=a.bdf2 and folder == right,
                retry_search=a.retry_search and folder == right,
            )
        result = compare(left, right, event=a.si_end is not None)
    else:
        result = run(a.out, a.binaries, a, a.mode, deadline, bdf2=a.bdf2, retry_search=a.retry_search)
    result["batch_seconds"] = time.monotonic() - start
    if result["batch_seconds"] > a.budget:
        raise TimeoutError("Budget exhausted in checks")
    report = json.dumps(result, indent=2, allow_nan=False)
    (a.out / "result.json").write_text(report + "\n")
    print(report)


if __name__ == "__main__":
    main()
