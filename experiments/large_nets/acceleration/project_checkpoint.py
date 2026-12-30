"""Prepare a fixed-size timing proxy from a MESA checkpoint (one composition table).

Production expansion retains missing nuclides. To benchmark exactly mesa_204.net
starting from a mesa_128.net profile, replace ONLY the traces of O14 and Ne18 by
nonnegative mixtures with the same charge and binding energy per baryon. Solve
independently for each missing species, making the projection linear. A different
network at a late snapshot is not the result of evolving with it from birth.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from retain import net_species

DATA = Path(__file__).resolve().parents[3] / "data"


def moments():
    """B/A differs from -mass excess/A by an affine function of Z/A."""
    result = {}
    for line in (DATA / "chem_data/isotopes.data").read_text().splitlines():
        row = line.split()
        if len(row) == 6 and row[0][0].isalpha():
            name, _, z, n, _, excess = row
            a = int(z) + int(n)
            result[name] = np.array([1., int(z)/a, -float(excess)/a])
    return result


def fit(target, features):
    """Minimum L2 norm change with equality constraints. Reject infeasible fits."""
    n = features.shape[1]
    if n < 3:
        return None
    fit = minimize(lambda x: (0.5 * (x @ x), x), np.full(n, 1.0/n), jac=True,
                   constraints=dict(type="eq", fun=lambda x: features @ x - target,
                                    jac=lambda x: features),
                   bounds=[(0., 1.)]*n, method="SLSQP", options=dict(ftol=1e-13))
    if fit.success and np.min(fit.x) >= 0 and np.max(abs(features @ fit.x-target)) < 1e-12:
        # Remove numerical noise on the active bounds and solve for the exact support.
        active = fit.x > 64*np.finfo(float).eps
        x = np.zeros(n)
        x[active] = np.linalg.lstsq(features[:, active], target, rcond=None)[0]
        if np.min(x) >= 0 and np.max(abs(features @ x - target)) < 1e-13:
            return x
    return None


def remap(x, source, names):
    info = moments()
    origin = np.array([info[k] for k in source])
    dest = np.array([info[k] for k in names])
    out = np.zeros((len(x), len(names)))
    missing = {}
    fresh = np.array([name not in source and name != "h1" for name in names])
    for i, name in enumerate(source):
        key = "h1" if name == "prot" else name
        if key in names:
            out[:, names.index(key)] += x[:, i]
            continue
        missing[key] = float(np.max(x[:, i]))
        if missing[key] == 0:
            continue
        for allowed in (fresh, np.ones(len(names), dtype=bool)):
            weights = fit(origin[i], dest[allowed].T)
            if weights is not None:
                out[:, allowed] += x[:, i, None]*weights
                break
        else:
            raise ValueError(f"Cannot represent {key} on this network. Retain it instead.")
    residual = np.max(abs(x.astype(np.longdouble) @ origin - out.astype(np.longdouble) @ dest), axis=0)
    if (not np.isfinite(out).all() or out.min() < 0 or max(residual) > 1e-13
            or max(abs(out.sum(axis=1)-1)) > 1e-8):
        raise ValueError("Invalid projection")
    return out, dict(missing_max_X=missing, mass_error=float(residual[0]), ye_error=float(residual[1]),
                     mass_excess_error_MeV_per_baryon=float(residual[2]))


def project(model, output, net):
    if model.resolve() == output.resolve():
        raise ValueError("Use a separate file for timing proxies")
    rows = model.read_text().splitlines(keepends=True)
    header = {}
    for start, line in enumerate(rows):
        tokens = line.split()
        if tokens and tokens[0] in ("net_name", "species", "n_shells"):
            header[tokens[0]] = start
        if tokens[:2] == ["lnd", "lnT"]:
            break
    else:
        raise ValueError("Missing model table")
    n, nz = (int(rows[header[key]].split()[1]) for key in ("species", "n_shells"))
    if any(row.strip() and row.split()[0].isdigit() for row in rows[start+1+nz:]):
        raise ValueError("Multiple models in checkpoint")
    names = net_species(DATA / "net_data/nets" / f"mesa_{net}.net")
    if len(names) != net or len(set(tokens[-n:])) != n:
        raise ValueError("Bad isotope list")
    lines = [row.split() for row in rows[start+1:start+1+nz]]
    if any(len(row) != len(tokens)+1 or int(row[0]) != i for i,row in enumerate(lines, 1)):
        raise ValueError("Wrong model table shape")
    x = np.array([[float(v.replace("D", "e")) for v in row[-n:]] for row in lines])
    out, report = remap(x, tokens[-n:], names)
    rows[header["net_name"]] = f"   net_name   'mesa_{net}.net'\n"
    rows[header["species"]] = f"   species   {net}\n"
    rows[start] = "   " + " ".join(tokens[:-n]+names) + "\n"
    for i, row in enumerate(lines):
        rows[start+1+i] = " ".join(row[:-n])+" "+" ".join(format(a, ".17e") for a in out[i])+"\n"
    output.parent.mkdir(exist_ok=True, parents=True)
    output.write_text("".join(rows))
    report.update(source_sha256=hashlib.sha256(model.read_bytes()).hexdigest(),
                  model_sha256=hashlib.sha256(output.read_bytes()).hexdigest(), network=net, zones=nz)
    output.with_suffix(".projection.json").write_text(json.dumps(report, indent=2)+"\n")
    for suffix in (".json", ".in"):
        aux = model.with_suffix(suffix)
        if aux.is_file():
            text = aux.read_text()
            if suffix == ".json":
                state = json.loads(text)
                state["net"] = f"mesa_{net}.net"
                text = json.dumps(state, indent=2)+"\n"
            output.with_suffix(suffix).write_text(text)
    print(output, report)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("model", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--net", type=int, choices=(128,204), default=204)
    args = parser.parse_args()
    project(args.model, args.out, args.net)


if __name__ == "__main__":
    main()
