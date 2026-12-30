"""Measure a change of network on the same saved star before any stellar step."""

import argparse
import json
from pathlib import Path

import numpy as np


def state(folder):
    meta = json.loads((folder / "run.json").read_text())
    with (folder / "initial.data").open() as f:
        model, nz, n, *_ = map(int, next(f).split())
        names, charge, q = zip(*(next(f).split() for _ in range(n)), strict=True)
        data = np.loadtxt(f, ndmin=2)
    if (
        data.shape != (nz, n + 4)
        or len(set(names)) != n
        or not np.isfinite(data).all()
        or not np.array_equal(data[:, 0], np.arange(1, nz + 1))
        or min(data[:, 1]) <= 0
    ):
        raise ValueError(f"Invalid initial state in {folder}")
    if meta["net"] != n or not meta["model_sha256"]:
        raise ValueError(f"Missing model identity or incorrect network in {folder}")
    return (
        (meta["model_sha256"], model),
        names,
        data,
        np.array(charge, dtype=np.longdouble),
        np.array(q, dtype=np.longdouble),
    )


def compare_networks(before, after, *, check_retained=False):
    key, a, x, z, q = state(before)
    other, b, y, w, u = state(after)
    if key != other or x.shape[0] != y.shape[0] or not np.allclose(x[:, 1], y[:, 1], rtol=1e-14, atol=0):
        raise ValueError("Expected the same saved model and mesh")
    dm = x[:, 1]
    if check_retained:
        # With no synthetic abundances, prot and h1 should add exactly
        # once. Confirm their charge and mass excess agree independently.
        expected = np.zeros_like(y[:, 4:], dtype=np.longdouble)
        for i, name in enumerate(a):
            target = "h1" if name == "prot" and name not in b else name
            if target not in b:
                raise ValueError(f"Missing original nuclide {name}")
            j = b.index(target)
            if (z[i], q[i]) != (w[j], u[j]):
                raise ValueError(f"Inconsistent nuclear properties for {name}")
            expected[:, j] += x[:, 4 + i]
        if not np.array_equal(x[:, 1:4], y[:, 1:4]):
            raise ValueError("Mesh, temperature or density changed during transfer")
        if not np.array_equal(y[:,4:], expected.astype(float)):
            raise ValueError("A shared abundance changed or a new abundance was seeded")
    names = np.union1d(a, b)
    change = np.zeros((len(dm), len(names)), dtype=np.longdouble)
    change[:, np.searchsorted(names, b)] = y[:, 4:]
    change[:, np.searchsorted(names, a)] -= x[:, 4:]

    # Form differences before taking moments. Subtracting totals near
    # 0.5 loses the small rounding error of a proton merge. Group the
    # two bookkeeping labels into a single physical species.
    charges = dict(zip(a, z, strict=True))
    excess = dict(zip(a, q, strict=True))
    for name, charge, value in zip(b, w, u, strict=True):
        if name in charges and (charge != charges[name] or value != excess[name]):
            raise ValueError(f"Nuclear properties changed for {name}")
        charges[name], excess[name] = charge, value
    physical = change.copy()
    if "prot" in names and "h1" in names:
        if charges["prot"] != charges["h1"] or excess["prot"] != excess["h1"]:
            raise ValueError("Proton labels have different physical properties")
        proton, hydrogen = np.searchsorted(names, ["prot", "h1"])
        physical[:, hydrogen] += physical[:, proton]
        physical[:, proton] = 0
    if check_retained:
        # Sum in the same order as the transfer, then compare with the
        # live double precision values. This includes sources with tiny X.
        physical = y[:, 4:].astype(np.longdouble) - expected
        names = b

    def report(v):
        j = abs(v).argmax()
        return dict(
            center=float(v[-1]),
            max_abs=float(abs(v[j])),
            worst_zone=int(j + 1),
            weighted_mean=float(dm @ v / dm.sum()),
            weighted_abs=float(dm @ abs(v) / dm.sum()),
        )

    # MESA chem_lib:get_Q returns MINUS the nuclide mass excess. A change
    # of composition here is a mapping artifact before time advances.
    return dict(
        model_sha256=key[0],
        model=key[1],
        networks=[len(a), len(b)],
        dropped=sorted(set(a) - set(b)),
        added=sorted(set(b) - set(a)),
        delta_sum_X=report(physical.sum(axis=1)),
        l1_X=report(abs(change).sum(axis=1)),
        physical_l1_X=report(abs(physical).sum(axis=1)),
        delta_ye=report(physical @ np.array([charges[k] for k in names])),
        delta_mass_excess_erg_g=report(-physical @ np.array([excess[k] for k in names])),
        delta_T=report(y[:, 2] - x[:, 2]),
        delta_rho=report(y[:, 3] - x[:, 3]),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("before", type=Path)
    p.add_argument("after", type=Path)
    p.add_argument(
        "--check-retained", action="store_true", help="Check each original isotope including protons"
    )
    a = p.parse_args()
    print(
        json.dumps(
            compare_networks(a.before, a.after, check_retained=a.check_retained), indent=2, allow_nan=False
        )
    )
