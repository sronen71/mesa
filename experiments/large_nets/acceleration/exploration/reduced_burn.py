"""Short full and reduced BDF integrations from recorded MESA substeps.

This tests the cost in steps when equilibrated links become algebraic.
It does not replace the MESA burner. Use the same screened rate evaluation
and tolerances in either system, plus an independent recorded endpoint.
"""

import argparse
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import qr

from equilibrium import forest, geometry, loss, reconstruct
from packets import coefficients, load, product
from qse import links
from report import write


class Invalid(Exception):
    pass


class Integration:
    def __init__(self, net, pkt, x0, idx, tol):
        self.net = net
        self.p = pkt[None]
        self.y0 = x0 / net.mass
        self.sel = idx
        self.ncalls = 0
        self.tol = tol
        self.stoich = net.S.astype(float)
        self.react = net.R.T.astype(float)
        self.dim = net.n - len(idx)
        self.free = np.arange(net.n)
        if not len(idx):
            return
        self.stoich[:, idx] = 0
        self.stoich[:, idx + 1] = 0
        self.nu = net.S[:, idx].astype(float)
        self.used = np.flatnonzero(self.nu.any(1))
        self.s = self.nu[self.used]
        self.z0 = self.y0[self.used]
        if self.z0.min() <= 0:
            raise Invalid("absent reactant")
        # Choose independent eliminated species by weighted QR. Work with
        # increments around the initial state to avoid differencing totals.
        piv = qr((self.s.T / np.sqrt(self.z0)), mode="economic", pivoting=True)[2][: len(idx)]
        dep = self.used[piv]
        self.free = np.setdiff1d(np.arange(net.n), dep)
        self.left = np.eye(net.n)[self.free]
        self.left[:, dep] = -self.nu[self.free] @ np.linalg.inv(self.nu[dep])
        if np.max(abs(self.left @ self.nu)) > 1e-10:
            raise Invalid("dependent links")
        self.inject = np.eye(net.n)[:, self.free]
        self.initial = self.tangent(self.y0)

    def tangent(self, y):
        v = self.s.T / y[self.used]
        g = v @ self.s
        scale = 1 / np.sqrt(g.diagonal())
        correction = scale[:, None] * np.linalg.solve(
            g * scale[:, None] * scale[None, :], scale[:, None] * (v @ self.inject[self.used])
        )
        return self.inject - self.nu @ correction

    def rates(self, y):
        x = np.minimum(1.0, np.maximum(y, 1.0e-30) * self.net.mass)
        if not np.all(np.isfinite(x)) or abs(x.sum() - 1) > 1e-5:
            raise Invalid("composition")
        try:
            c = coefficients(self.net, self.p, x[None])[0]
        except ValueError as exc:
            raise Invalid("weak interpolation") from exc
        return c * product(self.net, x[None])[0]

    def unpack(self, z):
        if not len(self.sel):
            y = self.y0 + z
            return y, self.rates(y)
        y = self.y0 + self.initial @ z
        # Constrain only the species in the forest. Reject invalid stages
        # rather than erasing a negative abundance and losing mass.
        for _ in range(4):
            if y[self.used].min() <= 0:
                raise Invalid("unphysical group trial")
            flux = self.rates(y)
            a, b = flux[self.sel], flux[self.sel + 1]
            if np.minimum(a, b).min() <= 0:
                raise Invalid("inactive link")
            r = np.log(a / b)
            if abs(r).max() <= 1.0e-10:
                return y, flux
            v = reconstruct(self.s, y[self.used], r)
            if v is None:
                raise Invalid("reconstruction")
            y[self.used] = v
        raise Invalid("screened balance")

    def fun(self, t, z):
        self.ncalls += 1
        if self.ncalls > 400:
            raise Invalid("evaluation cap")
        y, flux = self.unpack(z)
        dy = self.stoich @ flux
        return self.left @ dy if len(self.sel) else dy

    def jac(self, t, z):
        # A quasi-Newton derivative as in the production fixed-T solve,
        # with screening and weak coefficients held at their current values.
        y, flux = self.unpack(z)
        j = self.stoich @ (flux[:, None] * self.react)
        j /= np.maximum(y, 1.0e-30)
        if len(self.sel):
            return self.left @ j @ self.tangent(y)
        return j

    def evolve(self, h):
        s = self.net.const[9]
        atol = self.tol * np.maximum(s, self.y0[self.free])
        sol = solve_ivp(
            self.fun, [0.0, h], np.zeros(self.dim), jac=self.jac, method="BDF", atol=atol, rtol=self.tol
        )
        if not sol.success:
            raise Invalid("BDF failure")
        x = self.unpack(sol.y[:, -1])[0] * self.net.mass
        if abs(x.sum() - 1) > self.net.const[8] * s or np.min(x) < -self.net.const[8] * s:
            raise Invalid("endpoint conservation")
        return x, len(sol.t) - 1, sol.nfev, sol.nlu


def run(net, folder, case, count, tighten):
    data = np.load(folder / "balance.npz")
    p = np.load(folder / "substeps.npz")["p"]
    f, l, r = links(net)
    active, fs, rs, x0, x1, h, ids, k = [
        data[key] for key in ("entry", "fs", "rs", "x0", "x1", "h", "ids", "k")
    ]
    eps, scale = net.const[8:10]
    # Select a range of temperatures before looking at any endpoint.
    zones = np.unique(ids[active.sum(1) > 1])
    for zone in zones[np.unique(np.linspace(0, len(zones) - 1, count, dtype=int))]:
        rows = np.flatnonzero(ids == zone)
        candidates = rows[np.argsort(-active[rows].sum(1), kind="stable")]
        idx = None
        for i in candidates:
            sel = forest(l, r, np.flatnonzero(active[i]), np.minimum(fs[i], rs[i]), net.n)
            if len(sel) < 2:
                continue
            s = net.S[:, f[sel]].astype(float)
            used = s.any(1)
            if x0[i, used].min() <= 0:
                continue
            if geometry(s[used], x0[i, used], net.mass[used], fs[i, sel], rs[i, sel], h[i]) >= -np.log(eps):
                idx = f[sel]
                break
        if idx is None:
            continue
        row = dict(
            case=case,
            net=net.n,
            tolerance=eps / tighten,
            zone_rank=zone,
            step=k[i],
            t9=p[zone, 0] / 1e9,
            dt=h[i],
            eliminated=len(idx),
            status="ok",
            steps_full=None,
            steps_qse=None,
            calls_full=None,
            calls_qse=None,
            lu_full=None,
            lu_qse=None,
            full_error=None,
            qse_error=None,
            abs_X=None,
            abs_Ye=None,
            energy_error_erg_g=None,
            loss_error_erg_g_s=None,
        )
        a = None
        for name, chosen in [("full", np.empty(0, int)), ("qse", idx)]:
            try:
                test = Integration(net, p[zone], x0[i], chosen, eps / tighten)
                x, steps, nfev, nlu = test.evolve(h[i])
            except (Invalid, ArithmeticError, np.linalg.LinAlgError) as exc:
                row["status"] = name + " " + str(exc)
                break
            row["steps_" + name] = steps
            row["calls_" + name] = nfev
            row["lu_" + name] = nlu
            row[name + "_error"] = np.max(abs(x - x1[i]) / np.maximum(net.mass * scale, x0[i])) / eps
            if a is None:
                a = x
            else:
                dx = x - a
                dloss = loss(net, p[[zone]], x[None])[0] - loss(net, p[[zone]], a[None])[0]
                row.update(
                    abs_X=abs(dx).max(),
                    abs_Ye=abs(dx @ net.protons),
                    energy_error_erg_g=abs(dx @ net.energy - h[i] * dloss),
                    loss_error_erg_g_s=abs(dloss),
                )
        yield row


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("out", type=Path)
    ap.add_argument("descriptor", type=Path)
    ap.add_argument("--sample", nargs=2, action="append", required=True, metavar=("CASE", "FOLDER"))
    ap.add_argument("--count", type=int, default=12)
    ap.add_argument("--tighten", type=float, default=1)
    opt = ap.parse_args()
    if opt.tighten < 1:
        ap.error("Only tighter controls supported")
    net = load(opt.descriptor)
    rows = []
    for case, folder in opt.sample:
        group = list(run(net, Path(folder), case, opt.count, opt.tighten))
        print(case, len(group), [(r["status"], r["steps_full"], r["steps_qse"]) for r in group], flush=True)
        rows.extend(group)
        if rows:
            write(opt.out, rows)
