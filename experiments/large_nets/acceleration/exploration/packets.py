"""Read whole MESA device batches exported by the isolated capture build."""

from pathlib import Path
import struct
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gpu"))
from plan import Network


def read(path):
    with Path(path).open("rb") as f:
        while header := f.read(28):
            n, m, w, count, limit, dt = struct.unpack("=5id", header)
            if not (1 <= n <= 1024 and 0 < m < 100000 and 0 < w <= m and 0 < count < 100000 and dt > 0):
                raise ValueError("Invalid capture")

            def matrix(width):
                return np.fromfile(f, dtype="f8", count=width * count).reshape(count, width)

            yield n, m, w, limit, dt, matrix(3 + n + m + 10 * w), matrix(10 + n)


def batches(folder, net):
    for i, (n, m, w, limit, dt, p, out) in enumerate(read(Path(folder) / "device.packets")):
        if (n, m, w) != (net.n, net.m, net.w):
            raise ValueError("Network does not match")
        yield i, dt, p, out


def load(folder):
    folder = Path(folder)
    net = Network(folder)
    with (folder / "initial.data").open() as f:
        if int(next(f).split()[2]) != net.n:
            raise ValueError("Abundance size mismatch")
        rows = [next(f).split() for _ in range(net.n)]
        assert [r[0] for r in rows] == net.labels
        net.energy = np.array([float(r[2]) for r in rows])
    net.nuclides = np.array([s + [net.n] * (4 - len(s)) for s in net.left])
    net.forward = np.flatnonzero(net.info[:, 1] > 0)
    net.protons = net.z / net.mass
    net.transfer = net.mass @ abs(net.S)
    return net


def screening(net, p, x):
    """Vectorized Chugunov screening factors for the saved strong rates."""
    t, rho = p[:, 0:1], p[:, 1:2]
    _, pi2, pi4, qe, kerg, amu, hbar = net.const[:7]
    nion = (x / net.mass).sum(axis=1, keepdims=True)
    abar = x.sum(axis=1, keepdims=True) / nion
    zbar = (x @ net.protons)[:, None] * abar
    mav = amu * abar
    ntot = rho / mav
    ae = (3 / (pi4 * zbar * ntot)) ** (1 / 3)
    result = np.ones((len(x), net.m))
    for second in [False, True]:
        a, b, c = net.info[:, 4:7].T
        mask = (a > 0) & (b > 0)
        if second:
            mask &= c > 0
            b = b + c
        a, b = a[mask], b[mask]
        aav = 0.5 * ae * (a ** (1 / 3) + b ** (1 / 3))
        tp = hbar * np.sqrt(pi4 * a * b * qe * qe * ntot / mav) / kerg
        tn = t / tp
        alpha = 0.5 * (1 - np.cos(np.pi * (tn - 0.1) / 0.1))
        tk = np.where(tn <= 0.1, 0.1 * tp, np.where(tn <= 0.2, (0.1 + 0.1 * alpha) * tp, t))
        zeta = (4 / 3 * (tp / tk) ** 2 / pi2) ** (1 / 3)
        g = a * b * qe * qe / (aav * tk * kerg)
        alpha = 0.5 * (1 - np.cos(np.pi * (g - 590) / 10))
        g = np.where(g >= 600, 600, np.where(g >= 590, (1 - alpha) * g + alpha * 600, g))
        u = g * (1 + 0.022 * zeta + (0.41 - 0.6 / g) * zeta**2 + (0.06 + 2.2 / g) * zeta**3) ** (-1 / 3)
        h = (
            u * np.sqrt(u) * (2.7822 / np.sqrt(98.34 + u) + (np.sqrt(3) - 2.7822 / np.sqrt(98.34)) / (1 + u))
            - 1.7476 * u * u / (66.07 + u)
            + 1.12 * u * u / (65 + u * u)
        )
        result[:, mask] *= np.where(zbar > 1, np.exp(np.minimum(h, 300)), 1)
    return result


def coefficients(net, p, x):
    """Return rate coefficients with symmetry factors at the requested X."""
    ratio = (x @ net.protons) / p[:, 2]
    raw = p[:, 3 + net.n : 3 + net.n + net.m].copy()
    coef = raw * screening(net, p, x) / net.q
    coef[:, net.info[:, 3] == 1] *= ratio[:, None]
    weak = net.weak >= 0
    rates = p[:, 3 + net.n + net.m :].reshape(len(x), 5, 2, net.w)
    u = 2 * np.log(ratio) / np.sqrt(net.const[8])
    if np.any(abs(u) > 2 + 1e-9):
        raise ValueError("outside weak-rate interpolation range")
    w = np.arange(-2, 3)
    l = np.ones((len(p), 5))
    for j in w:
        keep = w != j
        l[:, keep] *= (u[:, None] - j) / (w[keep] - j)
    lame = np.einsum("ij,ijk->ik", l, rates[:, :, 0, :])
    coef[:, weak] = np.where(lame < 1e-99, 0, lame)[:, net.weak[weak]] / net.q[weak]
    return coef


def product(net, x):
    y = np.column_stack((np.maximum(1e-30, x / net.mass), np.ones(len(x))))
    out = y[:, net.nuclides[:, 0]].copy()
    for j in range(1, 4):
        out *= y[:, net.nuclides[:, j]]
    return out
