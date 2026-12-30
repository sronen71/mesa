// Fixed-temperature, fixed-density MESA zone experiment. All evolution is FP64.
// The host supplies the network's sparse algebra, independent of each stellar model.
#define D __device__ __forceinline__
constexpr int WARPS = THREADS / 32;
D int lane() { return threadIdx.x & 31; }
D int warp() { return threadIdx.x >> 5; }
D int lo(int x) { return x & 65535; }
D int hi(int x) { return x >> 16; }
template <bool maxval = false> D double wsum(double x) {
#pragma unroll
    for (int i = 16; i > 0; i /= 2) {
        double b = __shfl_down_sync(0xffffffff, x, i);
        x = maxval ? fmax(x, b) : x + b;
    }
    return x;
}
template <bool maxval = false> D double reduce(double x, double *buf) {
    double y = wsum<maxval>(x);
    if (lane() == 0)
        buf[warp()] = y;
    __syncthreads();
    if (warp() == 0) {
        double z = wsum<maxval>(lane() < WARPS ? buf[lane()] : 0.);
        if (lane() == 0)
            buf[WARPS] = z;
    }
    __syncthreads();
    return buf[WARPS];
}

struct DD {
    double a, b;
    D void add(double v, double r) {
        double y = a + v, q = y - a;
        b += ((a - (y - q)) + (v - q)) + r;
        a = y;
    }
    D void gather() {
#pragma unroll
        for (int i = 16; i > 0; i /= 2) {
            double v = __shfl_down_sync(0xffffffff, a, i), r = __shfl_down_sync(0xffffffff, b, i);
            add(v, r);
        }
    }
};

struct System {
    const int *p;
    const double *c, *in;
    double *lu, *flux, *screen, *y, *delta, *f, *v, *tmp, *buf;
    double *jac, *coeff;
    double mass, z;
    int t;
    D System(const int *ip, const double *cp, const double *inp, double *sm, double *g)
        : p(ip), c(cp), in(inp), lu(sm), flux(lu + NLU), screen(flux + 2 * NF), y(screen + NS),
          delta(y + N + 1), f(delta + N), v(f + N), tmp(v + N), buf(tmp + N), jac(g), coeff(g + NNZ),
          mass(threadIdx.x < N ? c[11 + threadIdx.x] : 0.),
          z(threadIdx.x < N ? c[11 + N + threadIdx.x] : 0.), t(threadIdx.x) {}
    D double screening(int a, int b, double abar, double zbar) const {
        if (!a || zbar <= 1.)
            return 1.;
        const double *root = c + 11 + 2 * N + 9 + 64;
        double pi2 = c[1], pi4 = c[2], qe = c[3], kerg = c[4], amu = c[5], hbar = c[6];
        double T = in[0], rho = in[1], mav = amu * abar, ntot = rho / mav;
        double ae = pow(3. / (pi4 * zbar * ntot), 1. / 3.);
        double aav = .5 * (ae * root[a] + ae * root[b]), ab = a * b;
        double tp = hbar * sqrt(pi4 * ab * qe * qe * ntot / mav) / kerg;
        double tn = T / tp, tk = T;
        if (tn <= .1)
            tk = .1 * tp;
        else if (tn <= .2) {
            double alpha = .5 * (1. - cospi((tn - .1) / .1));
            tk = (1. - alpha) * (.1 * tp) + alpha * (.2 * tp);
        }
        double zeta = pow((4. / 3.) * (tp * tp) / (pi2 * tk * tk), 1. / 3.);
        double gam = ab * qe * qe / (aav * tk * kerg);
        if (gam >= 600.)
            gam = 600.;
        else if (gam >= 590.) {
            double alpha = .5 * (1. - cospi((gam - 590.) / 10.));
            gam = (1. - alpha) * gam + alpha * 600.;
        }
        double z2 = zeta * zeta;
        double gt =
            gam * pow(1. + .022 * zeta + (.41 - .6 / gam) * z2 + (.06 + 2.2 / gam) * (z2 * zeta), -1. / 3.);
        double gt2 = gt * gt;
        double h =
            gt * sqrt(gt) * (2.7822 / sqrt(98.34 + gt) + (sqrt(3.) - 2.7822 / sqrt(98.34)) / (1. + gt)) -
            1.7476 * gt2 / (66.07 + gt) + 1.12 * gt2 / (65. + gt2);
        if (h >= 300.)
            h = 300.;
        return exp(h);
    }
    D double interp(int i, double u) const {
        const double *w = in + 3 + N + M + i;
        // Lagrange grid in log(rho*Ye). The caller rejects extrapolation.
        double a = u - 2., b = u - 1., d = u + 1., e = u + 2.;
        return (a * b * u * d / 24.) * w[0] - (a * b * u * e / 6.) * w[2 * NW] +
               (a * b * d * e / 4.) * w[4 * NW] - (a * u * d * e / 6.) * w[6 * NW] +
               (b * u * d * e / 24.) * w[8 * NW];
    }
    template <bool build> D DD term(int i, double ratio, double u) const {
        const int *r = p + RXN + 4 * i;
        int w = (hi(r[3]) & 1023) - 1;
        double k;
        if (w < 0) {
            k = in[3 + N + i];
            if (hi(r[3]) >= 1024)
                k *= ratio;
            k *= screen[lo(r[2])] * screen[hi(r[2])];
        } else {
            k = interp(w, u);
            if (k < 1.e-99)
                k = 0.;
        }
        int q = lo(r[3]);
        if (build)
            coeff[i] = k / q;
        double a = y[lo(r[0])] * y[hi(r[0])];
        if (hi(r[1]) != N)
            a *= y[lo(r[1])] * y[hi(r[1])];
        else
            a *= y[lo(r[1])];
        if (q != 1)
            a /= q;
        double x = a * k;
        return {x, fma(a, k, -x)};
    }
    D DD rhs_row(int j, int start, int stride) const {
        DD v1 = {0., 0.};
        int last = p[RHSP + j + 1];
        for (int l = p[RHSP + j] + start; l < last; l += stride) {
            int e = p[RHSQ + l], i = lo(e);
            double s = hi(e) - 8;
            v1.add(s * flux[i], s * flux[NF + i]);
        }
        return v1;
    }
    D double jac_row(int j, int start, int stride) const {
        double total = 0.;
        int last = p[DJP + j + 1];
        for (int l = p[DJP + j] + start; l < last; l += stride) {
            const int *a = p + DJQ + 3 * l;
            double d = coeff[lo(a[0])] * (hi(a[0]) - 32);
            total += d * (y[lo(a[1])] * y[hi(a[1])] * y[a[2]]);
        }
        return total;
    }
    // Evaluate the RHS using the same internal-stage extension as net_burn.
    template <bool build> D int evaluate(double state, double &out, double &coord) const {
        double yi = fmax(1.e-30, fmin(state, 1.));
        double x = yi * mass, yi1 = t < N ? x / mass : 0.;
        if (t == 0)
            y[N] = 1.;
        if (t < N) {
            y[t] = fmin(1., x) / mass;
            delta[t] = state - yi;
        }
        if (__syncthreads_or(!isfinite(state)))
            return 1;
        double sumx = reduce(x, buf), nion = reduce(yi1, buf), e = reduce(yi1 * z, buf);
        double abar = sumx / nion, zbar = e * abar;
        double ratio = (zbar / abar) / in[2];
        coord = log(ratio) * 2. / sqrt(c[8]);
        if (!isfinite(coord) || fabs(coord) > 2.)
            return 2;
        if (t < NS)
            screen[t] = screening(p[SCREEN + 2 * t], p[SCREEN + 2 * t + 1], abar, zbar);
        __syncthreads();
        for (int j = t; j < NF; j += THREADS) {
            int a = p[PAIR + j], i = lo(a);
            DD val = term<build>(i, ratio, coord);
            if (hi(a)) {
                DD r = term<build>(i + 1, ratio, coord);
                val.add(-r.a, -r.b);
            }
            flux[j] = val.a;
            flux[j + NF] = val.b;
        }
        __syncthreads();
        if (t < N && p[RHSP + t + 1] - p[RHSP + t] <= 64) {
            DD val = rhs_row(t, 0, 1);
            f[t] = val.a + val.b;
        }
        for (int j = warp(); j < NH; j += WARPS) {
            int row = p[HUBS + j];
            DD val = rhs_row(row, lane(), 32);
            val.gather();
            if (lane() == 0)
                f[row] = val.a + val.b;
        }
        if (build) {
            for (int j = t; j < NNZ; j += THREADS)
                if (p[DJP + j + 1] - p[DJP + j] <= 64)
                    jac[j] = jac_row(j, 0, 1);
            for (int j = warp(); j < NJH; j += WARPS) {
                int k = p[JHUBS + j];
                double b = wsum(jac_row(k, lane(), 32));
                if (lane() == 0)
                    jac[k] = b;
            }
        }
        __syncthreads();
        out = t < N ? f[t] : 0.;
        if (!build && __syncthreads_or(t < N && state != yi)) {
            if (t < N) {
                for (int k = p[JROWP + t]; k < p[JROWP + t + 1]; k++) {
                    int a = p[JROWQ + k];
                    double d = delta[hi(a)];
                    if (d != 0.)
                        out += jac[lo(a)] * d;
                }
            }
        }
        __syncthreads();
        return 0;
    }
    D double initial_rate(double y0, double f0) const {
        double scale = fmax(fabs(y0), c[9]);
        if (t < N)
            tmp[t] = fabs(f0);
        __syncthreads();
        double curvature = 0.;
        if (t < N)
            for (int k = p[JROWP + t]; k < p[JROWP + t + 1]; k++) {
                int ij = p[JROWQ + k];
                curvature += fabs(jac[lo(ij)]) * tmp[hi(ij)];
            }
        double rate = fmax(fabs(f0) / scale, sqrt(.5 * curvature / scale));
        return reduce<true>(rate, buf);
    }
    D bool factor(double h) const {
        for (int i = t; i < NLU; i += THREADS) {
            double a = i < NNZ ? -h * jac[i] : 0.;
            lu[i] = i < N ? 1. + a : a;
        }
        __syncthreads();
        for (int z = 0; z < LEVELS; z++) {
            int start = p[RANGES + 2 * z], last = p[RANGES + 2 * z + 2], first = p[RANGES + 2 * z + 1],
                end = p[RANGES + 2 * z + 3];
            for (int j = start + t; j < last; j += THREADS) {
                int item = p[SCALE + j];
                lu[lo(item)] /= lu[hi(item)];
            }
            __syncthreads();
            for (int j = first + t; j < end; j += THREADS) {
                int item = p[CHANGE + 2 * j], l = p[CHANGE + 2 * j + 1];
                double a = lu[lo(item)];
                for (int r = l; r < l + hi(item); r++) {
                    int q = p[PRODUCT + r];
                    a = fma(-lu[lo(q)], lu[hi(q)], a);
                }
                lu[lo(item)] = a;
            }
            __syncthreads();
        }
        if (t < N)
            lu[t] = 1. / lu[t];
        return !__syncthreads_or(t < N && (!isfinite(lu[t]) || lu[t] == 0.));
    }
    template <bool back> D void triangle() const {
        int ptr = back ? BWDP : FWDP, cols = back ? BWDQ : FWDQ;
        for (int q = 0; q < LEVELS; q++) {
            int z = back ? LEVELS - 1 - q : q;
            int start = p[LEVELP + z], last = p[LEVELP + z + 1];
            for (int g = start + warp(); g < last; g += WARPS) {
                int i = p[LEVELQ + g];
                double s = 0.;
                for (int k = p[ptr + i] + lane(); k < p[ptr + i + 1]; k += 32) {
                    int el = p[cols + k];
                    s = fma(lu[lo(el)], v[hi(el)], s);
                }
                s = wsum(s);
                if (lane() == 0)
                    v[i] = (v[i] - s) * (back ? lu[i] : 1.);
            }
            __syncthreads();
        }
    }
    D double solve(double b) const {
        if (t < N)
            v[t] = b;
        __syncthreads();
        triangle<false>();
        triangle<true>();
        return t < N ? v[t] : 0.;
    }
    D double residual(double h, double b, double sol, double &r) const {
        r = b;
        double scale = fabs(b);
        if (t < N) {
            for (int k = p[JROWP + t]; k < p[JROWP + t + 1]; k++) {
                int e = p[JROWQ + k];
                double a = (-h * jac[lo(e)]) + (hi(e) == t ? 1. : 0.);
                double v1 = v[hi(e)];
                r = fma(-a, v1, r);
                scale += fabs(a * v1);
            }
        }
        double err = fabs(r) / fmax(1.e-300, scale);
        return reduce<true>(isfinite(sol) && isfinite(err) ? err : 1., buf);
    }

    // One defect correction with the same factors often recovers an accurate
    // solution. The original componentwise backward-error test is mandatory.
    D bool solve_checked(double h, double b, double &sol, double &largest) const {
        constexpr double bound = 32. * N * 0x1p-52;
        sol = solve(b);
        double r;
        double error = residual(h, b, sol, r);
        if (error > bound) {
            sol += solve(r);
            if (t < N)
                v[t] = sol;
            __syncthreads();
            error = residual(h, b, sol, r);
        }
        largest = fmax(largest, error);
        return error <= bound;
    }

    D double alf(int k, int j) const { return c[11 + 2 * N + 9 + 8 * k + j]; }
    D double cost(int k) const { return c[11 + 2 * N + k]; }
    D int evolve(double *out, int limit) const {
        double end = c[10], eps = c[8], odescal = c[9];
        double start = t < N ? in[3 + t] / mass : 0., state = start;
        double tol = fmax(eps * odescal, N * 0x1p-52 * reduce(fabs(start) * mass, buf));
        int opt = KMAX, num = 0, evals = 0, factors = 0, rejects = 0;
        double x = 0., h = 0., first_h = 0., largest = 0., coord = 0., maxcoord = 0., maxdefect = 0.;
        while (x < end) {
            if (++num > limit)
                return 4;
            double initial = state, f0;
            int status = evaluate<true>(initial, f0, coord);
            if (status)
                return status;
            maxcoord = fmax(maxcoord, fabs(coord));
            double scale = fmax(odescal, fabs(initial));
            if (num == 1) {
                h = fmin(end, fmax(1.e-28, sqrt(eps) / initial_rate(initial, f0)));
                first_h = h;
            }
            bool first = (num == 1 || x + h > end);
            if (first)
                opt = KMAX;
            if (x + h > end)
                h = end - x;
            bool accepted = false, shrunk = false;
            double err[8] = {0.}, table[8], change = 0.;
            while (!accepted) {
                if (x + h == x || h < 1.e-28 || !isfinite(h))
                    return 5;
                double red = 0.;
                for (int k = 1; k <= KMAX; k++) {
                    int steps = p[SEQ + k];
                    double ds = h / steps;
                    if (++factors > limit * 8LL)
                        return 6;
                    if (!factor(ds))
                        return 3;
                    double b = ds * f0, d;
                    if (!solve_checked(ds, b, d, largest))
                        return 7;
                    double value = initial + d;
                    for (int step = 1; step <= steps; step++) {
                        double rate;
                        status = evaluate<false>(value, rate, coord);
                        if (status)
                            return status;
                        maxcoord = fmax(maxcoord, fabs(coord));
                        ++evals;
                        if (evals > limit * 100LL)
                            return 8;
                        b = ds * rate - d;
                        double inc;
                        if (!solve_checked(ds, b, inc, largest))
                            return 7;
                        if (step == steps)
                            value += inc;
                        else {
                            d += 2. * inc;
                            value += d;
                        }
                    }
                    // Extrapolate the sequence of modified midpoint solutions to zero step.
                    double seq = value, dy = value;
                    for (int j = 1; j < k; j++) {
                        double old = h / p[SEQ + k - j], gap = 1. / (old * old - ds * ds);
                        double q = table[j];
                        table[j] = dy;
                        double diff = seq - q;
                        dy = (ds * ds * gap) * diff;
                        seq = (old * old * gap) * diff;
                        value += dy;
                    }
                    table[k] = dy;
                    if (k == 1)
                        continue;
                    if (__syncthreads_or(!isfinite(value) || !isfinite(dy)))
                        return 1;
                    double local = fabs(dy / scale);
                    double mag = local * (.25 * steps * steps);
                    if (k > 2) {
                        double tail = (mag < .5 * change) ? mag * (mag / (change - mag)) : mag;
                        local = fmax(local, tail);
                    }
                    change = mag;
                    double error = fmax(1.e-30, reduce<true>(local, buf)) / eps;
                    double drift = fabs(reduce(mass * (fmax(0., value) - start), buf));
                    double neg = reduce(-mass * fmin(value, 0.), buf);
                    error = fmax(error, fmax(drift, neg) / tol);
                    int m = k - 1;
                    err[m] = pow(error / .25, 1. / (2 * m + 1));
                    if (k < opt - 1 && !first)
                        continue;
                    if (error < 1.) {
                        accepted = true;
                        state = fmax(0., value);
                        maxdefect = fmax(maxdefect, fmax(drift, neg));
                        x += h;
                        double best = 1.e35, fac = 1.;
                        for (int i = 1; i <= m; i++) {
                            double f = fmax(err[i], .1), w = f * cost(i + 1);
                            if (w < best) {
                                best = w;
                                fac = f;
                                opt = i + 1;
                            }
                        }
                        if (opt >= k && opt != KMAX && !shrunk) {
                            double f = fmax(fac / alf(opt - 1, opt), .1);
                            if (cost(opt + 1) * f <= best) {
                                fac = f;
                                ++opt;
                            }
                        }
                        h /= fac;
                        break;
                    }
                    if (k == KMAX || k == opt + 1)
                        red = .7 / err[m];
                    else if (k == opt) {
                        if (alf(opt - 1, opt) < err[m])
                            red = 1. / err[m];
                    } else if (opt == KMAX) {
                        if (alf(m, KMAX - 1) < err[m])
                            red = alf(m, KMAX - 1) * .7 / err[m];
                    } else if (alf(m, opt) < err[m])
                        red = alf(m, opt - 1) / err[m];
                    if (red > 0.)
                        break;
                }
                if (!accepted) {
                    h *= fmin(.7, fmax(1.e-5, red));
                    shrunk = true;
                    if (++rejects > limit)
                        return 9;
                }
            }
        }
        state = fmax(0., state);
        double f1;
        int status = evaluate<false>(state, f1, coord);
        if (status)
            return status;
        double loss = 0.;
        for (int i = t; i < M; i += THREADS) {
            int w = (hi(p[RXN + 4 * i + 3]) & 1023) - 1;
            if (w >= 0) {
                int nuc = lo(p[RXN + 4 * i]);
                loss += y[nuc] * interp(w, coord) * interp(w + NW, coord);
            }
        }
        loss = reduce(loss, buf) * c[7];
        if (t == 0) {
            out[1] = num;
            out[2] = evals + 1;
            out[3] = factors;
            out[4] = rejects;
            out[5] = first_h;
            out[6] = largest;
            out[7] = maxcoord;
            out[8] = loss;
            out[9] = maxdefect;
        }
        if (t < N)
            out[10 + t] = state * mass;
        return 0;
    }
};
extern "C" __global__ void integrate(const int *p, const double *c, const double *input, double *g,
                                     double *output, int limit) {
    extern __shared__ double sm[];
    int b = blockIdx.x;
#ifdef MESA_GPU_TRACE
    unsigned long long start = 0, finish = 0;
    if (threadIdx.x == 0)
        asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(start));
#endif
    System s(p, c, input + b * (3 + N + M + 10 * NW), sm, g + b * (NNZ + M));
    int code = s.evolve(output + b * (N + 10), limit);
    if (threadIdx.x == 0) {
        output[b * (N + 10)] = code;
        if (code != 0)
            output[b * (N + 10) + 1] = 0.;
#ifdef MESA_GPU_TRACE
        // Two optional diagnostic slots, never used for endpoint validation.
        asm volatile("mov.u64 %0, %%globaltimer;" : "=l"(finish));
        output[b * (N + 10) + 5] = 1.e-9 * start;
        output[b * (N + 10) + 8] = 1.e-9 * finish;
#endif
    }
}
