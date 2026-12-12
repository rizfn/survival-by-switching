"""Line-integral-convolution (LIC) of the two environments' vector fields, plus the
switching orbit, for the 'two currents' cover concept.

Model (paper Eqs. 1-2), environment E in {1, 2}:
    dx/dt = r_E x (1 - x/K_E) - x y
    dy/dt = y (x - gamma_E)

Parameters: the paper's K and gamma, but the E1 prey grows 10x slower (r1 = 0.1
instead of 1).  This keeps gamma_E >= K_E (predator dies in each static environment)
and keeps the fast-switching rescue condition  gamma_bar < (r1+r2)/(r1/K1+r2/K2),
but it separates the E1 and E2 branches of the switching orbit, so the limit cycle
becomes a fat loop instead of a sliver (see readme).
"""
import numpy as np
import numba as nb

# (r, K, gamma)
E1 = np.array([0.1, 1.0, 1.1])
E2 = np.array([4.0, 2.0, 2.1])


# ----------------------------------------------------------------------------- dynamics
@nb.njit(cache=True)
def _rhs(x, ly, r, K, g):
    return r * x * (1 - x / K) - x * np.exp(ly), x - g


@nb.njit(cache=True)
def run_periodic(alpha, x, ly, t_max, p1, p2, nsub):
    """Periodic switching, dwell 1/alpha in E1 then 1/alpha in E2. RK4 in (x, ln y),
    nsub steps per dwell (switching times hit exactly). Returns (n, 3): x, ln y, env(0/1)."""
    h = 1.0 / alpha
    dt = h / nsub
    nh = int(t_max / h) + 1
    out = np.empty((nh * nsub + 1, 3))
    out[0, 0] = x; out[0, 1] = ly; out[0, 2] = 0
    k = 1
    for i in range(nh):
        e = i % 2
        r = p1[0] if e == 0 else p2[0]
        K = p1[1] if e == 0 else p2[1]
        g = p1[2] if e == 0 else p2[2]
        for j in range(nsub):
            a1, b1 = _rhs(x, ly, r, K, g)
            a2, b2 = _rhs(x + .5 * dt * a1, ly + .5 * dt * b1, r, K, g)
            a3, b3 = _rhs(x + .5 * dt * a2, ly + .5 * dt * b2, r, K, g)
            a4, b4 = _rhs(x + dt * a3, ly + dt * b3, r, K, g)
            x += dt / 6 * (a1 + 2 * a2 + 2 * a3 + a4)
            ly += dt / 6 * (b1 + 2 * b2 + 2 * b3 + b4)
            out[k, 0] = x; out[k, 1] = ly; out[k, 2] = e
            k += 1
    return out[:k]


def floquet_lambda(alpha, p1=E1, p2=E2, nsub=400):
    """Invasion exponent of a rare predator: mean of (x - gamma_E) on the y=0 cycle."""
    o = run_periodic(alpha, 1.5, -700.0, 60 / alpha + 100, p1, p2, nsub)
    n = 20 * nsub
    g = np.where(o[-n:, 2] == 0, p1[2], p2[2])
    return float(np.mean(o[-n:, 0] - g))


# ----------------------------------------------------------------------------- LIC
@nb.njit(inline='always')
def _dir(px, py, X0, sx, Y0, sy, r, K, g):
    """Unit direction of the field at pixel (px, py) (py grows downward)."""
    x = X0 + px / sx
    y = Y0 - py / sy
    u = (r * x * (1 - x / K) - x * y) * sx
    v = -(y * (x - g)) * sy
    n = np.sqrt(u * u + v * v)
    if n < 1e-30:
        return 0.0, 0.0
    return u / n, v / n


@nb.njit(inline='always')
def _sample(tex, px, py):
    H, W = tex.shape
    if px < 0 or py < 0 or px > W - 1.001 or py > H - 1.001:
        return 0.0, False
    i = int(py); j = int(px)
    fy = py - i; fx = px - j
    v = (tex[i, j] * (1 - fx) * (1 - fy) + tex[i, j + 1] * fx * (1 - fy)
         + tex[i + 1, j] * (1 - fx) * fy + tex[i + 1, j + 1] * fx * fy)
    return v, True


@nb.njit(parallel=True, cache=True)
def lic(noise, X0, sx, Y0, sy, par, L, step):
    """LIC: average the noise along the streamline through each pixel (Hann kernel,
    +-L pixels of arc length, RK2 tracing with the analytic field)."""
    H, W = noise.shape
    r, K, g = par[0], par[1], par[2]
    out = np.zeros((H, W))
    nstep = int(L / step)
    for i in nb.prange(H):
        for j in range(W):
            acc = 0.0
            wsum = 0.0
            v0, ok = _sample(noise, j + 0.0, i + 0.0)
            acc += v0; wsum += 1.0
            for sgn in (-1.0, 1.0):
                px = j + 0.0; py = i + 0.0
                for k in range(1, nstep + 1):
                    u1, w1 = _dir(px, py, X0, sx, Y0, sy, r, K, g)
                    if u1 == 0.0 and w1 == 0.0:
                        break
                    mx = px + 0.5 * step * sgn * u1
                    my = py + 0.5 * step * sgn * w1
                    u2, w2 = _dir(mx, my, X0, sx, Y0, sy, r, K, g)
                    # keep orientation continuous
                    if u2 * u1 + w2 * w1 < 0:
                        u2 = -u2; w2 = -w2
                    px += step * sgn * u2
                    py += step * sgn * w2
                    val, ok = _sample(noise, px, py)
                    if not ok:
                        break
                    s = k * step / L
                    wgt = 0.5 * (1 + np.cos(np.pi * s))
                    acc += wgt * val
                    wsum += wgt
            out[i, j] = acc / wsum
    return out
