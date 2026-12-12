"""'Two currents' cover: LIC textures of the two environments' flows + the switching orbit.

    python cover_dark.py [--preview] [--variant nightbands|night|paper] [--format square|portrait]

Canvas = the (x, y) phase plane, linear axes, prey x horizontal, predator y vertical,
floor y = 0 near the bottom edge.  Each environment's vector field is rendered as a
line-integral-convolution of sparse noise (E1 cool, E2 warm, added like two
long-exposure light trails).  On top:
  * the periodic-switching limit cycle (alpha = 0.15), coloured by the environment
    that is active along it;
  * the transient of a rare predator seeded just above the E1 death point, rising
    onto the cycle;
  * 'ghost' continuations: from each switching corner, the path the system would take
    if the environment never switched again -> drains to that environment's own
    death point (K_E, 0) on the floor.
All curves are RK4 integrations of the model (lic_core.py).
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lic_core import E1, E2, lic, run_periodic, floquet_lambda  # noqa: E402

ROOT = HERE.parent
DATA = ROOT / 'data'
PLOTS = ROOT / 'plots'
ALPHA = 0.15
NSUB = 1200


# ----------------------------------------------------------------------------- geometry
class Frame:
    """Maps phase-plane (x, y) to pixel coordinates (px right, py down)."""

    def __init__(self, W, H, xa, xb, ytop, ffloor):
        self.W, self.H = W, H
        self.xa, self.xb, self.ytop = xa, xb, ytop
        self.sx = W / (xb - xa)
        self.sy = H * (1 - ffloor) / ytop
        self.Y0 = ytop
        self.floor_py = ytop * self.sy

    def px(self, x, y):
        return (x - self.xa) * self.sx, (self.Y0 - y) * self.sy

    def grids(self):
        yy = (self.Y0 - (np.arange(self.H) + .5) / self.sy)[:, None] * np.ones((1, self.W))
        xx = (self.xa + (np.arange(self.W) + .5) / self.sx)[None, :] * np.ones((self.H, 1))
        return xx, yy


FORMATS = {
    # inches, phase-plane window: x in [xa, xb], y in [0, ytop], floor at fraction ffloor
    'portrait': dict(size=(8.5, 11.0), xa=0.56, xb=2.22, ytop=0.235, ffloor=0.085),
    'square': dict(size=(10.0, 10.0), xa=0.50, xb=2.28, ytop=0.215, ffloor=0.085),
}


# ----------------------------------------------------------------------------- textures
def textures(fr, scale, seed=7, density=0.010, Lfrac=0.085):
    """Sparse-noise LIC of E1 and E2 (cached).  scale = px per preview px."""
    tag = f'W{fr.W}_H{fr.H}_x{fr.xa}-{fr.xb}_y{fr.ytop}_s{seed}_d{density}_L{Lfrac}'
    f = DATA / f'lic_{tag}.npz'
    if f.exists():
        d = np.load(f)
        return d['S1'], d['S2']
    rng = np.random.default_rng(seed)
    # point density per *preview* pixel area -> per pixel at this scale
    seeds = (rng.random((fr.H, fr.W)) < density / scale**2).astype(float)
    seeds *= 0.55 + 0.45 * rng.random((fr.H, fr.W))          # varied strand brightness
    noise = gaussian_filter(seeds, 0.75 * scale)
    noise /= noise.max()
    L = Lfrac * fr.W
    S1 = lic(noise, fr.xa, fr.sx, fr.Y0, fr.sy, E1, L, 0.5 * scale)
    S2 = lic(noise, fr.xa, fr.sx, fr.Y0, fr.sy, E2, L, 0.5 * scale)
    DATA.mkdir(exist_ok=True)
    np.savez_compressed(f, S1=S1.astype(np.float32), S2=S2.astype(np.float32))
    return S1, S2


def stretch(S, lo, hi, g):
    a, b = np.percentile(S, [lo, hi])
    return np.clip((S - a) / (b - a), 0, 1) ** g


# ----------------------------------------------------------------------------- dynamics
def trajectories():
    cyc = run_periodic(ALPHA, 1.6, np.log(0.08), 60 / ALPHA, E1, E2, NSUB)[-2 * NSUB - 1:]
    # rare predator seeded just above the E1 death point, starting in E2 (summer arrives)
    tr = run_periodic(ALPHA, 1.0, np.log(2.5e-3), 6 / ALPHA, E2, E1, NSUB)
    tr[:, 2] = 1 - tr[:, 2]
    # ghosts: from each switching corner, continue in the same environment for ever
    e = cyc[:, 2]
    sw = np.where(np.diff(e) != 0)[0]
    ghosts = []
    for i in sw:
        env = int(e[i])                       # environment that was active before the switch
        p = E1 if env == 0 else E2
        g = run_periodic(1 / 400., cyc[i, 0], cyc[i, 1], 120, p, p, 60000)
        g[:, 2] = env
        g = g[np.exp(g[:, 1]) > 1e-5]
        ghosts.append(g)
    return cyc, tr, ghosts


# ----------------------------------------------------------------------------- styles
VARIANTS = {
    'night': dict(bg=[0.008, 0.011, 0.024], k1=[0.22, 0.52, 1.00], k2=[1.00, 0.46, 0.13],
                  tex=0.62, gamma=1.3, vig0=0.12, vigR=0.50, moat=0.55, moat_sig=10, pool=(0.06, 0.010, 0.35),
                  c1=[0.30, 0.68, 1.00], c2=[1.00, 0.58, 0.18],
                  cyc_w=4.5, core_w=1.8, core_mix=0.55, ghost_w=1.6, ghost_i=(0.9, 0.35),
                  dot_r=6.0, dot_ring=2.4, bloom_sig=(1.5, 5, 15, 45), bloom_w=(1.0, 0.8, 0.55, 0.35),
                  light=0.9, core=0.9, floor=0.16, tm=1.1),
    'nightbands': dict(bg=[0.008, 0.011, 0.024], k1=[0.22, 0.52, 1.00], k2=[1.00, 0.46, 0.13],
                  tex=0.70, gamma=1.2, vig0=0.18, vigR=0.55, moat=0.55, moat_sig=10,
                  bands=(0.30, -0.9, 2.0), pool=(0.06, 0.010, 0.35),
                  c1=[0.30, 0.68, 1.00], c2=[1.00, 0.58, 0.18],
                  cyc_w=4.5, core_w=1.8, core_mix=0.55, ghost_w=1.6, ghost_i=(0.9, 0.35),
                  dot_r=6.0, dot_ring=2.4, bloom_sig=(1.5, 5, 15, 45), bloom_w=(1.0, 0.8, 0.55, 0.35),
                  light=0.9, core=0.9, floor=0.16, tm=1.1),
    'paper': dict(bg=[0.962, 0.942, 0.900], k1=[0.80, 0.55, 0.25], k2=[0.15, 0.55, 0.80],
                  tex=0.75, bands=(0.30, -0.9, 2.0), pool=(0.05, 0.008, 0.10), gamma=1.1, vig0=0.15, vigR=0.60, moat=0.6, moat_sig=10,
                  c1=[0.95, 0.72, 0.30], c2=[0.20, 0.72, 0.95],
                  cyc_w=5.0, core_w=0.0, core_mix=0.0, ghost_w=1.4, ghost_i=(0.9, 0.35),
                  dot_r=5.0, dot_ring=2.0, bloom_sig=(1.5, 5, 15), bloom_w=(0.4, 0.2, 0.1),
                  glow_ink=0.5, light=0.95, core=0.0, floor=0.6),
}


# ----------------------------------------------------------------------------- drawing
def segs(fr, traj):
    X, Y = fr.px(traj[:, 0], np.exp(traj[:, 1]))
    pts = np.c_[X, Y]
    return np.stack([pts[:-1], pts[1:]], 1)


def raster(W, H, items):
    """Rasterise line/marker items into an RGB float image on black (Agg, antialiased).
    items: list of ('line', segs, colors(N,3), width_px) or ('dot', (X, Y), color, radius_px, ring_px)."""
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100, facecolor='k')
    ax = fig.add_axes([0, 0, 1, 1]); ax.set_facecolor('k')
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
    pt = 72 / 100  # points per pixel
    for it in items:
        if it[0] == 'line':
            _, sg, cols, w = it
            ax.add_collection(LineCollection(sg, colors=np.clip(cols, 0, 1), linewidths=w * pt,
                                             capstyle='butt', joinstyle='round'))
        else:
            _, (X, Y), col, rad, ring = it
            ax.add_patch(plt.Circle((X, Y), rad, facecolor='k', edgecolor=np.clip(col, 0, 1),
                                    lw=ring * pt))
    fig.canvas.draw()
    buf = np.asarray(fig.canvas.buffer_rgba())[..., :3].astype(float) / 255
    plt.close(fig)
    return buf


def bloom(buf, scale, sig=(1.5, 5, 14, 40), w=(0.9, 0.55, 0.35, 0.22)):
    out = np.zeros_like(buf)
    for s, a in zip(sig, w):
        out += a * gaussian_filter(buf, (s * scale, s * scale, 0))
    return out


def render(variant='night', fmt='portrait', preview=True):
    F = FORMATS[fmt]
    P = VARIANTS[variant]
    dpi = 100 if preview else 300
    W, H = int(F['size'][0] * dpi), int(F['size'][1] * dpi)
    scale = dpi / 100
    fr = Frame(W, H, F['xa'], F['xb'], F['ytop'], F['ffloor'])
    S1, S2 = textures(fr, scale)
    xx, yy = fr.grids()
    below = yy < 0

    cyc, tr, ghosts = trajectories()
    ox, oy = fr.px(cyc[:, 0].mean(), np.exp(cyc[:, 1]).mean())
    py, pxg = np.mgrid[0:H, 0:W]
    rr = np.hypot((pxg - ox) / W, (py - oy) / W * 0.85)
    vig = P['vig0'] + (1 - P['vig0']) * np.exp(-(rr / P['vigR']) ** 2)

    c1, c2 = np.array(P['c1']), np.array(P['c2'])
    sc = scale
    # ---- light layer: cycle, ghosts, death points (rasterised, then bloomed)
    items = []
    for g in ghosts:
        sg = segs(fr, g)
        prof = np.linspace(P['ghost_i'][0], P['ghost_i'][1], len(sg))[:, None]
        col = np.where(g[1:, 2:3] == 0, c1, c2) * prof
        items.append(('line', sg, col, P['ghost_w'] * sc))
    sg = segs(fr, cyc)
    col = np.where(cyc[1:, 2:3] == 0, c1, c2)
    items.append(('line', sg, col, P['cyc_w'] * sc))
    for x, c in [(1.0, c1), (2.0, c2)]:
        items.append(('dot', fr.px(x, 0), c, P['dot_r'] * sc, P['dot_ring'] * sc))
    light = raster(W, H, items)
    cyc_only = raster(W, H, [('line', sg, np.ones_like(col), P['cyc_w'] * sc)])[..., 0]
    core = raster(W, H, [('line', sg, np.clip(col * (1 - P['core_mix']) + P['core_mix'], 0, 1),
                          P['core_w'] * sc)])
    glow = bloom(light, sc, P['bloom_sig'], P['bloom_w'])
    for x, c in [(1.0, c1), (2.0, c2)]:
        X, Y = fr.px(x, 0)
        pool = np.exp(-((pxg - X) / (P['pool'][0] * W)) ** 2 - ((py - Y) / (P['pool'][1] * W)) ** 2)
        glow = glow + P['pool'][2] * pool[..., None] * c
    # a soft clearing in the currents around the cycle
    moat = gaussian_filter(cyc_only, P['moat_sig'] * sc)
    moat = moat / moat.max()

    g1 = stretch(S1, 35, 99.85, P['gamma']) * vig * (1 - P['moat'] * moat)
    g2 = stretch(S2, 35, 99.85, P['gamma']) * vig * (1 - P['moat'] * moat)
    if P.get('bands'):
        # alternating soft diagonal bands: E1 currents / E2 currents ('seasons')
        per, ang, sharp = P['bands']
        dd = pxg * np.cos(ang) + py * np.sin(ang)
        m = 0.5 + 0.5 * np.tanh(sharp * np.sin(2 * np.pi * dd / (per * W)))
        g1 = g1 * (0.12 + 0.88 * m) * 1.25
        g2 = g2 * (0.12 + 0.88 * (1 - m)) * 1.25
    # near the two death points the streamlines stagnate and LIC turns to grain:
    # blend in a blurred copy of the texture there (the glow pools sit on top)
    near = np.zeros((H, W))
    for x in (1.0, 2.0):
        X, Y = fr.px(x, 0)
        near = np.maximum(near, np.exp(-(np.hypot((pxg - X) / 1.3, py - Y) / (0.06 * W)) ** 4))
    near = near[..., None][..., 0]
    g1 = (1 - near) * g1 + near * 0.55 * gaussian_filter(g1, 7 * sc)
    g2 = (1 - near) * g2 + near * 0.55 * gaussian_filter(g2, 7 * sc)
    k1, k2 = np.array(P['k1']), np.array(P['k2'])
    fl = int(round(fr.floor_py))
    if variant.startswith('night'):
        bg = np.array(P['bg'])
        img = bg + P['tex'] * (g1[..., None] * k1 + g2[..., None] * k2)
        img[below] = bg * 0.45
        img = img + glow + P['light'] * light + P['core'] * core
        img[fl:fl + max(1, int(sc)), :] += P['floor']
        img = (1 - np.exp(-P['tm'] * img)) / (1 - np.exp(-P['tm']))   # highlight roll-off
    else:  # ink on paper: everything subtracts
        paper = np.array(P['bg'])
        img = paper - P['tex'] * (g1[..., None] * k1 + g2[..., None] * k2)
        img[below] = paper * 0.93
        img = img - P['glow_ink'] * glow - P['light'] * light
        img[fl:fl + max(1, int(sc)), :] -= P['floor']

    img = np.clip(img, 0, 1)
    fig = plt.figure(figsize=F['size'], dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, interpolation='none', extent=(0, W, H, 0))
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')

    tag = 'dark' if variant == 'nightbands' else f'dark-{variant}'
    name = (f'cover_{tag}_{fmt}_alpha{ALPHA}_r1{E1[0]}_K1{E1[1]}_g1{E1[2]}'
            f'_r2{E2[0]}_K2{E2[1]}_g2{E2[2]}')
    out = PLOTS / ('preview' if preview else 'final')
    out.mkdir(parents=True, exist_ok=True)
    if preview:
        fig.savefig(out / f'{name}_preview.png', dpi=dpi)
    else:
        fig.savefig(out / f'{name}.png', dpi=dpi)
        fig.savefig(out / f'{name}.pdf', dpi=dpi)
        fig.savefig(out / f'{name}.svg', dpi=dpi)
    plt.close(fig)
    return out / name


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--preview', action='store_true')
    ap.add_argument('--variant', default='night')
    ap.add_argument('--format', default='portrait')
    ap.add_argument('--check', action='store_true', help='print invasion exponents')
    a = ap.parse_args()
    if a.check:
        for al in [0.02, 0.03, 0.032, 0.05, ALPHA]:
            print(f'alpha={al}: lambda={floquet_lambda(al):+.4f}')
    print(render(a.variant, a.format, a.preview))
