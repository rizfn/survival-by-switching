"""'Two currents' on WHITE with a neon glow (square cover).

    python cover_light.py [--preview] [--style riso|night|tube]

Same content as cover_dark.py (LIC of the two environments' flows, the switching
limit cycle, ghost paths into each environment's deadly fixed point), but composited
as coloured INK on white paper instead of light on black.

Glow on white: every layer carries a 'density' d >= 0 and a target colour C; the
paper transmits exp(-d * A) per channel with A = -ln C (Beer-Lambert).  So d = 1
gives exactly C, a faint wide halo (small d) gives a pale tint of C fading into
white, and the tube itself (d ~ 1-1.6) is fully saturated.  A thin low-density
stripe down the middle of the tube gives the neon 'hot core'.
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter, shift as nd_shift

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from lic_core import E1, E2  # noqa: E402
from cover_dark import (Frame, FORMATS, textures, stretch, trajectories,  # noqa: E402
                          segs, raster, bloom, ALPHA, PLOTS)

PALETTES = {
    # E1 colour, E2 colour (sRGB hex)
    'violet_teal': ('#6b2bff', '#00b8a9'),
    'magenta_cyan': ('#e0177d', '#00a3d9'),
    'indigo_mint': ('#3d2fd1', '#12c49a'),
}


def hex2rgb(h):
    h = h.lstrip('#')
    return np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)]) / 255.


def absorb(c):
    return -np.log(np.clip(c, 0.03, 1.0))


STYLES = {
    # paper colour, E1/E2 inks, texture strength, tube 'hot core' knock-out, halo, grain, misregistration
    'night': dict(paper='#ffffff', c1='#7b2fff', c2='#00b48a', tex=0.42, core=0.55, halo=1.0,
                  grain=0.0, misreg=0),
    'riso': dict(paper='#fbf8f1', c1='#ff48b0', c2='#0b8f8a', tex=0.6, core=0.0, halo=0.9,
                 grain=0.05, misreg=2),
    'tube': dict(paper='#ffffff', c1='#ff1fa6', c2='#00c4d6', tex=0.42, core=0.85, halo=1.25,
                 grain=0.0, misreg=0),
}


def render(style='night', preview=True, fmt='square'):
    S = STYLES[style]
    F = FORMATS[fmt]
    dpi = 100 if preview else 300
    W, H = int(F['size'][0] * dpi), int(F['size'][1] * dpi)
    sc = dpi / 100
    fr = Frame(W, H, F['xa'], F['xb'], F['ytop'], F['ffloor'])
    S1, S2 = textures(fr, sc)
    xx, yy = fr.grids()
    below = yy < 0
    py, pxg = np.mgrid[0:H, 0:W]

    c1, c2 = hex2rgb(S['c1']), hex2rgb(S['c2'])
    A1, A2 = absorb(c1), absorb(c2)
    cyc, tr, ghosts = trajectories()

    def mask(items):
        return raster(W, H, items)[..., 0]

    one = np.ones(3)
    sg_c = segs(fr, cyc)
    e_c = cyc[1:, 2]
    cyc1 = mask([('line', sg_c[e_c == 0], np.tile(one, ((e_c == 0).sum(), 1)), 7.5 * sc)])
    cyc2 = mask([('line', sg_c[e_c == 1], np.tile(one, ((e_c == 1).sum(), 1)), 7.5 * sc)])
    core = mask([('line', sg_c, np.tile(one, (len(sg_c), 1)), 1.8 * sc)])
    # ghosts (each environment alone -> its deadly fixed point): thin, faint, fading
    gh1, gh2 = np.zeros((H, W)), np.zeros((H, W))
    for g in ghosts:
        sg = segs(fr, g)
        fade = np.linspace(1.0, 0.9, len(sg))[:, None] * one
        m = mask([('line', sg, fade, 3.5 * sc)])
        if g[0, 2] == 0:
            gh1 += m
        else:
            gh2 += m
    dots1 = mask([('dot', fr.px(1.0, 0), one, 7.0 * sc, 2.5 * sc)])
    dots2 = mask([('dot', fr.px(2.0, 0), one, 7.0 * sc, 2.5 * sc)])

    def halo(L):
        return bloom(L[..., None], sc, sig=(3, 10, 28, 70), w=(0.6, 0.5, 0.38, 0.26))[..., 0]

    # the glow belongs to the surviving cycle; ghosts and death points get only a whisper
    H1 = S['halo'] * halo(cyc1) + 0.4 * halo(gh1 + dots1)
    H2 = S['halo'] * halo(cyc2) + 0.4 * halo(gh2 + dots2)

    # ---- LIC currents: strong, crisp strands in alternating diagonal 'season' bands
    # vignette only towards the sides and top: the floor y = 0 keeps full strength
    dy = np.minimum(py - 0.5 * H, 0) / H
    vig = 0.55 + 0.45 * np.exp(-(np.hypot((pxg - 0.5 * W) / W, dy) / 0.6) ** 2)
    g1 = stretch(S1, 32, 99.8, 1.05) * vig
    g2 = stretch(S2, 32, 99.8, 1.05) * vig
    g1[below] = 0          # nothing is drawn for y < 0
    g2[below] = 0
    dd = pxg * np.cos(-0.9) + py * np.sin(-0.9)
    m = 0.5 + 0.5 * np.tanh(2.0 * np.sin(2 * np.pi * dd / (0.30 * W)))
    g1 *= 0.15 + 0.85 * m
    g2 *= 0.15 + 0.85 * (1 - m)
    clear = gaussian_filter(cyc1 + cyc2 + 0.6 * (gh1 + gh2), 18 * sc)
    clear /= clear.max()
    g1 *= 1 - 0.8 * clear
    g2 *= 1 - 0.8 * clear

    def sat(x):   # light saturates at exactly the ink colour: glow, never mud
        return 1.15 * (1 - np.exp(-x))
    D1 = S['tex'] * g1 + sat(1.6 * H1 + 2.5 * cyc1) + 1.3 * gh1 + 0.8 * dots1
    D2 = S['tex'] * g2 + sat(1.6 * H2 + 2.5 * cyc2) + 1.7 * gh2 + 0.8 * dots2
    D1 = D1 * (1 - S['core'] * core)
    D2 = D2 * (1 - S['core'] * core)
    if S['misreg']:
        k = int(round(S['misreg'] * sc))
        # shift without wrap-around (np.roll left a stray line along the frame edge)
        D2 = nd_shift(D2, (k, -k), order=0, mode='nearest')

    img = hex2rgb(S['paper']) * np.exp(-(D1[..., None] * A1 + D2[..., None] * A2))
    if S['grain']:
        rng = np.random.default_rng(3)
        img *= 1 - S['grain'] * gaussian_filter(rng.random((H, W)), 0.6 * sc)[..., None]
    img = np.clip(img, 0, 1)

    fig = plt.figure(figsize=F['size'], dpi=dpi)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(img, interpolation='none', extent=(0, W, H, 0))
    ax.set_xlim(0, W); ax.set_ylim(H, 0); ax.axis('off')
    tag = 'light' if style == 'riso' else f'light-{style}'
    name = (f'cover_{tag}_{fmt}_alpha{ALPHA}_r1{E1[0]}_K1{E1[1]}_g1{E1[2]}'
            f'_r2{E2[0]}_K2{E2[1]}_g2{E2[2]}')
    out = PLOTS / ('preview' if preview else 'final')
    out.mkdir(parents=True, exist_ok=True)
    if preview:
        fig.savefig(out / f'{name}_preview.png', dpi=dpi)
    else:
        for ext in ('png', 'pdf', 'svg'):
            fig.savefig(out / f'{name}.{ext}', dpi=dpi)
    plt.close(fig)
    return out / name


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--preview', action='store_true')
    ap.add_argument('--style', default='night')
    a = ap.parse_args()
    print(render(a.style, a.preview))
