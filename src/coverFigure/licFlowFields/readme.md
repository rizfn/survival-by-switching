# "Two currents": LIC cover concept (label-free)

**Caption:** *The two seasons' currents each pull the predator down to the floor. Switching between them keeps it on a loop that never touches the floor.*

## What the image is

The canvas is the (x, y) phase plane of the paper's model, with linear axes:
- x (prey) runs horizontally.
- y (predator) runs vertically.
- The thin horizon line near the bottom is the floor y = 0, which means predator extinction.

```
dx/dt = r_E x (1 - x/K_E) - x y        dy/dt = y (x - gamma_E)
```

- **Blue currents** are a line-integral-convolution (LIC) texture of the E1 vector field. **Amber currents** are the same for E2. Both are computed with a hand-written numba LIC on sparse noise, so they look like long-exposure light trails. The two textures alternate in soft diagonal bands ("seasons") in `nightbands`. The `paper` variant uses the same bands as ink on paper.
- **Luminous loop:** the periodic-switching limit cycle at α = 0.15 (dwell 1/α in each environment). It is coloured by the environment active along it: the blue arch is E1 and the amber return is E2. It self-crosses because the system is non-autonomous: the same (x, y) is passed in different environments.
- **Ghosts:** two faint lines leave the two switching corners. Each follows the path the system would take if that environment never switched again. The E1 ghost drains to (K1, 0) = (1, 0) and the E2 ghost drops to (K2, 0) = (2, 0). The two rings on the floor with glow pools are these "deadly" fixed points.

The visual argument is that the loop is built from two fatal flows, each cut short by the switch.

## Parameters (honest note)

The model is the paper's. K and γ are the paper's values (K = 1, 2; γ = 1.1, 2.1). The one change is that the E1 prey grows 10× slower: **r1 = 0.1** (paper: 1), r2 = 4.

With the paper's own r the E1 and E2 branches of the cycle nearly coincide, so the orbit is a thin sliver. Slowing r1 separates them. This also makes the loop fat in *linear* y, so no log transform is needed.

The phenomenon is unchanged:
- **Each environment kills the predator on its own.** γ_E ≥ K_E, so the invasion rate is K_E − γ_E = −0.1 in both.
- **Fast switching rescues it.** The time-averaged growth condition holds: mean γ = 1.6 < (r1 + r2)/(r1/K1 + r2/K2) = 1.95.
- **Periodic switching rescues it above a threshold.** The numerically measured invasion exponent (`--check`) is λ(0.03) = −0.004 and λ(0.032) = +0.002, so α_c ≈ 0.031. At α = 0.15, λ = +0.18. The plotted loop is the attractor reached from (1.6, 0.08) after 60/α of transient.

**Artistic license:**
- The band mask that alternates the two textures.
- The vignette.
- A soft clearing in the texture around the loop.
- Blur and glow pools near the two sinks, where LIC streamlines stagnate and turn grainy.
- Colours.

The window is x ∈ [0.56, 2.22] and y ∈ [0, 0.235] for the portrait. The region below the floor is a plain dark slab, not data.

## Files

The two final covers, each a 10×10 in square at 300 dpi, saved as PDF and SVG with the raster embedded:

- `plots/final/cover_dark_square_*`: the dark version. Light on black, with E1 currents blue and E2 currents amber in diagonal bands.
- `plots/final/cover_light_square_*`: the white version. Fluorescent "risograph" inks on cream paper: E1 is fluoro pink `#ff48b0` and E2 is teal `#0b8f8a`, with light paper grain and a 2 px misregistration of the teal layer. The inks are combined as Beer–Lambert densities, exp(−D·A), so the halos fade into the paper.

Scripts:

- `scripts/lic_core.py`: the model, the RK4 switching integrator, the invasion exponent and the numba LIC kernel.
- `scripts/cover_dark.py`: renders the dark cover.

  ```
  python cover_dark.py --variant nightbands --format square
  python cover_dark.py --check ...      # also prints lambda(alpha)
  ```
- `scripts/cover_light.py`: renders the white cover. It reuses the textures and trajectories from `cover_dark.py`.

  ```
  python cover_light.py --style riso       # the final white cover
  python cover_light.py --style riso --preview   # 1000 px preview, about 10 s
  ```

  Each style is one line of settings in `STYLES` (paper, inks, texture strength, tube core, halo, grain, misregistration). The `night` (violet/emerald) and `tube` (magenta/aqua) styles were rejected alternatives.

The LIC textures are cached in `data/`, which is created on first run. A full-resolution square render takes about 1.5 min the first time.
