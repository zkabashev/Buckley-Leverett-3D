# Buckley–Leverett beside Heat

[![Python](https://img.shields.io/badge/python-3.9%2B-blue)](https://python.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

An interactive comparison of a 1-D waterflood (the Buckley–Leverett equation) with heat in a rod.
Both are drawn the same way, as a surface over the $(x, t)$ plane that you can slice in time and in space.
Each has a term that carries and a term that spreads. With both switched on the two look alike; switch one off in each and you get the two classic, opposite pictures.

![Web version](screenshots/web.png)

There are two versions of the same comparison:

- **[index.html](index.html)**, a single self-contained web page. Open it in any current browser: nothing to install. It draws both solutions in real time as lit 3D surfaces that you can turn, with a time sweep, a draggable probe, sliders for flow speed, diffusivity, water viscosity and capillary diffusion, and two presets: *Alike* and *Pure limits*.
- **[buckley_leverett.py](buckley_leverett.py)**, a Matplotlib dashboard backed by a tested NumPy module. This is the scriptable reference: it exports figures and GIFs and its numbers are checked by the tests.

![Time sweep](screenshots/time_sweep.gif)

---

## The web page

Double-click `index.html`, or serve the folder (for example with GitHub Pages, since the page is one file with no build step).

| Figure | What you see |
| --- | --- |
| 1 and 2 | Temperature $\theta(x, t)$ and water saturation $S_w(x, t)$ as surfaces. The solid part is the past, the faint part the future, and the bright line is the profile now. |
| 3 | Both profiles at the current time, with heat's reach and the water front marked. |
| 4 | What a probe at a fixed position records over time. |
| 5 | What carries each one: the fractional-flow curve with its Welge tangent, and heat's straight line $v\theta$. When heat is carried at the water front's speed the line lies on the tangent. |
| 6 | Profiles at three times against $x / t^p$. In the pure limits heat collapses onto one curve at $p = 1/2$ and water at $p = 1$. |

Press play (or space) to sweep time, drag a surface to turn it, and drag the white bar on a rod to move the probe.
The page needs WebGL2. Its physics is the same as `bl_physics.py`, re-implemented in JavaScript and checked against it.

---

## The idea

Both problems are the same conservation law, and both fluxes have a part that carries the quantity and a part that spreads it.

$$\frac{\partial u}{\partial t} + \frac{\partial}{\partial x}\Big(F(u) - D\,\frac{\partial u}{\partial x}\Big) = 0$$

| | Heat | Buckley–Leverett |
|---|---|---|
| Unknown $u$ | temperature $\theta$ | water saturation $S$ |
| Carried by $F$ | $v\,\theta$: a fluid moving at speed $v$ | $f_w(S)$: fractional flow (Darcy) |
| Spread by $D$ | $\alpha$: conduction (Fourier) | $\varepsilon$: capillary pressure |
| Equation | $\partial_t\theta + v\,\partial_x\theta = \alpha\,\partial_{xx}\theta$ | $\partial_t S + \partial_x f_w(S) = \varepsilon\,\partial_{xx}S$ |

Both get the same data. The medium starts at 0 everywhere and is driven from the left end: the hot end is held at 1, and water is injected at a fixed rate.
(Saturation is shown normalised, $S = (S_w - S_{wc}) / (1 - S_{wc} - S_{or})$.)

**Alike.** By default the heat is carried at the speed of the water front and both spread equally ($\alpha = \varepsilon$). Both surfaces are then a smooth front travelling at the same constant speed. This is not an artificial case: it is hot-water injection next to a waterflood with capillary pressure.

**The two pure limits.** Switch off one term in each and you get the pictures that are usually set against each other.

| | Pure conduction, $v = 0$ | Pure Buckley–Leverett, $\varepsilon = 0$ |
|---|---|---|
| Type | parabolic: smooths everything | hyperbolic: forms a shock |
| Exact solution | $\theta = \mathrm{erfc}\big(x / 2\sqrt{\alpha t}\big)$ | $S = S(x/t)$: rarefaction fan behind a shock |
| Depends only on | $x/\sqrt{t}$ | $x/t$ |
| Front advances like | $\sqrt{t}$ | $t$ |

![Pure limits](screenshots/pure_limits.png)

![Self-similar solutions](screenshots/heat_analogy.png)

Top row: in the pure limits the profiles look nothing alike. Bottom row: rescale $x$ by $\sqrt{t}$ for heat and by $t$ for water, and each family of profiles falls onto a single curve.

**What still differs when they are matched.** Heat is carried at one speed whatever its temperature, so its front keeps widening like $\sqrt{\alpha t}$. Water is carried at $f_w'(S)$, which depends on the saturation: faster values catch up with slower ones, which keeps squeezing the front against the spreading, so its width settles to a constant set by $\varepsilon$. Behind the front the saturation is still rising slowly (the rarefaction), while the heat is already at 1. That dependence of the carrying speed on the value is the whole difference between the two equations.

One more link from reservoir engineering: the quantity that obeys a pure heat equation in a reservoir is pressure (the diffusivity equation behind well testing). Saturation is the one that travels as a wave.

---

## What is in the Matplotlib dashboard

![Dashboard](screenshots/dashboard.png)

| Panel | What you see |
|-------|--------------|
| **Heat surface** (top left) | $\theta(x,t)$ |
| **Water surface** (top middle) | $S(x,t)$. With $\varepsilon = 0$ the mesh lines follow $x/t = \text{const}$ (the characteristics) and the shock is a vertical wall |
| **Carrying flux** (top right) | $f_w(S_w)$ with the Welge tangent, front saturation, front speed and breakthrough time, and heat's straight line $v\theta$ |
| **Profile** (bottom left) | both solutions along $x$ at the chosen time (the white curve on each surface) |
| **History** (bottom middle) | both solutions in time at the chosen position (the grey curve on each surface) |
| **Front position** (bottom right) | heat's reach $vt + 2\sqrt{\alpha t}$ against the water front |

| Control | Effect |
|---------|--------|
| **time t**, **position x** | move the two slices |
| **heat flow speed v** | 0 gives pure conduction; above 0 the heat is also carried along |
| **heat diffusivity α** | how fast the heat spreads |
| **water viscosity μ_w** | changes the mobility ratio, and with it the fractional-flow curve and the front |
| **capillary diffusion ε** | 0 gives the exact, sharp Buckley–Leverett solution; above 0 the front is smeared |
| **Make them alike** | sets $v$ to the water front's speed and $\varepsilon = \alpha$ |
| **Pure limits** | sets $v = 0$ and $\varepsilon = 0$ |
| **Play** (or space) | sweeps the time slice |

---------|--------|
| **time t**, **position x** | move the two slices |
| **heat diffusivity α** | changes the heat solution |
| **water viscosity μ_w** | changes the mobility ratio, and with it the fractional-flow curve and the front |
| **capillary diffusion ε** | 0 gives the exact, sharp Buckley–Leverett solution; above 0 the front is smeared |
| **Play** (or space) | sweeps the time slice |

---

## Quick start

### Windows PowerShell

```powershell
git clone <your-repo-url>
cd Buckley-Leverett-3D
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python buckley_leverett.py
```

### macOS / Linux

```bash
git clone <your-repo-url>
cd Buckley-Leverett-3D
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python buckley_leverett.py
```

### Without a display

```bash
python buckley_leverett.py --save-png frame.png --t 0.3 --mu-w 2 --eps 0.01
python buckley_leverett.py --save-png pure.png --v 0 --eps 0 --alpha 0.05
python buckley_leverett.py --save-gif sweep.gif
```

`--t`, `--x`, `--mu-w`, `--eps`, `--alpha` and `--v` set the starting state in every mode. Without `--v` the heat is carried at the speed of the water front. Run `python buckley_leverett.py --help` for the full list.

### Tests

```bash
python -m unittest -v
```

---

## How it is computed

| Case | Method |
|------|--------|
| Heat, $v = 0$ | exact: $\mathrm{erfc}\big(x/2\sqrt{\alpha t}\big)$ |
| Heat, $v > 0$ | exact (Ogata & Banks): $\tfrac12\big[\mathrm{erfc}\big(\tfrac{x - vt}{2\sqrt{\alpha t}}\big) + e^{vx/\alpha}\,\mathrm{erfc}\big(\tfrac{x + vt}{2\sqrt{\alpha t}}\big)\big]$, evaluated in a form that cannot overflow |
| Buckley–Leverett, $\varepsilon = 0$ | exact: Welge tangent for the shock, $f_w'(S) = x/t$ for the fan behind it. No grid, no time stepping, no numerical smearing |
| Buckley–Leverett, $\varepsilon > 0$ | finite volumes on 200 cells per unit length: MUSCL upwind fluxes with a minmod limiter and Heun time stepping for convection, backward Euler for diffusion |

$\varepsilon$ is a constant diffusion coefficient (an inverse Péclet number). Real capillary diffusion depends on saturation, $D(S) = -\lambda_o f_w\, dP_c/dS$; a constant keeps the link to the heat equation exact and is the usual model problem. Water enters at a fixed rate (total flux $f_w - \varepsilon\,\partial_x S = 1$ at the inlet), so time is exactly the pore volumes injected for any $\varepsilon$.

Moving the time or position slider redraws only the slice curves on top of a cached image of the rest (blitting), which takes about 15 ms. The surfaces are rebuilt only when $v$, $\alpha$, $\mu_w$ or $\varepsilon$ changes. If your Matplotlib backend has trouble with this, run with `--no-blit`.

### Rock and fluid model

$$f_w = \frac{k_{rw}/\mu_w}{k_{rw}/\mu_w + k_{ro}/\mu_o}, \qquad k_{rw} = S^{N_w}, \qquad k_{ro} = (1 - S)^{N_o}$$

| Parameter | Symbol | Value |
|-----------|--------|-------|
| Connate water saturation | $S_{wc}$ | 0.20 |
| Residual oil saturation | $S_{or}$ | 0.20 |
| Oil viscosity | $\mu_o$ | 2.0 cP |
| Water viscosity (slider) | $\mu_w$ | 0.2 – 10 cP |
| Corey exponents | $N_w$, $N_o$ | 2.0, 2.0 |
| Capillary diffusion (slider) | $\varepsilon$ | 0 – 0.1 |
| Heat diffusivity (slider) | $\alpha$ | 0.005 – 0.3 |
| Heat flow speed (slider) | $v$ | 0 – 4 |

Everything is dimensionless. Length is in units of the reservoir or rod length $L$, waterflood time is in pore volumes injected, $\alpha$ and $\varepsilon$ are diffusivities in those units, and $v$ is in lengths per unit time, the same units as the water front speed.

---

## Jupyter notebook

```bash
python -m pip install jupyterlab ipywidgets
jupyter lab buckley_leverett_notebook.ipynb
```

The notebook walks through the Buckley–Leverett theory and a first-order upwind solver step by step, then compares that solver with the exact solution and with heat conduction.

![Fractional Flow](screenshots/fractional_flow.png)

![Saturation Evolution](screenshots/saturation_evolution.png)

![Viscosity Comparison](screenshots/viscosity_comparison.png)

---

## Repository structure

```
Buckley-Leverett-3D/
├── index.html                       # web version: real-time 3D, no dependencies
├── buckley_leverett.py              # Matplotlib dashboard and command line
├── bl_physics.py                    # exact solutions and the convection–diffusion solver (NumPy only)
├── test_bl_physics.py               # checks of the physics against known results
├── buckley_leverett_notebook.ipynb  # step-by-step notebook
├── screenshots/
├── requirements.txt
└── README.md
```

---

## References

1. Buckley, S. E. & Leverett, M. C. (1942). *Mechanism of fluid displacement in sands.* Trans. AIME, 146, 107–116.
2. Welge, H. J. (1952). *A simplified method for computing oil recovery by gas or water drive.* Trans. AIME, 195, 91–98.
3. Rapoport, L. A. & Leas, W. J. (1953). *Properties of linear waterfloods.* Trans. AIME, 198, 139–148.
4. Lake, L. W. (1989). *Enhanced Oil Recovery.* Prentice Hall.
5. Carslaw, H. S. & Jaeger, J. C. (1959). *Conduction of Heat in Solids.* Oxford University Press.
6. Ogata, A. & Banks, R. B. (1961). *A solution of the differential equation of longitudinal dispersion in porous media.* USGS Professional Paper 411-A.

---

## License

MIT — see [LICENSE](LICENSE).
