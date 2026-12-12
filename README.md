# DustVel

Software for computing the velocities and trajectories of dust particles in the atmosphere.

[![Python](https://img.shields.io/badge/python-3.8%2B-blue)](https://www.python.org/)
[![License](https://img.shields.io/badge/license-MIT-green)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.22735086.svg)](https://doi.org/10.5281/zenodo.22735086)

*O'zbek tilidagi tavsif: [README_uz.md](README_uz.md).*

## Overview

Most dust transport models assume that a particle moves with the air and settles at its Stokes velocity. DustVel does not make this assumption: it integrates the equation of motion of a spherical particle with its inertia and a Reynolds-number-dependent drag law, and shows when the simple assumption is acceptable and when it is not.

DustVel computes, for each particle size and density:

- the relaxation time and the equilibrium settling velocity;
- the time history of the particle velocity after release (at rest or with the local wind velocity);
- the trajectory, the landing time and the landing distance;
- the difference from the simplified model in which the particle moves with the air.

It was developed at Bukhara State University (Uzbekistan) within a doctoral dissertation. Its core is used by the `velocity` module of the regional dust model [DustFlow](https://github.com/ShafiyevT/DustFlow).

## Mathematical model

```
dv_x/dt = lambda(v) (u - v_x)
dv_y/dt = lambda(v) (v - v_y)
dv_z/dt = lambda(v) (w - v_z) - g

lambda(v) = f(Re)/tau,   tau = rho_p d^2 / (18 mu_a)
Re = rho_a d |u - v| / mu_a,   f(Re) = 1 + 0.15 Re^0.687   (Schiller–Naumann)
```

The air viscosity depends on temperature (Sutherland's law). The wind is either constant or follows a logarithmic profile up to the surface-layer height. The equilibrium settling velocity solves `w_s f(Re(w_s)) = g tau` and is found by the fixed-point iteration `w_s^(m+1) = g tau / f(Re(w_s^(m)))`.

## Numerical method

The system is stiff: `lambda*dt` reaches 1e2–1e6 for the time steps of transport models, so explicit schemes cannot be used. Each step `dt` is divided into three equal substeps:

| Substep | Scheme | Stability |
|---|---|---|
| `n → n+1/3` | Crank–Nicolson | A-stable, self-starting |
| `n+1/3 → n+2/3` | BDF2 | A- and L-stable |
| `n+2/3 → n+1` | BDF2 | A- and L-stable |

The first substep provides the second starting value for BDF2, and the two BDF2 substeps damp the oscillations that Crank–Nicolson alone leaves in the stiff regime. The overall accuracy is second order in time. Because `lambda` depends on the unknown velocity, each substep is solved by component-wise fixed-point iteration (tolerance 1e-10); its contraction factor is below 0.687 for any time step and Reynolds number, and 1–10 iterations are typically needed. The trajectory is integrated by the trapezoidal rule.

![Flow chart](docs/blok_sxema.png)

## Installation

```bash
git clone https://github.com/ShafiyevT/DustVel.git
cd DustVel
pip install -r requirements.txt          # numpy, matplotlib
```

## Usage

Function, class and option names are in Uzbek: `Hisoblagich` – solver, `Muhit` – atmosphere, `Fraksiya` – particle fraction, `hisobla` – compute, `chokish_tezligi` – settling velocity, `qarshilik` – drag law (`re` or `stoks`), `harakatsiz` – released at rest, `impuls` – released with the wind velocity, `taqqoslash` – comparison.

### Python API

```python
from dustvel import Muhit, Hisoblagich, STANDART_FRAKSIYALAR

h = Hisoblagich(Muhit(ux=12.0, uy=3.2))          # drag f(Re) by default
fr = STANDART_FRAKSIYALAR[4]                      # 50-100 um fraction

print(f"tau = {h.tau(fr)*1e3:.2f} ms")
print(f"w_g (Stokes) = {h.stoks_tezligi(fr):.4f} m/s")
print(f"w_s (f(Re))  = {h.chokish_tezligi(fr):.4f} m/s")

n = h.hisobla(fr, T=300.0, dt=1e-2, H0=20.0)     # release at 20 m
print(f"landing: t = {n.yer_t:.1f} s, x = {n.yer_x:.1f} m")
print(f"iterations: mean {n.iter_ortacha:.2f}, max {n.iter_maks}")
```

`n` contains the arrays `t, vx, vy, vz, x, y, z, Re` and the iteration counts.

### Command line

```bash
python -m dustvel --ux 12 --uy 3.2 --h0 20 --taqqoslash
python -m dustvel --ux 8 --profil log --z0 1e-4 --hs 100
python -m dustvel --ux 12 --qarshilik stoks          # Stokes drag
python -m dustvel -d 50e-6 --rho-p 2650 --chiqish natija.csv
```

| Option | Meaning | Default |
|---|---|---|
| `--ux`, `--uy` | wind components, m/s | 5.0, 0.0 |
| `--profil` | `doimiy` (constant) or `log` (logarithmic) | doimiy |
| `--z0`, `--hs` | roughness length and surface-layer height, m | 1e-4, 100 |
| `--h0` | release height, m | 20.0 |
| `--vaqt` | simulated time, s | 300 |
| `--dt` | time step, s | 1e-2 |
| `-d`, `--rho-p` | diameter (m) and density (kg/m³) of a single particle | — |
| `--qarshilik` | `re` or `stoks` | re |
| `--eps` | iteration tolerance | 1e-10 |
| `--boshlangich` | `harakatsiz` (v = 0) or `impuls` (v = wind) | harakatsiz |
| `--harorat` | air temperature, K | 293.15 |
| `--fraksiya-fayl` | JSON file with fractions | — |
| `--chiqish` | save results to CSV | — |
| `--taqqoslash` | compare with the simplified model (v_p = u) | — |

### Graphical interface

```bash
python -m dustvel --gui
```

Sliders set the wind speed, release height, air temperature and time step; the fractions, drag law and initial condition are selected with buttons. Three views are available: velocities, trajectories and comparison with the simplified model.

![Interface](docs/interfeys.png)

## Example results

Wind (u, v) = (12, 3.2) m/s, release height 20 m, dt = 0.01 s, air temperature 20 °C:

| Fraction, µm | d, µm | ρ, kg/m³ | τ, ms | w_g (Stokes), m/s | w_s (f(Re)), m/s | difference, % | Re_s | landing time, s | landing distance, m |
|---|---|---|---|---|---|---|---|---|---|
| 0.2–2.5 | 0.71 | 1500 | 0.002 | 2.25·10⁻⁵ | 2.25·10⁻⁵ | 0.00 | 0.00 | > 300 | — |
| 2.5–10 | 5.0 | 2000 | 0.153 | 1.50·10⁻³ | 1.50·10⁻³ | 0.08 | 0.00 | > 300 | — |
| 10–20 | 14.1 | 2200 | 1.35 | 1.32·10⁻² | 1.31·10⁻² | 0.74 | 0.01 | > 300 | — |
| 20–50 | 31.6 | 2400 | 7.35 | 7.21·10⁻² | 6.93·10⁻² | 3.88 | 0.15 | 288.5 | 3462 |
| 50–100 | 70.7 | 2600 | 39.8 | 0.391 | 0.325 | 16.86 | 1.55 | 61.6 | 739 |

The Stokes law overestimates the settling velocity of the 50–100 µm fraction by about 17 %, while for PM2.5 and PM10 the difference is negligible.

## Tests

```bash
python tests/test_algoritm.py
```

The 9 tests check relaxation times and settling velocities of the five fractions, the Stokes limit, second-order convergence with nonlinear and Stokes drag, convergence of the iteration and stability at large time steps, the release condition with the wind velocity, and the logarithmic profile.

## Limitations

- The drag law `f(Re)` is valid for `Re < 800`; the program warns above this value.
- The Cunningham slip correction for submicron particles is not included.
- Turbulent diffusion and convective motions are not considered; they are handled by the transport equation in [DustFlow](https://github.com/ShafiyevT/DustFlow).

## Citation

> Bobojonova M.A., Shafiyev T.R. DustVel: software for computing the velocities of dust particles in the atmosphere. Version 2.0.0. Zenodo, 2026. https://doi.org/10.5281/zenodo.22735086

Related paper: Ravshanov N., Shafiyev T.R., Bobojonova M.A., Kobilova D.O. Investigation of key factors affecting the propagation of dust particles in the atmosphere. *Problems of Computational and Applied Mathematics*, 2026, No. 3(73), pp. 2–18 (in Russian).

See also [CITATION.cff](CITATION.cff).

## Contact

Madina Bobojonova (babajanovamadina93@gmail.com), Tursun Shafiyev (tursunshafiyev@gmail.com), Bukhara State University. Questions and bug reports are welcome as GitHub issues.

## License

MIT — see [LICENSE](LICENSE).
