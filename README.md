# Cooling of the CGM under shock, adiabatic and continuous compression

Code to reproduce the figures in *The Impact of Nonlinear Perturbations on Thermal Evolution of the Circumgalactic Medium* (Wu, in prep.).

It calculates how three disturbances change the cooling time of gas in the circumgalactic medium (CGM):

- **Shock transitions:** Rankine–Hugoniot jump conditions, set by the Mach number
- **Adiabatic transitions:** constant entropy, set by the compression ratio χ = P₂/P₁
- **Continuous compression:** pressure rising linearly with time while the gas cools

## Layout

```
cgm-cooling 2/
├── reproduce_figures.ipynb   Figures 1–5 of the paper, in order
├── cooling.py                constants, cooling table, cooling time
├── shock_transition.py       shock transitions (Fig. 2)
├── adiabatic_process.py      adiabatic transitions (Figs. 1 and 3)
├── infall_galaxy.py          continuous compression (Figs. 4 and 5)
├── requirements.txt
├── data/                     cooling table and Figure 5 grids go here
└── exploration/              original working notebooks
```

## Setup

1. Clone the repository and install the requirements:

   ```bash
   git clone https://github.com/yw4587-hash/Thermal_evolution.git
   cd "Thermal_evolution/cgm-cooling 2"
   pip install -r requirements.txt
   ```

2. Download the cooling tables of Wiersma, Schaye & Smith (2009) from the [authors' website](http://www.strw.leidenuniv.nl/WSS08/). They are not included in this repository.

3. Put the z = 0 table, `z_0.000.hdf5`, in `data/`. To keep it somewhere else, set its path instead:

   ```bash
   export CGM_COOLING_TABLE=/path/to/z_0.000.hdf5
   ```

## Reproducing the figures

```bash
jupyter notebook reproduce_figures.ipynb
```

Run all cells from top to bottom. Figure 5 is slow the first time because it solves 3 × 200 × 200 differential equations. The results are saved in `data/` and reused after that.

## Using the functions

Run this from the folder that contains `cooling.py`:

```python
from cooling import mH, mu, tcool_P
import shock_transition as shock
import adiabatic_process as adi
from infall_galaxy import cool_radiation

Z = 0.3  # metallicity in solar units

# Cooling time at T = 1e6 K, n = 1e-4 cm^-3
tcool_P(1e6, 1e-4, Z)                      # log10(t_cool / s)

# Change in cooling time after a Mach 5 shock
shock.time_diff(5, 1e6, 1e-4, mH * mu, Z)  # log10(t2 / t1)

# Change in cooling time after adiabatic compression by a factor of 10
adi.time_diff(1e-4, 1e6, 10, Z)            # log10(t2 / t1)

# Density after compression by a factor of 10 over 3e16 s (about 1 Gyr)
cool_radiation(1e-5, 1e5, 10, Z, 3e16)     # log10(n / cm^-3)
```

- All quantities are in CGS units, and densities are **total** number densities, `n`. The code converts them with n_H = (μ/μ_H) n.
- The compression ratio χ is called `kai` in the code. Use `kai = 1` for cooling without compression.
- `tcool_P` returns `nan` where photoionization heating exceeds cooling.
- The argument order differs between functions: `tcool_P` takes temperature first, while `adi.time_diff` and `cool_radiation` take density first.

## Method

The cooling time is

$$t_{\mathrm{cool}} = \frac{1}{\gamma - 1}\,\frac{\mu_H}{\mu}\,\frac{k_B T}{n_H \Lambda}$$

where Λ is the net cooling rate (cooling minus photoionization heating), γ = 5/3, μ = 0.62 and μ_H = 1/0.75 ≈ 1.33.

For continuous compression over a time $t_{\mathrm{end}}$, the code solves

$$\frac{dn}{dt} = \frac{n(\chi - 1)P_1}{\gamma\, t_{\mathrm{end}}\, P} + \frac{(\gamma - 1)\, n\, \Lambda\, n_H^2}{\gamma P}$$

$$P(t) = P_1\left[1 + (\chi - 1)\frac{t}{t_{\mathrm{end}}}\right]$$

## Limitations

- Thermal conduction, magnetic fields, and mixing are not included.
- Hydrogen density is capped at 1 cm⁻³, both in the table lookup and in the cooling rate. Cooling is therefore underestimated in denser gas.
- Only the z = 0 table is used.

## Citation

If you use this code, please cite the paper (reference to be added) and the cooling tables:

> Wiersma, R. P. C., Schaye, J., & Smith, B. D. 2009, MNRAS, 393, 99. [doi:10.1111/j.1365-2966.2008.14191.x](https://doi.org/10.1111/j.1365-2966.2008.14191.x)

## Contact

Wu Yichen, Columbia University

## License

This code is released under the [MIT License](LICENSE). The cooling tables are not covered by this license.
