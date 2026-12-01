# Bayesian Inversion for Exoplanet Interior Structure (MCMC)

Final project for *Inversion* (Colorado School of Mines, 2025). I infer the interior composition of the super-Earth **Kepler-36b** from only its measured mass and radius, using Markov chain Monte Carlo. The setup follows a published exoplanet interior-structure study, and the data values come from that paper.

## Problem
Mass and radius alone do not uniquely determine what a planet is made of: many internal structures fit the same two numbers. A Bayesian approach gives a *posterior distribution* over the possible structures instead of a single best fit.

- **Data:** R = 1.486 R_earth, M = 4.45 M_earth (with asymmetric mass uncertainties).
- **Unknowns (5):** Fe/Si ratio, Mg/Si ratio, core radius, central pressure, central temperature. The Si mass fraction is derived from Fe/Si and Mg/Si.
- **Priors:** uniform over physically plausible bounds.

## Method
1. **Forward model** (`inversion_final_project.ipynb`): integrate three coupled ODEs outward from the planet's center with `scipy.integrate.solve_ivp`, stopping at a 1 bar surface pressure.
   - mass: dm/dr = 4πr²ρ
   - pressure: dP/dr = −ρg
   - temperature: dT/dr = −αgT/C_p (adiabat)
2. **Equation of state** (`helper.py`): density, thermal expansivity and heat capacity for an iron core and a Mg/Fe/Si mantle, with a pressure-dependent phase transition.
3. **Likelihood:** Gaussian in radius and mass (two-sided Gaussian for mass).
4. **Sampling:** affine-invariant ensemble sampler (`emcee`), 20 walkers, 3000 steps (~20 min on a laptop).

## Results
![prior vs posterior](results.png)

The notebook produces histograms of the prior (blue) and posterior (orange) for Si, Fe/Si, Mg/Si and core radius. Comparing the two shows which parameters the mass and radius data constrain (posterior differs from prior) and which they leave unconstrained (posterior matches prior).

## Run it
```bash
pip install -r requirements.txt
jupyter notebook inversion_final_project.ipynb
```
`cubePlot.py` and `gauss.py` are small plotting/utility helpers provided with the course.

## Files
| File | Purpose |
|---|---|
| `inversion_final_project.ipynb` | Forward model, likelihood, MCMC, plots |
| `helper.py` | Core and mantle equation-of-state functions |
| `cubePlot.py`, `gauss.py` | Course utility modules |
| `results.png` | Prior vs. posterior histograms |
