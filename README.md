# Hubble tension: code

A small numerical study of the Hubble tension. It computes the
background expansion, the sound horizon and the acoustic scale, and estimates how
large a systematic error in the Cepheid calibration would have to be to reconcile
Planck with SH0ES. `python run_all.py` regenerates the figures in `plots/`.

## Results

| Quantity | Value |
|---|---|
| Planck 2018 (CMB) | 67.4 ± 0.5 km/s/Mpc |
| SH0ES 2022 (Cepheids) | 73.04 ± 1.04 km/s/Mpc |
| CCHP 2021 (TRGB) | 69.8 ± 1.7 km/s/Mpc |
| Planck–SH0ES tension | 4.9 σ |
| Planck–CCHP tension | 1.4 σ |
| SH0ES–CCHP tension | 1.6 σ |
| Monte Carlo result | 73.01 ± 1.66 km/s/Mpc (2.3%) |
| Shift needed to close the tension | 0.17 mag (8% in distance) |

The five systematic terms are the zero point, the slope, the metallicity
coefficient, the [Fe/H] offset and the reddening. If all of them are shifted
coherently by their 1σ uncertainties in the same direction, they add up to
about 0.09 mag, roughly half of the 0.17 mag required to move SH0ES onto Planck.
The metallicity term is the largest single contribution (about 1.0 km/s/Mpc),
followed by the zero point, the [Fe/H] offset and the reddening (about 0.7
each). Within this model, no single systematic can close the gap. The Monte
Carlo is seeded (seed=0), so reruns give the same numbers.

## Figures

![Hubble tension](plots/hubble_tension_gaussian.png)

![Monte Carlo](plots/monte_carlo_h0.png)

The distance-ladder and expansion-rate figures are in `plots/`.

## Running

```bash
python3 -m venv .venv
source .venv/bin/activate        # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_all.py
```

A full run takes a few seconds and writes the figures with German labels. Each script also runs on its own, for example
`python src/monte-carlo-sim.py`. Numbers are printed to stdout, figures are
written to `plots/` (PDF for cosmology and distance, PNG for the two shown above).

## Files

| File | Purpose |
|---|---|
| `src/cosmology-solver.py` | E(z) (analytic, with a `solve_ivp` cross-check), z*, r_s, D_A, H0 from θ*, age of the universe |
| `src/distance-ladder.py` | Plot of the three distance-ladder rungs |
| `src/monte-carlo-sim.py` | 10,000 draws of the Cepheid calibration, H0 distribution and tornado plot |
| `src/tension-analysis.py` | Gaussian tension between the measurements, required Δμ |
| `run_all.py` | Runs the four scripts in order |

## Limitations

- The Cepheid sample is synthetic, and the five systematic uncertainties are
  order-of-magnitude estimates from the literature. This is not a reproduction
  of the SH0ES error budget.
- The systematics are treated as independent and added in quadrature. In
  reality, dust reddening and metallicity are correlated.
- Malmquist bias is ignored.
- The recombination calculation is simplified. The fitted r_s is about 4%
  above the quadrature result, and the latter is used; the inferred H0 is 68.6
  instead of 67.4.

## References

- Planck Collaboration (2020): *Planck 2018 results. VI. Cosmological parameters*, A&A 641, A6. [arXiv:1807.06209](https://arxiv.org/abs/1807.06209)
- Riess et al. (2022): *A Comprehensive Measurement of the Local Value of the Hubble Constant*, ApJL 934, L7. [arXiv:2112.04510](https://arxiv.org/abs/2112.04510)
- Freedman (2021): *Measurements of the Hubble Constant: Tensions in Perspective*, ApJ 919, 16. [arXiv:2106.15656](https://arxiv.org/abs/2106.15656)
