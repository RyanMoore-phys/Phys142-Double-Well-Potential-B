# Double-Well Potential with Path-Integral Monte Carlo

PHYS 142/242 final project by Dylan Dahlke, Heriberto Lopez, Ryan Moore, and Ken Nguyen.

This repository studies a one-dimensional quantum particle in the symmetric double well

$$
V(x)=\alpha x^4-2x^2+\frac{1}{\alpha},\qquad
\alpha=0.4,\qquad m=\hbar=k_B=1.
$$

Closed imaginary-time paths are sampled with Metropolis Monte Carlo. The saved notebook addresses the three project tasks: the low-temperature energy and position density, the tunneling gap from an imaginary-time correlation function, and finite-temperature behavior. Independent finite-difference eigenstates provide benchmarks; they are not inputs to the sampler.

## Repository contents

| File | Purpose |
|---|---|
| [`double_well_mcmc.ipynb`](double_well_mcmc.ipynb) | Complete implementation, saved production outputs, figures, statistical analysis, and discussion |
| [`validate_project.py`](validate_project.py) | Fast deterministic and short-run implementation checks; it does not reproduce the production statistics |
| [`requirements.txt`](requirements.txt) | Minimum compatible Python package versions |
| [`Quantum_Tunneling_in_a_Double_Well_Potential_Using_Path_Integral_Monte_Carlo.pdf`](Quantum_Tunneling_in_a_Double_Well_Potential_Using_Path_Integral_Monte_Carlo.pdf) | Final report. The main text occupies pages 1–4. Figure 2 on page 2 compares both energy scans. |
| [`PHYS142_Double_Well_Overleaf.zip`](PHYS142_Double_Well_Overleaf.zip) | LaTeX source and report figures corresponding to the PDF |
| [`PHYS142_Double_Well_Presentation_Final.pptx`](PHYS142_Double_Well_Presentation_Final.pptx) | 16-slide presentation with the matched scan and speaking notes |
| [`PHYS142_Double_Well_Presentation_Final.pdf`](PHYS142_Double_Well_Presentation_Final.pdf) | Slide-only presentation PDF |
| [`energy_scan.py`](energy_scan.py), [`energy_scan_results.json`](energy_scan_results.json) | Matched $\beta=40$ scan and recorded chain statistics, transfer-matrix energies, and fits |
| [`plot_energy_scan.py`](plot_energy_scan.py), [`energy_scan_matched.png`](energy_scan_matched.png) | Figure generation and comparison plot |

## Run the project

Python 3.10 or newer is recommended. Clone the repository, install the listed packages into an existing Python installation if needed, and open the notebook:

```bash
git clone https://github.com/RyanMoore-phys/Phys142-Double-Well-Potential-B.git
cd Phys142-Double-Well-Potential-B
python3 -m pip install -r requirements.txt
python3 -m jupyter notebook double_well_mcmc.ipynb
```

Run cells in order from a fresh kernel. The production cells include multiple independent chains and runs of up to two million sweeps per chain, so a complete execution can be computationally expensive. The committed notebook retains the group's original saved outputs and figures for review without a rerun.

For a quick implementation check:

```bash
python3 validate_project.py
```

The validation script checks the finite-difference spectrum, the FFT correlation against a direct calculation, local-action bookkeeping, invariance of the kinetic action under whole-path translations, a short sampler acceptance test, constrained correlation fitting, and the finite-spacing transfer-matrix gap. Passing it is an implementation check, not evidence that the saved long-run error bars have been independently reproduced.

## Numerical method

- **Benchmark:** The Hamiltonian is discretized with centered second-order finite differences on $[-6,6]$ and diagonalized with `scipy.linalg.eigh_tridiagonal`.
- **Path sampling:** A periodic path of $N$ slices is weighted with the primitive Euclidean action. Each sweep attempts a local displacement of every slice. Selected runs also attempt a translation of the whole path, whose kinetic action is exactly invariant.
- **Energy:** The virial estimator $\langle V+\tfrac12 xV'\rangle_\beta$ is measured every sweep. At nominal $\beta=40$, five imaginary-time spacings are extrapolated linearly in $\delta\tau^2$.
- **Tunneling gap:** The parity-even correlation $C(\tau)=\langle x(0)x(\tau)\rangle_\beta$ is averaged over time origins with an FFT and fit to a two-state cosh form at $\beta=20$.
- **Uncertainties:** Eight independently seeded chains are divided into blocks. Means use blocked standard errors, while fitted correlation parameters use a leave-one-block-out jackknife.
- **Finite temperature:** Simulations at $\beta=9,4,2,1,0.5$ are compared with spectral thermal densities and energies.

## Saved results

These values are the saved notebook measurements, not a new rerun:

| Quantity | Path-integral MCMC | Eigenstate benchmark |
|---|---:|---:|
| Continuum extrapolation at nominal $\beta=40$ | $1.2361\pm0.0021$ | $\langle H\rangle_{\beta=40}=1.2357$; $E_0=1.2345$ |
| $\Delta E$ with local moves | $0.1107\pm0.0053$ | $0.11243$ |
| $\Delta E$ with local and shift moves | $0.1060\pm0.0034$ | $0.11243$ |
| $|\langle\phi_0|x|\phi_1\rangle|$ with local and shift moves | $1.3486\pm0.0036$ | $1.3512$ |
| Thermal energies, $\beta=0.5$ through $9$ | Within $1.4$ reported standard errors | Spectral sum |

The extrapolated energy at finite $\beta$ estimates the continuum **thermal** energy. It closely approximates $E_0$ here, but is not exactly the ground-state eigenvalue. A deterministic transfer-matrix check gives a primitive-action gap of approximately $0.11183$ at $\delta\tau=0.1$, compared with the continuum value $0.11243$; therefore finite spacing alone is too small to explain the full difference in the shifted-run central value.

## Extension after presentation feedback

The original slide 7 used local moves alone. Figure 2 of the report and slide 7 of the final deck show the matched comparison. The instructor asked how the original energy scan would look with whole-path translations and whether finer grids would support the linear extrapolation. We kept the original local-only results and ran a separate matched comparison at exactly $\beta=40$ using $N=160,200,267,400,571,800,1000,1600$ and $\delta\tau=40/N$. Each scheme used eight independently seeded chains per spacing, four started in each well, 400,000 sweeps per chain, and 20% burn-in. Energy errors use the standard error across the eight chain means.

Both schemes target the same equilibrium energy for the primitive action. The figure shows the two MCMC scans and a deterministic energy from the transfer-matrix marginal at each spacing. We compared a linear fit in $u=\delta\tau^2$, a linear fit restricted to $\delta\tau\le0.1$, and a quadratic fit in $u$.

| Fit | Local intercept | Local + shift intercept |
|---|---:|---:|
| Linear, all eight spacings | 1.23616 ± 0.00208 | 1.23383 ± 0.00100 |
| Linear, five spacings with $\delta\tau\le0.1$ | 1.24257 ± 0.00526 | 1.23546 ± 0.00244 |
| Quadratic in $u$, all eight spacings | 1.23676 ± 0.00305 | 1.23419 ± 0.00150 |

At each spacing the methods agree within 1.14 combined standard errors. Local + shift had smaller estimated energy errors at all eight spacings. At the finest spacing, the mean estimated energy autocorrelation fell from 470 to 171 sweeps. The MCMC uncertainties are too large to resolve curvature. In the deterministic data, the largest residual relative to an unweighted straight line fell from about 0.00096 across the full range to 0.000031 across the fine subset. The fine-subset deterministic intercept was 1.23571, consistent with the spectral thermal energy of 1.2357. Fit uncertainties quantify the sampling errors propagated through each fit and leave residual equilibration and model bias unaccounted for.

A full seeded replay of all 128 matched-scan chains reproduced the archived energy means and standard errors to within $10^{-14}$. Recomputing both panels from the saved chain summaries confirmed the plotted points and error bars. A separate spatial grid reproduced all eight transfer-matrix energies to within $10^{-10}$. The replay checks reproducibility with the recorded seeds. The transfer matrix supplies the independent equilibrium comparison.

Replot the saved data or repeat the scan with the existing Python installation:

```bash
python3 plot_energy_scan.py energy_scan_results.json energy_scan_matched.png
OPENBLAS_NUM_THREADS=1 python3 energy_scan.py --output energy_scan_rerun.json
```

The scan reuses the notebook's sampling kernels and reports the energy autocorrelation, acceptance, and fraction of positive path centers for each chain. Use a different output filename for a rerun so the archived dataset remains available.

## Interpretation and limitations

- All original production chains start in the right well. At the finest spacing in the original Problem A scan, the unsymmetrized right-well occupation is $0.614\pm0.053$, so equal well sampling is not established by the symmetrized density.
- The Problem B blocks span about five measured autocorrelation times of the path center. The autocorrelation time of the correlation estimator itself was not measured, so block independence for the gap fit remains a limitation.
- Whole-path translations greatly improve path-center mixing, but $C(\tau)$ is even under a global sign reversal. Faster center mixing is therefore not, by itself, proof that the correlation estimator is fully equilibrated.
- The gap was measured by MCMC at only $\delta\tau=0.1$; no MCMC continuum extrapolation of the gap was performed.
- The displayed histogram statistic treats bins as independent and is descriptive, not a rigorous correlated goodness-of-fit test. Samples outside the plotted interval should also be monitored in future runs.
- The spectral energy was checked for convergence in box size and number of eigenstates. Density convergence was not separately quantified in every histogram bin.
- At high temperature the normalized density broadens on the scale $(\alpha\beta)^{-1/4}$; it does not approach a normalized uniform distribution on the real line.

Useful follow-up checks would compare left- and right-well initializations, test the fitted gap against larger block sizes, measure autocorrelation for the correlation estimator, and repeat the gap calculation at several $\delta\tau$ values.

## Reproducibility notes

The original code rounds $N=\beta/\delta\tau$. For nominal $\delta\tau=0.15$ and $0.07$ in Problem A this gives effective inverse temperatures of $40.05$ and $39.97$. The induced thermal-energy shifts are negligible relative to the saved statistical errors, so the original results are retained. New simulations should choose integer $N$ first and then set $\delta\tau=\beta/N$.

The local audit and fast validation were run with Python 3.11.13, NumPy 1.26.4, SciPy 1.13.1, Matplotlib 3.9.2, Numba 0.60.0, and nbformat 5.9.2. Exact results may vary slightly across platforms and library versions.

## References

1. K. Banerjee and S. P. Bhatnagar, “Two-well oscillator,” *Phys. Rev. D* **18**, 4767 (1978).
2. S. Mittal, M. J. Westbroek, P. R. King, and D. D. Vvedensky, “Path integral Monte Carlo method for the quantum anharmonic oscillator,” *Eur. J. Phys.* **41**, 055401 (2020).
3. M. Creutz and B. Freedman, “A statistical approach to quantum mechanics,” *Ann. Phys.* **132**, 427 (1981).
4. H. Flyvbjerg and H. G. Petersen, “Error estimates on averages of correlated data,” *J. Chem. Phys.* **91**, 461 (1989).
