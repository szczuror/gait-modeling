# Human gait modeling

Parameter estimation for an ODE model of leg motion during walking, in MATLAB. The estimator recovers the model parameters from knee and ankle positions. It was tested by Monte Carlo on synthetic data and then fitted to 1,641 real gait cycles of 138 adults.

<p align="center">
  <img src="results/readme/gait.gif" alt="Measured leg motion and the fitted model for the median-quality fit">
</p>

---

## Results

**Synthetic data.** Without noise, the estimator recovers all six parameters with relative error below $10^{-9}$, for the nominal values and for 50 random parameter sets. With noise (4 noise types × 9 levels × 500 runs, 18,000 fits), the error is proportional to the noise level and the estimates are practically unbiased. The variance and time correlation of the noise matter, its distribution does not: uniform noise and noise with outliers give the same errors as Gaussian noise, while AR(1) noise with the same variance makes them 3.5–4× larger.

<p align="center"><img src="results/readme/noise.png" alt="Relative RMS error of each parameter vs noise level" width="90%"></p>

Relative RMS error of the estimates at σ = 1 cm (nominal parameters, 500 runs):

<div align="center">

| Noise | $f$ | $\alpha_{max}$ | $\beta_{max}$ | $l_f$ | $l_t$ | $\tau$ (of the period) |
|-------|----:|---------------:|--------------:|------:|------:|-----------------------:|
| white Gaussian | 0.03% | 0.27% | 0.55% | 0.13% | 0.20% | 0.07% |
| AR(1), $\rho = 0.9$ | 0.09% | 1.0% | 2.1% | 0.54% | 0.84% | 0.24% |

</div>

**Real data.** The model was fitted to every gait cycle of the [Van Criekinge et al. (2023)](https://doi.org/10.1038/s41597-023-02767-y) dataset: 138 able-bodied adults aged 21–86, recorded with Vicon at 100 Hz. Medians (IQR) over subjects:

<div align="center">

| Fit error | Median (IQR) |
|-----------|-------------:|
| Knee position RMSE | 3.1 cm (2.4–4.0) |
| Ankle position RMSE | 6.4 cm (6.0–6.9) |
| Hip angle $\alpha$ RMSE | 4.4° (3.4–5.8) |
| Knee angle $\beta$ RMSE | 11.0° (9.1–13.5) |

</div>

<p align="center"><img src="results/readme/mean_angles.png" alt="Mean hip and knee angles over all cycles, measured vs model" width="90%"></p>

The model follows the thigh well but the knee poorly. This comes from the form of the equations, not from the fit: $\alpha$ is symmetric around zero, the thigh takes as long to swing forward as back, and $\beta$ has a fixed shape whose two peaks are locked to the phase of $\alpha$.

## Model

The model, given in the task statement, describes the hip angle $\alpha$ and the knee angle $\beta$ with three ODEs ($\gamma$ is an auxiliary variable):

```math
\begin{aligned}
\dot\alpha &= -2\pi f\,\alpha_{max}\,\gamma \\
\dot\beta &= \tfrac{4}{3}\gamma^2\beta_{max} + \tfrac{8}{3}\,\gamma\,\alpha\,\frac{\beta_{max}}{\alpha_{max}}\left[\mathrm{atan2}\left(\gamma, \frac{\alpha}{\alpha_{max}}\right) \bmod 2\pi\right] \\
\dot\gamma &= \frac{2\pi f}{\alpha_{max}}\,\alpha
\end{aligned}
```

where $f$ is the cadence and $\alpha_{max}$, $\beta_{max}$ set the ranges of the angles. With the hip at the origin, the knee and ankle positions are

```math
x_k = l_f \sin\alpha, \quad y_k = -l_f \cos\alpha, \quad x_a = x_k - l_t \sin(\beta - \alpha), \quad y_a = y_k - l_t \cos(\beta - \alpha)
```

where $l_f$ and $l_t$ are the lengths of the femur and tibia.

**Closed-form solution.** The equations for $\alpha$ and $\gamma$ form a harmonic oscillator, and after substituting it the equation for $\beta$ can be integrated directly. With $\omega = 2\pi f$ and $\theta(t) = (\omega t + \pi) \bmod 2\pi$:

```math
\alpha(t) = -\alpha_{max}\cos\omega t, \qquad \beta(t) = \frac{2\beta_{max}}{3\pi f}\,\theta(t)\sin^2\omega t
```

This solution was used to check `ode45` and as a fast model in the estimator. A time shift $\tau$ of the cycle start is added for real data, so the estimated parameters are $\mathbf{p} = [f, \alpha_{max}, \beta_{max}, l_f, l_t, \tau]$.

## Estimation

The joint angles and bone lengths are first computed from the positions by inverse kinematics. Then:

1. **Initial guess, in closed form.** The bone lengths are the medians of the hip–knee and knee–ankle distances, $f$ is the peak of the zero-padded FFT of $\alpha$, $\tau$ comes from the phase of $\alpha$ at that frequency, $\alpha_{max}$ from the RMS of $\alpha$, and $\beta_{max}$ from linear least squares, since $\beta$ is linear in $\beta_{max}$.
2. **Nonlinear least squares.** All six parameters are fitted together by minimizing the squared distance between the measured and modelled knee and ankle positions (`lsqnonlin`, trust-region-reflective with bounds). The cost has local minima in $f$ and $\tau$, so the initial guess matters.

## Experiments

| Script | What it does |
|--------|--------------|
| `e1_model` | Closed-form solution vs `ode45` at several tolerances |
| `e2_synthetic_check` | Noise-free test, nominal and 50 random parameter sets |
| `e3_noise` | Monte Carlo: 4 noise types, 9 noise levels, 500 runs each |
| `e4_single_cycle` | Estimation from a single gait cycle, as in the real data |
| `e5_data_prep` | Extraction of sagittal-plane knee and ankle positions from the dataset |
| `e6_real_fit` | Fit to every real cycle, fit quality and residuals |
| `e6_animation` | Animation of the best, median and worst fit |

## Running

Requires MATLAB (tested on R2026b) with the Optimization Toolbox.

```matlab
setup_paths
run_all   % all figures and tables of the report
```

Figures and tables go to `results/`. After the first run, the Monte Carlo runs and the real-data fits are cached in `results/cache`. `e1`–`e4` need no data. For `e5` and `e6`, download `MAT_normalizedData_AbleBodiedAdults_v06-03-23.mat` (6 GB) from [figshare](https://doi.org/10.6084/m9.figshare.c.6503791.v1) into `data/`. The first run of `e5_data_prep` saves an extract to `data/processed`.

```
src/           model, kinematics, noise and the estimator
experiments/   e1–e6 and run_all
helpers/       figure style, export and LaTeX tables
report/        report (LaTeX)
results/       figures and tables of the report, README figures
```

The full report, with derivations and all results, is in [`report/main.pdf`](report/main.pdf) (in Polish).

## Authors

- [Igor Kowalik](https://github.com/szczuror)
- [Michał Juszkiewicz](https://github.com/yumikeuy)

Project for the Mathematical Modeling course at Warsaw University of Technology.
