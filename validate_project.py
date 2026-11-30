"""Fast validation checks for the PHYS 142 double-well project.

This script checks implementation details and deterministic benchmarks. It does
not reproduce the long production runs or independently validate their quoted
statistical errors.
"""

from __future__ import annotations

import sys

import numpy as np
from numba import njit
from scipy.linalg import eigh, eigh_tridiagonal
from scipy.optimize import curve_fit


ALPHA = 0.4
X_MIN = 1 / np.sqrt(ALPHA)


@njit
def potential(x):
    return ALPHA * x**4 - 2 * x**2 + 1 / ALPHA


def eigenstates(n_states=4, half_width=6.0, n_grid=4800):
    x = np.linspace(-half_width, half_width, n_grid + 1)[1:-1]
    dx = x[1] - x[0]
    diagonal = 1 / dx**2 + potential(x)
    off_diagonal = np.full(x.size - 1, -0.5 / dx**2)
    energies, states = eigh_tridiagonal(
        diagonal,
        off_diagonal,
        select="i",
        select_range=(0, n_states - 1),
    )
    states /= np.sqrt(dx)
    return x, dx, energies, states


def euclidean_action(path, dtau):
    kinetic = np.sum((np.roll(path, -1) - path) ** 2) / (2 * dtau)
    return kinetic + dtau * np.sum(potential(path))


def local_action_change(path, index, new_value, dtau):
    left = path[index - 1]
    old = path[index]
    right = path[(index + 1) % path.size]
    kinetic = (
        (right - new_value) ** 2
        + (new_value - left) ** 2
        - (right - old) ** 2
        - (old - left) ** 2
    ) / (2 * dtau)
    return kinetic + dtau * (potential(new_value) - potential(old))


def fft_correlation(paths):
    spectrum = np.fft.rfft(paths, axis=1)
    return np.fft.irfft(
        np.abs(spectrum) ** 2, n=paths.shape[1], axis=1
    ) / paths.shape[1]


def direct_correlation(paths):
    n = paths.shape[1]
    return np.array(
        [[np.mean(path * np.roll(path, -lag)) for lag in range(n)] for path in paths]
    )


@njit
def short_sampler(path, dtau, sweeps, seed):
    np.random.seed(seed)
    accepted = 0
    hit_size = 2.5 * np.sqrt(dtau)
    for _ in range(sweeps):
        for index in range(path.size):
            left = path[index - 1]
            old = path[index]
            right = path[(index + 1) % path.size]
            new = old + np.random.uniform(-hit_size, hit_size)
            kinetic = (
                (right - new) ** 2
                + (new - left) ** 2
                - (right - old) ** 2
                - (old - left) ** 2
            ) / (2 * dtau)
            change = kinetic + dtau * (potential(new) - potential(old))
            if change <= 0 or np.random.random() < np.exp(-change):
                path[index] = new
                accepted += 1
    return accepted / (sweeps * path.size)


def two_state(tau, amplitude, gap, beta):
    return amplitude * np.cosh(gap * (tau - beta / 2)) / np.cosh(beta * gap / 2)


def fit_two_state(tau, correlation, beta):
    parameters, _ = curve_fit(
        lambda t, amplitude, gap: two_state(t, amplitude, gap, beta),
        tau,
        correlation,
        p0=(1.8, 0.1),
        bounds=((0.0, 0.0), (np.inf, np.inf)),
        maxfev=20_000,
    )
    return parameters


def transfer_matrix_gap(dtau, half_width=6.0, dx=0.025):
    x = np.arange(-half_width + dx, half_width, dx)
    kernel = np.exp(
        -((x[:, None] - x[None, :]) ** 2) / (2 * dtau)
        - 0.5 * dtau * (potential(x[:, None]) + potential(x[None, :]))
    )
    kernel *= dx / np.sqrt(2 * np.pi * dtau)
    eigenvalues = eigh(
        kernel,
        subset_by_index=(kernel.shape[0] - 2, kernel.shape[0] - 1),
        eigvals_only=True,
    )
    return np.log(eigenvalues[-1] / eigenvalues[-2]) / dtau


def check(name, condition, detail):
    if not condition:
        raise AssertionError(f"{name}: {detail}")
    print(f"PASS  {name}: {detail}")


def main():
    x, dx, energies, states = eigenstates()
    gap = energies[1] - energies[0]
    x01 = abs(dx * np.sum(states[:, 0] * x * states[:, 1]))
    check("finite-difference E0", abs(energies[0] - 1.2345072) < 3e-6, f"{energies[0]:.7f}")
    check("finite-difference gap", abs(gap - 0.1124337) < 3e-6, f"{gap:.7f}")
    check("position matrix element", abs(x01 - 1.3512) < 2e-4, f"{x01:.6f}")

    rng = np.random.default_rng(142)
    paths = rng.normal(size=(3, 24))
    check(
        "FFT correlation",
        np.allclose(fft_correlation(paths), direct_correlation(paths), atol=2e-14),
        "matches the direct periodic average",
    )

    path = rng.normal(size=31)
    index = 7
    proposed = path[index] + 0.37
    changed = path.copy()
    changed[index] = proposed
    local_delta = local_action_change(path, index, proposed, 0.1)
    full_delta = euclidean_action(changed, 0.1) - euclidean_action(path, 0.1)
    check("local action change", abs(local_delta - full_delta) < 2e-13, f"error={local_delta-full_delta:.2e}")

    shift = 0.83
    kinetic = lambda p: np.sum((np.roll(p, -1) - p) ** 2)
    check(
        "translation kinetic invariance",
        abs(kinetic(path + shift) - kinetic(path)) < 2e-13,
        "whole-path shift leaves every kinetic link unchanged",
    )

    acceptance = short_sampler(np.full(200, X_MIN), 0.1, 3_000, 142)
    check("short-run acceptance", 0.35 < acceptance < 0.50, f"{acceptance:.3f}")

    beta = 20.0
    tau = np.arange(2.5, 10.01, 0.1)
    expected = np.array([1.82, 0.11243])
    fitted = fit_two_state(tau, two_state(tau, *expected, beta), beta)
    check(
        "positive constrained fit",
        np.allclose(fitted, expected, rtol=2e-8, atol=2e-10),
        f"amplitude={fitted[0]:.6f}, gap={fitted[1]:.6f}",
    )

    discrete_gap = transfer_matrix_gap(0.1)
    check(
        "transfer-matrix gap at dtau=0.1",
        abs(discrete_gap - 0.1118336) < 8e-6,
        f"{discrete_gap:.7f} (continuum {gap:.7f})",
    )

    print("\nAll fast validation checks passed.")
    print("These checks do not rerun or reproduce the saved production simulations.")


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"FAIL  {error}", file=sys.stderr)
        raise
