"""Reproduce the matched finite-spacing energy scan at beta=40."""

import argparse
import ast
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from numba import njit
from scipy.linalg import eigh
from scipy.stats import chi2


BETA = 40
SLICES = (160, 200, 267, 400, 571, 800, 1000, 1600)
ALPHA = 0.4
X_MIN = 1 / np.sqrt(ALPHA)
SEED = 142_400
HERE = Path(__file__).resolve().parent


def notebook_kernels():
    """Load just the sampler definitions, without running production cells."""
    names = {"potential", "virial_energy", "local_sweep", "shift_path",
             "sample_paths", "autocorrelation", "integrated_time"}
    notebook = json.loads((HERE / "double_well_mcmc.ipynb").read_text())
    definitions = [
        node
        for cell in notebook["cells"] if cell["cell_type"] == "code"
        for node in ast.parse("".join(cell["source"])).body
        if isinstance(node, ast.FunctionDef) and node.name in names
    ]
    if len(definitions) != len(names) or {node.name for node in definitions} != names:
        raise RuntimeError("Could not locate all sampler definitions in the notebook")
    namespace = {"np": np, "njit": njit, "ALPHA": ALPHA}
    exec(compile(ast.Module(body=definitions, type_ignores=[]),
                 "double_well_mcmc.ipynb", "exec"), namespace)
    return namespace


def transfer_energy(n, dx):
    """Virial energy from diag(K**N) for the same primitive action."""
    step = BETA / n
    x = np.linspace(-6, 6, round(12 / dx) + 1)[1:-1]
    potential = ALPHA * x**4 - 2 * x**2 + 1 / ALPHA
    kernel = (dx / np.sqrt(2 * np.pi * step)) * np.exp(
        -(x[:, None] - x)**2 / (2 * step) - step * (potential[:, None] + potential) / 2
    )
    values, vectors = eigh(kernel, subset_by_index=(len(x) - 40, len(x) - 1))
    weights = (values / values[-1])**n
    virial = 3 * ALPHA * x**4 - 4 * x**2 + 1 / ALPHA
    return float((weights @ (vectors**2).T @ virial) / weights.sum())


def chain(kernel, integrated_time, n, sweeps, scheme, index):
    step = BETA / n
    rng = np.random.default_rng(np.random.SeedSequence([SEED, n, scheme, index]))
    start = -1 if index % 2 == 0 else 1
    path = np.full(n, start * X_MIN)
    energy, center, _, local, shift = kernel(
        path, step, 2.5 * np.sqrt(step), scheme * 2 * X_MIN, sweeps, sweeps + 1, rng
    )
    energy, center = energy[sweeps // 5:], center[sweeps // 5:]
    return {"start": start, "energy": float(energy.mean()),
            "tau_energy": float(integrated_time(energy)),
            "right_center_fraction": float(np.mean(center > 0)),
            "local_acceptance": float(local), "shift_acceptance": float(shift)}


def fit(x, y, sigma, degree):
    design = np.polynomial.polynomial.polyvander(x, degree)
    scaled = design / sigma[:, None]
    coefficients = np.linalg.lstsq(scaled, y / sigma, rcond=None)[0]
    covariance = np.linalg.inv(scaled.T @ scaled)
    statistic = float(np.sum(((y - design @ coefficients) / sigma)**2))
    dof = len(x) - degree - 1
    return {"coefficients": coefficients.tolist(), "intercept_se": float(np.sqrt(covariance[0, 0])),
            "chi2": statistic, "dof": dof, "p": float(chi2.sf(statistic, dof))}


def run(args):
    kernels = notebook_kernels()
    sampler, tau = kernels["sample_paths"], kernels["integrated_time"]
    sampler(np.ones(2), 0.1, 1.0, 0.0, 2, 3, np.random.default_rng(SEED))
    rows = []
    with ThreadPoolExecutor(args.workers) as pool:
        for n in args.slices:
            transfer = transfer_energy(n, 0.025)
            refined = transfer_energy(n, 0.0125)
            row = {"n": n, "dtau": BETA / n, "transfer_energy": refined,
                   "transfer_grid_difference": abs(refined - transfer)}
            jobs = [[pool.submit(chain, sampler, tau, n, args.sweeps, scheme, i)
                     for i in range(args.chains)] for scheme in (0, 1)]
            for label, group in zip(("local", "shift"), jobs):
                chains = [job.result() for job in group]
                energies = np.array([c["energy"] for c in chains])
                row[label] = {"energy": float(energies.mean()),
                              "se": float(energies.std(ddof=1) / np.sqrt(args.chains)),
                              "tau_energy": float(np.mean([c["tau_energy"] for c in chains])),
                              "chains": chains}
            rows.append(row)
            print(f"N={n:4d}  transfer={refined:.7f}  " + "  ".join(
                f"{key}={row[key]['energy']:.6f}+/-{row[key]['se']:.6f}"
                for key in ("local", "shift")), flush=True)
    x = np.array([r["dtau"]**2 for r in rows])
    fits = {}
    if len(rows) >= 4:
        fine = x <= 0.1**2
        for key in ("local", "shift"):
            y, error = (np.array([r[key][field] for r in rows]) for field in ("energy", "se"))
            fits[key] = {"linear": fit(x, y, error, 1),
                         "quadratic": fit(x, y, error, 2)}
            if fine.sum() >= 3:
                fits[key]["fine_linear"] = fit(x[fine], y[fine], error[fine], 1)
    return {"beta": BETA, "seed": SEED, "sweeps": args.sweeps, "chains": args.chains,
            "burn_fraction": 0.2, "rows": rows, "fits": fits}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sweeps", type=int, default=400_000)
    parser.add_argument("--chains", type=int, default=8)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--slices", type=int, nargs="+", default=SLICES)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if (args.sweeps < 100 or args.chains < 4 or args.chains % 2 or args.workers < 1
            or min(args.slices) < 2 or sorted(set(args.slices)) != list(args.slices)):
        parser.error("Use at least 100 sweeps, an even chain count >=4, and increasing unique slice counts")
    result = run(args)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
