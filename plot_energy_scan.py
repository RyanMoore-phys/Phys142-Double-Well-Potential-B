"""Plot the matched scans and the fine-grid region from a saved result file."""

import argparse
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator


def plot(result):
    rows = result["rows"]
    x = np.array([row["dtau"]**2 for row in rows])
    transfer = np.array([row["transfer_energy"] for row in rows])
    continuum = 1.2357
    fig, axes = plt.subplots(1, 2, figsize=(7.5, 4.3), layout="constrained")
    handles = []
    for ax, zoom in zip(axes, (False, True)):
        if not zoom:
            handles.append(ax.axhline(continuum, color="#7c4c55", ls=":", label=r"Continuum at $\beta=40$"))
        else:
            ax.axhline(continuum, color="#7c4c55", ls=":")
        order = np.argsort(x)
        line, = ax.plot(np.r_[0, x[order]], np.r_[continuum, transfer[order]],
                        color="#444444", ls="--", lw=1.2, label="Transfer matrix")
        if not zoom:
            handles.append(line)
        mask = x <= 0.01001 if zoom else np.ones(x.shape, dtype=bool)
        for key, label, color, marker in [
            ("local", "Local", "#007c91", "o"),
            ("shift", "Local + shift", "#aa532f", "s"),
        ]:
            energy = np.array([row[key]["energy"] for row in rows])
            error = np.array([row[key]["se"] for row in rows])
            marks = ax.errorbar(x[mask], energy[mask], yerr=error[mask], fmt=marker,
                                mfc="white" if key == "shift" else color,
                                color=color, ms=4, capsize=2, label=label)
            if not zoom:
                handles.append(marks)
        right = 0.0108 if zoom else float(x.max()) * 1.05
        ax.set(xlim=(-0.025 * right, right), xlabel=r"$\delta\tau^2$",
               title="Fine-grid detail" if zoom else "All spacings")
        if zoom:
            lower = min((row[key]["energy"] - row[key]["se"]
                         for row in rows if row["dtau"]**2 <= 0.01001
                         for key in ("local", "shift")))
            upper = max((row[key]["energy"] + row[key]["se"]
                         for row in rows if row["dtau"]**2 <= 0.01001
                         for key in ("local", "shift")))
            ax.set_ylim(min(lower, transfer[mask].min()) - 0.002,
                        max(upper, continuum) + 0.002)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        ax.yaxis.set_major_locator(MaxNLocator(6))
        ax.grid(alpha=0.15)
    axes[0].set_ylabel(r"Virial energy $\langle H\rangle_{\beta=40}$")
    fig.legend(handles=handles, loc="outside lower center", ncol=2)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    figure = plot(json.loads(args.results.read_text()))
    figure.savefig(args.output, dpi=210)


if __name__ == "__main__":
    main()
