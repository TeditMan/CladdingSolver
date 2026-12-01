
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def load_grid(csv_path: Path):
    data = np.genfromtxt(csv_path, delimiter=",", names=True, dtype=float)
    data = np.atleast_1d(data)

    if data.size == 0:
        raise ValueError("CSV contains no nodes")

    nr = int(np.max(data["i"])) + 1
    nz = int(np.max(data["j"])) + 1

    if data.size != nr * nz:
        raise ValueError("Incomplete grid: expected Nr * Nz rows")

    fields = {}

    for key in ("r_m", "z_m", "v_m", "w_m", "eps_rr", "von_mises_Pa"):
        fields[key] = np.full((nz, nr), np.nan)

    for node in data:
        i = int(node["i"])
        j = int(node["j"])

        if np.isfinite(fields["r_m"][j, i]):
            raise ValueError(f"Duplicate node ({i}, {j})")

        for key in fields:
            fields[key][j, i] = node[key]

    if any(not np.all(np.isfinite(value)) for value in fields.values()):
        raise ValueError("Non-finite or missing result values")

    return fields


def draw_grid(ax, radius, height, title):
    radius_mm = radius * 1000.0
    height_mm = height * 1000.0

    for j in range(radius.shape[0]):
        ax.plot(radius_mm[j, :], height_mm[j, :], "-", linewidth=0.7)

    for i in range(radius.shape[1]):
        ax.plot(radius_mm[:, i], height_mm[:, i], "-", linewidth=0.7)

    ax.set_title(title)
    ax.set_xlabel("r (mm)")
    ax.set_ylabel("z (mm)")
    ax.grid(alpha=0.15)


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument(
        "csv",
        nargs="?",
        type=Path,
        default=Path("results.csv")
    )

    parser.add_argument(
        "--scale",
        type=float,
        default=50.0,
        help="Displacement amplification for the deformed grid"
    )

    args = parser.parse_args()

    fields = load_grid(args.csv)

    r = fields["r_m"]
    z = fields["z_m"]
    v = fields["v_m"]
    w = fields["w_m"]

    fig, axs = plt.subplots(
        2, 2,
        figsize=(12, 9),
        constrained_layout=True
    )

    draw_grid(axs[0, 0], r, z, "Original grid")

    draw_grid(
        axs[0, 1],
        r + args.scale * v,
        z + args.scale * w,
        f"Deformed grid (displacements x{args.scale:g})"
    )

    stress_MPa = fields["von_mises_Pa"] * 1.0e-6

    im1 = axs[1, 0].pcolormesh(
        r * 1000.0,
        z * 1000.0,
        stress_MPa,
        shading="auto"
    )

    axs[1, 0].set_title("Von Mises stress")
    fig.colorbar(im1, ax=axs[1, 0], label="MPa")

    im2 = axs[1, 1].pcolormesh(
        r * 1000.0,
        z * 1000.0,
        fields["eps_rr"],
        shading="auto"
    )

    axs[1, 1].set_title("Radial strain")
    fig.colorbar(im2, ax=axs[1, 1], label="dimensionless")

    for ax in axs[1, :]:
        ax.set_xlabel("r (mm)")
        ax.set_ylabel("z (mm)")

    output = args.csv.resolve().with_name(
        args.csv.stem + "_plot.png"
    )

    fig.savefig(output, dpi=180)

    print(f"Saved {output}")
    plt.show()


if __name__ == "__main__":
    main()
