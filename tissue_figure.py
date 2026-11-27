"""Reproduce the report's two-by-two layout of the M4 computed results."""

import matplotlib.pyplot as plt
import numpy as np

from emlab import conduction, plotting
from emlab.geometry import AblationSettings
from pathlib import Path


def render():
    depths = np.linspace(0.0, 4.0e-3, 17)
    sweeps = [conduction.solve(AblationSettings(depth=depth)) for depth in depths]
    center = sweeps[len(sweeps) // 2]
    grid = center["grid"]
    density = conduction.power_density(center["v"], center["sigma"], grid)
    nr = int(0.008 / grid["h"])
    nz = grid["nz"] // 2
    r = grid["r"][:nr] * 1e3
    z = grid["z"][nz - nr:nz + nr] * 1e3
    half = density[:nr, nz - nr:nz + nr]
    profile = np.concatenate([half[::-1], half]).T

    fig, axes = plt.subplots(2, 2, figsize=(11.0, 5.6), layout="constrained")
    ax = axes[0, 0]
    image = ax.pcolormesh(np.concatenate([-r[::-1], r]), z,
                          np.log10(np.maximum(profile, 1e2)),
                          cmap="Blues", shading="auto")
    ax.axhline(0, color=plotting.ORANGE, lw=1.2)
    ax.set_aspect("equal")
    fig.colorbar(image, ax=ax, label="log$_{10}$ power density (W/m³)")
    plotting.style(ax, "radial coordinate (mm)", "z (mm)", "(a) Hemisphere contact")

    for ax, key, scale, ylabel, title, color in (
        (axes[0, 1], "impedance", 1, "impedance (Ω)", "(b) Electrode impedance", plotting.BLUE),
        (axes[1, 0], "fraction_myocardium", 100, "myocardial share (%)", "(c) Power split", plotting.ORANGE),
        (axes[1, 1], "lesion_volume", 1e9, "lesion proxy (mm³)", "(d) Thresholded tissue volume", plotting.GREEN),
    ):
        ax.plot(depths * 1e3, [scale * result[key] for result in sweeps], color=color, lw=2.0)
        plotting.style(ax, "contact depth (mm)", ylabel, title)
    fig.savefig(Path(__file__).parent / "figures" / "m4_tissue_report.png",
                dpi=180, bbox_inches="tight", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render()
