"""Compact paper figures: Galactic Mollweide maps and numerical validation."""

import logging
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.ticker import NullFormatter
import numpy as np


#: Journal style: Computer Modern text and mathematics (LaTeX look without a TeX
#: installation), inward ticks on all sides, colour-blind-safe Okabe-Ito colours.
STYLE = {
    "font.family": "serif", "font.serif": ["cmr10", "DejaVu Serif"],
    "mathtext.fontset": "cm", "axes.formatter.use_mathtext": True, "axes.unicode_minus": False,
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5,
    "axes.linewidth": 0.6, "lines.linewidth": 1.1, "lines.markersize": 3.5,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.minor.size": 1.8,
    "ytick.minor.size": 1.8, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.minor.width": 0.5, "ytick.minor.width": 0.5,
    "legend.frameon": False, "legend.handlelength": 2.2, "legend.borderaxespad": 0.6,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.dpi": 300, "savefig.facecolor": "white",
}


def _save(fig, path, formats=("pdf", "svg", "png")):
    path = Path(path)
    # The bundled Computer Modern fonts carry 1970 timestamps; fontTools warns on embedding.
    logging.getLogger("fontTools").setLevel(logging.ERROR)
    try:
        # A caller's savefig.bbox='tight' must not change the physical canvas.
        with plt.rc_context({"savefig.bbox": None, "svg.hashsalt": "dm-radon"}):
            for suffix in formats:
                # No timestamps, so regenerated files are byte-identical when nothing changed.
                metadata = {"pdf": {"Creator": "dm-radon", "CreationDate": None},
                            "svg": {"Date": None}}.get(suffix)
                target = path.with_suffix(f".{suffix}")
                fig.savefig(target, bbox_inches=None, metadata=metadata)
                if suffix == "svg":
                    # Canonical text bytes keep provenance hashes valid after
                    # Git's line-ending normalization on Windows.
                    lines = target.read_text(encoding="utf-8").splitlines()
                    text = "\n".join(line.rstrip() for line in lines)
                    target.write_text(text + "\n", encoding="utf-8", newline="\n")
    finally:
        plt.close(fig)


def _display_latitude_cells(latitude_edges, values):
    """Subdivide only display geometry, keeping every original cell constant.

    Straight chords between coarse projected latitude edges leave visible gaps
    at the curved Mollweide boundary. One-degree edge segments approximate that
    boundary without interpolating measurements or changing their solid angles.
    """
    counts = np.maximum(1, np.ceil(np.diff(latitude_edges) / np.deg2rad(1.)).astype(int))
    edges = np.concatenate([
        np.linspace(start, stop, count + 1)[:-1]
        for start, stop, count in zip(latitude_edges[:-1], latitude_edges[1:], counts, strict=True)
    ] + [np.asarray(latitude_edges[-1:])])
    return edges, np.repeat(values, counts, axis=0)


def plot_maps(grid, energies, estimates, output, reference=None, kind="synthetic"):
    """Plot identical absolute scaling at every energy; residuals use peak scaling.

    The stored longitude decreases along image columns so plotting x=-l gives
    Galactic longitude increasing to the left. Arrays are never flipped ad hoc.
    """
    with plt.rc_context(STYLE):
        rows = len(energies)
        cols = 2 if reference is not None else 1
        width, height = (7.2 if cols == 2 else 3.6), rows * 1.8 + 1.4
        fig = plt.figure(figsize=(width, height))
        # Inches, rather than axes-relative header positions, keep the same
        # clearances for one through six energy rows. Mollweide panels have a
        # fixed 2:1 aspect; the single-column panels are slightly narrower.
        left, right, gap = 0.65, 0.15, 0.60
        panel_width = (width - left - right - (cols - 1) * gap) / cols
        marker = f"{kind.capitalize()} velocities"
        marker += ", Gaussian kernel, recoil directions"
        fig.text(0.5, 1 - 0.10 / height, marker, ha="center", va="top",
                 fontsize=8, color="0.3")
        for col in range(cols):
            center = left + col * (panel_width + gap) + panel_width / 2
            heading = "Particle estimate" if col == 0 else "Residual from smoothed model"
            fig.text(center / width, 1 - 0.40 / height, heading,
                     ha="center", va="top", fontsize=9)
        # A zero map still needs a nonnegative, nondegenerate color scale.
        maximum = float(np.max(estimates)) * 1e3
        norm = Normalize(0., maximum if maximum > 0 else 1.)
        residuals = None
        if reference is not None:
            peak = np.max(reference, axis=(1, 2))
            residuals = 100 * (estimates - reference) / peak[:, None, None]
            limit = max(float(np.max(np.abs(residuals))), 0.1)
            residual_norm = TwoSlopeNorm(vmin=-limit, vcenter=0., vmax=limit)
        for row, energy in enumerate(energies):
            for col in range(cols):
                x = left + col * (panel_width + gap)
                bottom = height - 0.80 - row * 1.8 - 1.45
                ax = fig.add_axes([x / width, bottom / height,
                                   panel_width / width, 1.45 / height],
                                  projection="mollweide")
                values = estimates[row] * 1e3 if col == 0 else residuals[row]
                display_latitude, display_values = _display_latitude_cells(
                    grid["latitude_edges_rad"], values
                )
                artist = ax.pcolormesh(
                    -grid["longitude_edges_rad"], display_latitude, display_values,
                    shading="flat", cmap="cividis" if col == 0 else "RdBu_r",
                    norm=norm if col == 0 else residual_norm, rasterized=True,
                )
                # Graticule every 60 deg in l and 30 deg in b; longitude labels would sit on
                # the data, so the orientation is stated in the axis label and caption.
                ax.set_xticks(np.deg2rad([-120, -60, 0, 60, 120]))
                ax.set_xticklabels([])
                ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
                ax.set_yticklabels([r"$-60^\circ$", r"$-30^\circ$", r"$0^\circ$", r"$30^\circ$",
                                    r"$60^\circ$"] if col == 0 else [])
                ax.tick_params(length=0)
                ax.grid(color="0.5", linewidth=0.4, alpha=0.45)
                if col == 0:
                    ax.set_ylabel(r"Galactic latitude $b$", labelpad=16)
                ax.set_title(f"({chr(97 + row * cols + col)})  "
                             + rf"$E_R = {energy:g}\,\mathrm{{keV}}$", pad=7)
                if row == rows - 1:
                    ax.set_xlabel(r"Galactic longitude $l$ ($0^\circ$ at centre, increasing left)",
                                  labelpad=5)
                if row == rows - 1:
                    color_ax = fig.add_axes([x / width, 0.48 / height,
                                            panel_width / width, 0.12 / height])
                    bar = fig.colorbar(artist, cax=color_ax, orientation="horizontal")
                    bar.outline.set_linewidth(0.5)
                    bar.set_label(
                        r"$\widehat f_{N,h}\ [10^{-3}\,(\mathrm{km\,s^{-1}})^{-1}]$" if col == 0
                        else r"$100\,(\widehat f_{N,h}-\widehat f_h)/\max_\Omega\widehat f_h\ [\%]$"
                    )
        _save(fig, Path(output) / "sky_maps")


def plot_validation(offsets, particle, smooth, exact, convergence, output):
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
        ax = axes[0]
        ax.plot(offsets, exact * 1e3, color="0.6", ls=":", label="Analytical")
        ax.plot(offsets, smooth * 1e3, color="black", label="Analytical, smoothed")
        ax.plot(offsets, particle * 1e3, color="#D55E00", ls="--", label="Particles")
        ax.set(xlabel=r"Signed plane offset $w\ [\mathrm{km\,s^{-1}}]$",
               ylabel=r"$\widehat f\ [10^{-3}\,(\mathrm{km\,s^{-1}})^{-1}]$")
        ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.87))
        ax.set_ylim(bottom=0)
        ax.text(0.035, 0.95, "(a)", transform=ax.transAxes, ha="left", va="top")
        ax = axes[1]
        ax.loglog(convergence[:, 0], convergence[:, 1] * 100,
                  "o-", color="black", markersize=3.5)
        ax.set(xlabel="Histogram bins per velocity axis",
               ylabel=r"RMS difference / particle peak [$\%$]")
        ax.set_xticks(convergence[:, 0], [f"{v:g}" for v in convergence[:, 0]])
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_yticks([0.1, 0.3, 1, 3, 10], ["0.1", "0.3", "1", "3", "10"])
        ax.text(0.965, 0.95, "(b)", transform=ax.transAxes, ha="right", va="top")
        _save(fig, Path(output) / "validation")
