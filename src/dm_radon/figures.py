"""Journal-style figures for the studies in :mod:`dm_radon.studies`.

Conventions: Computer Modern typography (see :data:`dm_radon.plotting.STYLE`),
two-column width of 7 in, panel letters instead of titles, and Okabe-Ito
colour-blind-safe colours. Narrative belongs in the captions (docs/results.md).
"""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib import patheffects
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, LogLocator, NullFormatter
import numpy as np

from .plotting import STYLE, _display_latitude_cells, _save
from .sky import lb_from_directions

FORMATS = ("pdf", "png")
WIDTH = 7.0                                   # two-column width, inches
BLACK, VERMILION, BLUE, ORANGE, GREEN = "#000000", "#D55E00", "#0072B2", "#E69F00", "#009E73"
GREY = "0.45"
KMS = r"\mathrm{km\,s^{-1}}"
N3 = r"$N_{3\sigma}$"


def _panel(ax, letter, x=0.035, y=0.95, **kwargs):
    ax.text(x, y, f"({letter})", transform=ax.transAxes, ha="left", va="top", fontsize=9, **kwargs)


def _log_ticks(axis):
    axis.set_major_locator(LogLocator(base=10, numticks=12))
    axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=12))
    axis.set_minor_formatter(NullFormatter())


def _legend_handles(first, second):
    """Colour encodes the first property, line style the second."""
    return ([Line2D([], [], color=color, label=label) for color, label in first]
            + [Line2D([], [], color=GREY, ls=style, label=label) for style, label in second])


def _mollweide(fig, rect, grid, values, cmap, norm, orientation=False):
    ax = fig.add_axes(rect, projection="mollweide")
    latitude, shown = _display_latitude_cells(grid["latitude_edges_rad"], values)
    artist = ax.pcolormesh(-grid["longitude_edges_rad"], latitude, shown, shading="flat",
                           cmap=cmap, norm=norm, rasterized=True)
    ax.set_xticks(np.deg2rad(np.arange(-150, 181, 30)))
    ax.set_yticks(np.deg2rad([-60, -30, 0, 30, 60]))
    ax.set_xticklabels([])
    ax.set_yticklabels([])
    ax.grid(color="white", linewidth=0.3, alpha=0.55)
    ax.tick_params(length=0)
    if orientation:                     # Galactic longitude increases to the left
        for x, text in ((-120, r"$120^\circ$"), (0, r"$l = 0^\circ$"), (120, r"$240^\circ$")):
            ax.text(np.deg2rad(x), np.deg2rad(-8), text, ha="center", va="top", fontsize=6,
                    color="white", path_effects=[patheffects.withStroke(linewidth=1.4,
                                                                        foreground="black")])
    return ax, artist


def _mark(ax, direction, color="white", edge="black"):
    l, b = lb_from_directions(direction / np.linalg.norm(direction))
    l = np.where(l > np.pi, l - 2 * np.pi, l)
    ax.plot(-l, b, marker="+", color=color, markersize=6.5, mew=1.2,
            path_effects=[patheffects.withStroke(linewidth=2.2, foreground=edge)])


def plot_flow_maps(maps, output):
    """Figure 1: SHM versus counter-rotating flow, and their ratio, on the recoil sky."""
    grid, energies = maps["grid"], maps["energies_kev"]
    velocity = np.asarray(maps["lab_velocity_km_s"])
    shape = grid["longitude_rad"].shape
    rows = [(rf"$E_R = {e:g}\,\mathrm{{keV}}$", maps["shm"]["rates"][i], maps["flow"]["rates"][i])
            for i, e in enumerate(energies)]
    rows.append((r"$E_R \in [0.25, 10]\,\mathrm{keV}$", maps["shm"]["integrated"],
                 maps["flow"]["integrated"]))
    left, gap, panel_w = 0.42, 0.10, 2.10
    panel_h, row_h, top, bottom = panel_w / 2, 1.18, 0.30, 0.78
    height = top + row_h * len(rows) + bottom
    lefts = [left + i * (panel_w + gap) for i in range(3)]
    with plt.rc_context(STYLE):
        fig = plt.figure(figsize=(WIDTH, height))
        headers = ("SHM", rf"SHM $+$ flow, $u_\phi = 75\,{KMS}$", "Flow / SHM")
        for x0, header in zip(lefts, headers, strict=True):
            fig.text((x0 + panel_w / 2) / WIDTH, 1 - 0.08 / height, header, ha="center", va="top")
        rate_norm = Normalize(0.0, 1.0)
        ratios = [np.log2(flow / shm) for _, shm, flow in rows]
        low = min(-2.0, float(np.floor(4 * min(r.min() for r in ratios)) / 4))
        high = max(np.log2(1.2), float(np.ceil(4 * max(r.max() for r in ratios)) / 4))
        ratio_norm = TwoSlopeNorm(vmin=low, vcenter=0.0, vmax=high)
        for row, (label, shm, flow) in enumerate(rows):
            y0 = height - top - (row + 1) * row_h + (row_h - panel_h) / 2
            fig.text(0.16 / WIDTH, (y0 + panel_h / 2) / height, label, rotation=90,
                     ha="center", va="center")
            scale = shm.max()
            ratio = np.log2(flow / shm)
            panels = ((shm / scale, "cividis", rate_norm), (flow / scale, "cividis", rate_norm),
                      (ratio, "RdBu_r", ratio_norm))
            for col, (values, cmap, norm) in enumerate(panels):
                ax, artist = _mollweide(fig, [lefts[col] / WIDTH, y0 / height, panel_w / WIDTH,
                                              panel_h / height], grid, values.reshape(shape),
                                        cmap, norm, orientation=(row, col) == (0, 0))
                _mark(ax, -velocity, *(("black", "white") if col == 2 else ()))
                fig.text((lefts[col] + 0.02) / WIDTH, (y0 + panel_h - 0.02) / height,
                         f"({chr(97 + 3 * row + col)})", ha="left", va="top", fontsize=8)
                if col < 2:
                    rate_artist = artist
                else:
                    ratio_artist = artist
        bar = fig.add_axes([(lefts[0] + 0.30) / WIDTH, 0.40 / height,
                            (lefts[1] + panel_w - lefts[0] - 0.60) / WIDTH, 0.07 / height])
        colorbar = fig.colorbar(rate_artist, cax=bar, orientation="horizontal")
        colorbar.set_label("Recoil rate per solid angle, normalized to the SHM maximum of each row")
        colorbar.ax.tick_params(direction="out", length=2.5, top=False)
        bar = fig.add_axes([(lefts[2] + 0.25) / WIDTH, 0.40 / height, (panel_w - 0.50) / WIDTH,
                            0.07 / height])
        labels = {0.25: r"$1/4$", 0.5: r"$1/2$", 1.0: r"$1$", 1.2: r"$1.2$", 2.0: r"$2$",
                  4.0: r"$4$"}
        shown = [r for r in labels if low - 1e-9 <= np.log2(r) <= high + 1e-9]
        colorbar = fig.colorbar(ratio_artist, cax=bar, orientation="horizontal",
                                ticks=np.log2(shown))
        colorbar.ax.set_xticklabels([labels[r] for r in shown])
        colorbar.set_label(r"$R_\mathrm{flow}/R_\mathrm{SHM}$")
        colorbar.ax.tick_params(direction="out", length=2.5, top=False)
        _save(fig, Path(output) / "lmc_flow_maps", FORMATS)


def plot_isotropy(results, output):
    """Figure 2: events to reject isotropy versus bulk flow and particle mass."""
    scan, masses = results["flow_scan"], results["mass_scan"]
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.9), layout="constrained")
        ax = axes[0]
        u = np.asarray(scan["u_phi_km_s"])
        for readout, color, label in (("signed", BLACK, "Signed"), ("axial", VERMILION, "Axial")):
            ax.plot(u, scan["asimov_3sigma"][readout], color=color, label=label)
            points = np.asarray([p for p in scan["mc_3sigma"][readout] if p[1] is not None], float)
            if points.size:
                ax.plot(points[:, 0], points[:, 1], "o", color=color, mfc="white", mew=0.9)
        ax.plot([], [], "o", color=GREY, mfc="white", mew=0.9, label="Monte Carlo")
        for value, text in ((0.0, "SHM"), (75.0, "LMC-like")):
            ax.axvline(value, ymax=0.57, color=GREY, lw=0.6, ls=":")
            ax.text(value, 0.605, text, fontsize=7.5, color=GREY, va="center", ha="center",
                    transform=ax.get_xaxis_transform())
        ax.set_yscale("log")
        _log_ticks(ax.yaxis)
        ax.set_ylim(6, 1.5e5)
        ax.set_xlim(u.min() - 10, u.max() + 10)
        ax.tick_params(which="both", top=False)
        ax.set_xlabel(rf"Mean azimuthal velocity $u_\phi\ [{KMS}]$")
        ax.set_ylabel(N3)
        vx, vy, vz = scan["lab_velocity_km_s"]
        transverse = vx**2 + vz**2

        def to_speed(x):
            return np.sqrt(transverse + (vy + np.asarray(x, float)) ** 2)

        def to_flow(w):
            return np.sqrt(np.maximum(np.asarray(w, float) ** 2 - transverse, 0.0)) - vy

        top = ax.secondary_xaxis("top", functions=(to_speed, to_flow))
        speeds = to_speed(u)
        top.set_xticks(np.arange(50 * np.ceil(speeds.min() / 50), speeds.max() + 1, 50))
        top.xaxis.set_minor_locator(FixedLocator(np.arange(25 * np.ceil(speeds.min() / 25),
                                                           speeds.max() + 1, 25)))
        top.set_xlabel(rf"$|\mathbf{{V}}_\mathrm{{lab}}-\mathbf{{u}}_\mathrm{{b}}|\ [{KMS}]$")
        top.tick_params(which="both", direction="in")
        _panel(ax, "a", y=0.97)
        ax.legend(loc="upper right")
        ax = axes[1]
        bins = masses.get("energy_bins", 4)
        binned = f"axial_{bins}_energy_bins"
        for key, color, style in (("shm_signed", BLACK, "-"), ("flow_signed", BLACK, "--"),
                                  ("shm_axial", VERMILION, "-"), ("flow_axial", VERMILION, "--"),
                                  (f"shm_{binned}", BLUE, "-"), (f"flow_{binned}", BLUE, "--")):
            if key not in masses["asimov_3sigma"]:
                continue
            curve = np.asarray(masses["asimov_3sigma"][key], float)
            ax.plot(curve[:, 0], curve[:, 1], color=color, ls=style)
            points = np.asarray([p for p in masses["mc_3sigma"].get(key, []) if p[1] is not None],
                                float)
            if points.size:
                ax.plot(points[:, 0], points[:, 1], "o", color=color, mfc="white", mew=0.9)
        ax.legend(handles=_legend_handles(
            ((BLACK, "Signed"), (VERMILION, "Axial"), (BLUE, rf"Axial, {bins} $E_R$ bins")),
            (("-", "SHM"), ("--", r"SHM $+$ flow"))), loc="upper right", ncol=2)
        ax.set_xscale("log")
        ax.set_yscale("log")
        _log_ticks(ax.yaxis)
        ax.set_ylim(5, 1e6)
        ax.set_xlim(4.5, 1100)
        ax.set_xlabel(r"Dark-matter mass $m_\chi\ [\mathrm{GeV}]$")
        ax.set_ylabel(N3)
        _panel(ax, "b")
        _save(fig, Path(output) / "isotropy_events", FORMATS)


def plot_readout(results, output):
    """Figure 3: head--tail efficiency and angular resolution requirements."""
    efficiency = np.asarray(results["head_tail_efficiency"])
    asimov = results["asimov_3sigma"]
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.8), layout="constrained")
        ax = axes[0]
        for resolution, color in (("0", BLACK), ("30", VERMILION)):
            for halo, style in (("shm", "-"), ("flow", "--")):
                ax.plot(efficiency, asimov[halo][resolution], color=color, ls=style)
                points = np.asarray([[e, n] for e, r, n in results["mc_3sigma"][halo]
                                     if f"{r:g}" == resolution and n is not None], float)
                if points.size:
                    ax.plot(points[:, 0], points[:, 1], "o", color=color, mfc="white", mew=0.9)
        ax.legend(handles=_legend_handles(((BLACK, r"$\sigma_\theta = 0^\circ$"),
                                           (VERMILION, r"$\sigma_\theta = 30^\circ$")),
                                          (("-", "SHM"), ("--", r"SHM $+$ flow"))),
                  loc="upper right", ncol=2)
        ax.set_yscale("log")
        _log_ticks(ax.yaxis)
        ax.set_ylim(10, 2e4)
        ax.set_xlim(0.48, 1.02)
        ax.set_xlabel(r"Head-tail efficiency $\epsilon_\mathrm{HT}$")
        ax.set_ylabel(N3)
        _panel(ax, "a", x=0.04)
        ax = axes[1]
        colors = (BLACK, BLUE, GREEN, VERMILION, ORANGE)
        for index, resolution in enumerate(results["angular_resolution_deg"]):
            color = colors[index % len(colors)]
            key = f"{resolution:g}"
            gain = np.asarray(asimov["shm"][key]) / np.asarray(asimov["flow"][key])
            ax.plot(efficiency, gain, color=color, label=rf"$\sigma_\theta = {resolution:g}^\circ$")
        ax.axhline(1.0, color=GREY, lw=0.6, ls=":")
        ax.set_xlim(0.48, 1.02)
        ax.set_ylim(0.8, 3.6)
        ax.set_xlabel(r"Head-tail efficiency $\epsilon_\mathrm{HT}$")
        ax.set_ylabel(r"Asimov ratio $N_{3\sigma}^\mathrm{SHM}/N_{3\sigma}^\mathrm{flow}$")
        ax.legend(loc="upper right")
        _panel(ax, "b", x=0.04)
        _save(fig, Path(output) / "readout_requirements", FORMATS)


def plot_annual(results, output, benchmark_date):
    """Figure 4: seasonal isotropy cost and the head--tail mirror ambiguity."""
    times = np.array(results["times_utc"], dtype="datetime64[s]")
    start = times[0].astype("datetime64[Y]")
    days = (times - start) / np.timedelta64(1, "D")
    day0 = (np.datetime64(benchmark_date) - start) / np.timedelta64(1, "D")
    seasonal, mirror = results["seasonal"], results["mirror"]
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 2.9), layout="constrained")
        ax = axes[0]
        for halo, style in (("shm", "-"), ("flow", "--")):
            for readout, color in (("signed", BLACK), ("axial", VERMILION)):
                ax.plot(days, seasonal[halo][f"{readout}_asimov_3sigma"], color=color, ls=style)
                ax.axhline(seasonal[halo][f"year_{readout}_asimov_3sigma"], color=color, ls=style,
                           lw=0.5, alpha=0.55)
        for low, high in ((0.0, 0.215), (0.415, 1.0)):      # skip the legend band
            ax.axvline(day0, ymin=low, ymax=high, color=GREY, lw=0.6, ls=":")
        ax.set_yscale("log")
        ax.set_ylim(12, 1500)
        ax.yaxis.set_major_locator(FixedLocator([20, 50, 100, 200, 500, 1000]))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"${v:g}$"))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10) * 0.1, numticks=12))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.set_xlim(0, 365)
        ax.set_xticks(np.arange(0, 366, 50))
        ax.set_xlabel("Days since 1 January 2026")
        ax.set_ylabel(N3)
        ax.legend(handles=_legend_handles(((BLACK, "Signed"), (VERMILION, "Axial")),
                                          (("-", "SHM"), ("--", r"SHM $+$ flow"))),
                  loc="center", ncol=2, bbox_to_anchor=(0.5, 0.315))
        _panel(ax, "a")
        ax = axes[1]
        events = np.geomspace(1, 1e5, 200)
        channels = (("signed_one_day", BLACK, None, "Signed, single day"),
                    ("axial_year_time_energy_resolved", VERMILION, "s",
                     r"Axial $+$ time $+$ energy"),
                    ("axial_year_time_resolved", ORANGE, "^", r"Axial $+$ time"),
                    ("energy_only_year_time_resolved", BLUE, "o", r"Energy $+$ time, no direction"))
        for index, (key, color, marker, label) in enumerate(channels):
            for shift, (halo, style) in enumerate((("shm", "-"), ("flow", "--"))):
                divergence = mirror[halo][key]["kl_per_event"]
                ax.plot(events, np.sqrt(2.0 * events * divergence), color=color, ls=style,
                        marker=marker, markevery=(6 * index + 3 * shift, 36), markersize=3.2,
                        mfc="white", mew=0.8, label=label if halo == "shm" else None)
        ax.axhline(3.0, color=GREY, lw=0.6, ls=":")
        ax.text(1.3, 3.4, r"$3\sigma$", color=GREY, fontsize=7.5, va="bottom")
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(1, 1e5)
        ax.set_ylim(0.012, 300)
        _log_ticks(ax.xaxis)
        _log_ticks(ax.yaxis)
        ax.set_xlabel(r"Number of signal events $N$")
        ax.set_ylabel(r"$Z_\mathrm{A} = \sqrt{2N D_\mathrm{KL}}$, halo vs. mirror")
        ax.legend(loc="lower right", fontsize=7)
        _panel(ax, "b")
        _save(fig, Path(output) / "annual_head_tail", FORMATS)


def plot_validation(results, output):
    """Figure 5: physics validation of transforms, rates, lab frame and statistics."""
    with plt.rc_context(STYLE):
        fig, axes = plt.subplots(2, 2, figsize=(WIDTH, 5.0), layout="constrained")
        ax = axes[0, 0]
        radon = results["radon"]
        directions = (("along", BLACK, r"$\hat{\mathbf{q}}=-\hat{\mathbf{V}}_\mathrm{lab}$"),
                      ("across", VERMILION, r"$\hat{\mathbf{q}}\perp\mathbf{V}_\mathrm{lab}$"))
        for key, color, label in directions:
            ax.plot(radon["vmin"], 1e3 * np.asarray(radon[f"analytic_{key}"]), color=color,
                    label=label)
            ax.plot(radon["vmin"][::6], 1e3 * np.asarray(radon[f"particles_{key}"])[::6], "o",
                    color=color, mfc="white", mew=0.9)
        ax.plot([], [], "o", color=GREY, mfc="white", mew=0.9, label="Particle estimate")
        ax.set_xlim(0, 700)
        ax.set_ylim(0, 3.2)
        ax.set_xlabel(rf"$v_\mathrm{{min}}\ [{KMS}]$")
        ax.set_ylabel(r"$\hat{f}\ [10^{-3}\,\mathrm{s\,km^{-1}}]$")
        ax.legend(loc="upper right")
        _panel(ax, "a")
        ax = axes[0, 1]
        spectrum = results["spectrum"]
        colors = {"He": BLUE, "C": BLACK, "F": VERMILION}
        for symbol, closed in spectrum["closed_form"].items():
            color = colors.get(symbol, GREY)
            ax.plot(spectrum["energies_kev"], closed, color=color, label=symbol)
            ax.plot(spectrum["energies_kev"][::5],
                    np.asarray(spectrum["sphere_integral"][symbol])[::5], "o", color=color,
                    mfc="white", mew=0.9)
        ax.plot([], [], "o", color=GREY, mfc="white", mew=0.9, label="Sky integral of map")
        ax.set_xscale("log")
        ax.set_yscale("log")
        _log_ticks(ax.yaxis)
        ax.set_ylim(1e-7, 3e-3)
        ax.set_xlabel(r"$E_R\ [\mathrm{keV}]$")
        ax.set_ylabel(r"$\mathrm{d}R/\mathrm{d}E_R\ [\mathrm{t^{-1}\,yr^{-1}\,keV^{-1}}]$")
        ax.legend(loc="center", ncol=2, bbox_to_anchor=(0.5, 0.335))
        _panel(ax, "b")
        ax = axes[1, 0]
        lab = results["lab"]
        days = np.asarray(lab["day_of_year"]) + 0.5        # samples are taken at noon
        velocity = np.asarray(lab["velocity_km_s"])
        change = velocity - velocity.mean(axis=0)
        for index, (name, color) in enumerate((("x", BLUE), ("y", BLACK), ("z", VERMILION))):
            ax.plot(days, change[:, index], color=color, label=rf"$\Delta V_{name}$")
        speed = np.linalg.norm(velocity, axis=1)
        ax.plot(days, speed - speed.mean(), color=BLACK, ls="--",
                label=r"$\Delta|\mathbf{V}_\mathrm{lab}|$")
        ax.axvline(lab["max_speed_day"], ymax=0.84, color=GREY, lw=0.6, ls=":")
        ax.set_xlim(0, 365)
        ax.set_xticks(np.arange(0, 366, 50))
        ax.set_ylim(-42, 52)
        ax.set_xlabel("Days since 1 January 2026")
        ax.set_ylabel(rf"$\Delta V\ [{KMS}]$")
        ax.legend(loc="upper right", ncol=4, columnspacing=1.0, handlelength=1.6)
        _panel(ax, "c")
        ax = axes[1, 1]
        stats = results["statistics"]
        for name, color in (("shm", BLACK), ("flow", VERMILION)):
            n = np.asarray(stats[name]["events"])
            ax.plot(n, stats[name]["asimov"], color=color,
                    label="SHM" if name == "shm" else r"SHM $+$ flow")
            ax.errorbar(n, stats[name]["median"],
                        yerr=[np.asarray(stats[name]["median"]) - stats[name]["p16"],
                              np.asarray(stats[name]["p84"]) - stats[name]["median"]],
                        fmt="o", color=color, mfc="white", mew=0.9, lw=0.7, capsize=1.5)
        ax.errorbar([], [], yerr=[], fmt="o", color=GREY, mfc="white", mew=0.9, lw=0.7,
                    capsize=1.5, label="Monte Carlo")
        for level in (3, 5):
            ax.axhline(level, color=GREY, lw=0.6, ls=":")
        ax.set_xlim(0, 80)
        ax.set_ylim(0, 7.5)
        ax.set_xlabel(r"Number of signal events $N$")
        ax.set_ylabel(r"$Z = \sqrt{\mathrm{TS}}$")
        ax.legend(loc="lower right")
        _panel(ax, "d")
        _save(fig, Path(output) / "physics_validation", FORMATS)
