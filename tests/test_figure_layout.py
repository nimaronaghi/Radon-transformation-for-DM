"""Print-layout contracts, independent of pixel snapshots or scientific sampling."""

from pathlib import Path
import re
import xml.etree.ElementTree as ET

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.backends.backend_agg import FigureCanvasAgg
import numpy as np
from PIL import Image
import pytest

from dm_radon.pipeline import sky_grid
from dm_radon import plotting


def map_inputs(rows):
    grid = sky_grid(24, 12)
    energies = np.arange(1, rows + 1) * 5.
    shape = 2 + np.cos(grid["latitude_rad"]) * np.cos(grid["longitude_rad"])
    estimates = np.arange(1, rows + 1)[:, None, None] * shape[None] * 1e-3
    reference = estimates * .97 + 1e-5
    return grid, energies, estimates, reference


def assert_text_clear(fig):
    """Reject visible text outside the page or overlapping another text item."""
    canvas = FigureCanvasAgg(fig)
    canvas.draw()
    renderer = canvas.get_renderer()
    texts = list(fig.texts)
    for ax in fig.axes:
        texts.extend([ax.title, *ax.texts])
        legend = ax.get_legend()
        if legend is not None:
            texts.extend(legend.get_texts())
        for axis in (ax.xaxis, ax.yaxis):
            texts.extend([axis.label, axis.get_offset_text()])
            low, high = sorted(axis.get_view_interval())
            for tick in [*axis.get_major_ticks(), *axis.get_minor_ticks()]:
                # Matplotlib retains Text instances for ticks outside the
                # current view; those are not drawn and must not be tested.
                if low <= tick.get_loc() <= high:
                    texts.extend([tick.label1, tick.label2])
    texts = [item for item in texts if item.get_visible() and item.get_text().strip()]
    bounds = [(item.get_text(), item.get_window_extent(renderer)) for item in texts]
    for label, box in bounds:
        assert box.x0 >= -0.5 and box.y0 >= -0.5, label
        assert box.x1 <= fig.bbox.x1 + 0.5 and box.y1 <= fig.bbox.y1 + 0.5, label
    for index, (label, box) in enumerate(bounds):
        for other_label, other_box in bounds[index + 1:]:
            overlap_width = min(box.x1, other_box.x1) - max(box.x0, other_box.x0)
            overlap_height = min(box.y1, other_box.y1) - max(box.y0, other_box.y0)
            assert overlap_width <= .5 or overlap_height <= .5, (label, other_label)


@pytest.mark.parametrize("rows", range(1, 7))
@pytest.mark.parametrize("with_reference", [False, True])
def test_supported_energy_layouts_have_clear_text(rows, with_reference, monkeypatch, tmp_path):
    grid, energies, estimates, reference = map_inputs(rows)
    original = estimates.copy()
    estimates.setflags(write=False)
    reference.setflags(write=False)

    def inspect(fig, path):
        try:
            assert_text_clear(fig)
            # Provenance precedes column labels, regardless of row count.
            renderer = fig.canvas.get_renderer()
            marker = fig.texts[0].get_window_extent(renderer)
            headings = [text.get_window_extent(renderer) for text in fig.texts[1:]]
            assert all(marker.y0 > heading.y1 for heading in headings)
            # Headers must remain in a compact physical band even on a tall
            # page, rather than drifting with an axes-relative position.
            heading_from_top_inches = (fig.bbox.y1 - headings[0].y1) / fig.dpi
            assert .25 < heading_from_top_inches < .6
        finally:
            plt.close(fig)

    monkeypatch.setattr(plotting, "_save", inspect)
    plotting.plot_maps(grid, energies, estimates, tmp_path,
                       reference if with_reference else None,
                       kind="observational" if not with_reference else "synthetic")
    np.testing.assert_array_equal(estimates, original)


def test_display_edge_refinement_preserves_cells_and_area():
    grid, _, estimates, _ = map_inputs(1)
    original_edges = grid["latitude_edges_rad"].copy()
    original_values = estimates[0].copy()
    edges, values = plotting._display_latitude_cells(original_edges, original_values)
    midpoints = (edges[:-1] + edges[1:]) / 2
    original_rows = np.searchsorted(original_edges, midpoints) - 1
    np.testing.assert_array_equal(values, original_values[original_rows])
    np.testing.assert_array_equal(original_values, estimates[0])
    np.testing.assert_array_equal(original_edges, grid["latitude_edges_rad"])
    # Solid-angle integration of each longitude column is exactly preserved.
    np.testing.assert_allclose(
        np.diff(np.sin(edges)) @ values,
        np.diff(np.sin(original_edges)) @ original_values,
        rtol=2e-15, atol=0,
    )
    assert edges[0] == -np.pi / 2 and edges[-1] == np.pi / 2

    fig = plt.figure(figsize=(3.6, 3.2), dpi=300)
    try:
        ax = fig.add_axes([.1, .1, .8, .8], projection="mollweide")
        FigureCanvasAgg(fig).draw()
        boundary = ax.transData.transform(np.column_stack((np.full(len(edges), np.pi), edges)))
        true_midpoints = ax.transData.transform(
            np.column_stack((np.full(len(midpoints), np.pi), midpoints))
        )
        chord = boundary[1:] - boundary[:-1]
        difference = true_midpoints - boundary[:-1]
        distance = np.abs(chord[:, 0] * difference[:, 1] - chord[:, 1] * difference[:, 0])
        distance /= np.linalg.norm(chord, axis=1)
        # Curved map-boundary deviation stays below one 300-dpi output pixel.
        assert np.max(distance) < 1.
    finally:
        plt.close(fig)


def assert_export_dimensions(stem, width_inches, height_inches):
    expected_points = np.array([0., 0., width_inches * 72, height_inches * 72])
    pdf = stem.with_suffix(".pdf").read_bytes()
    box = re.search(rb"/MediaBox\s*\[\s*([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)", pdf)
    assert box is not None
    np.testing.assert_allclose(list(map(float, box.groups())), expected_points, atol=1e-6)
    svg = ET.parse(stem.with_suffix(".svg")).getroot()
    assert float(svg.attrib["width"].removesuffix("pt")) == pytest.approx(width_inches * 72)
    assert float(svg.attrib["height"].removesuffix("pt")) == pytest.approx(height_inches * 72)
    with Image.open(stem.with_suffix(".png")) as image:
        expected_pixels = np.array([width_inches, height_inches]) * 300
        # Raster dimensions may truncate a floating-point size by one pixel.
        np.testing.assert_allclose(image.size, expected_pixels, atol=1, rtol=0)
        np.testing.assert_allclose(image.info["dpi"], [300., 300.], atol=.01)


@pytest.mark.parametrize("with_reference", [False, True])
def test_map_export_formats_keep_the_same_fixed_canvas(tmp_path, with_reference):
    grid, energies, estimates, reference = map_inputs(1)
    with mpl.rc_context({"savefig.bbox": "tight"}):
        plotting.plot_maps(grid, energies, estimates, tmp_path,
                           reference if with_reference else None)
        assert mpl.rcParams["savefig.bbox"] == "tight"
    assert_export_dimensions(tmp_path / "sky_maps", 7.2 if with_reference else 3.6, 3.2)


def test_validation_layout_and_export_dimensions(tmp_path, monkeypatch):
    original_save = plotting._save

    def inspect_then_save(fig, path):
        assert_text_clear(fig)
        original_save(fig, path)

    monkeypatch.setattr(plotting, "_save", inspect_then_save)
    offsets = np.linspace(-1200, 1200, 101)
    density = np.exp(-.5 * (offsets / 150.)**2) / (150 * np.sqrt(2 * np.pi))
    convergence = np.array([[8, .07], [16, .02], [32, .004], [64, .0015]])
    plotting.plot_validation(offsets, density, density, density, convergence, tmp_path)
    assert_export_dimensions(tmp_path / "validation", 7.2, 2.8)


def test_export_failure_closes_only_its_figure_and_restores_style(tmp_path, monkeypatch):
    keeper = plt.figure()
    failing = plt.figure()

    def fail(*args, **kwargs):
        raise OSError("simulated write failure")

    monkeypatch.setattr(failing, "savefig", fail)
    try:
        with mpl.rc_context({"savefig.bbox": "tight"}):
            with pytest.raises(OSError, match="simulated write failure"):
                plotting._save(failing, Path(tmp_path) / "failure")
            assert mpl.rcParams["savefig.bbox"] == "tight"
        assert plt.fignum_exists(keeper.number)
        assert not plt.fignum_exists(failing.number)
    finally:
        plt.close(keeper)
