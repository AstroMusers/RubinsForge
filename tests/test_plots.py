import ast
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest

from rubinsforge.utils import plots
from rubinsforge.utils.ra_formatting import ra_formatter


@pytest.mark.parametrize(
    ("hours", "expected"),
    [
        (0.0, "00:00:00"),
        (1.25, "01:15:00"),
        (1 + 1 / 60, "01:01:00"),
        (2 + 1 / 60, "02:01:00"),
        (1 + 59.8 / 60, "01:59:48"),
        (23 + 59 / 60 + 59.8 / 3600, "24:00:00"),
        (24.0, "24:00:00"),
        (-0.5, "-00:30:00"),
    ],
)
def test_ra_formatter_handles_sexagesimal_boundaries(hours, expected):
    assert ra_formatter(hours, 0) == expected


@pytest.mark.parametrize("direction", [-np.inf, np.inf])
def test_ra_formatter_is_stable_around_an_exact_minute(direction):
    hours = np.nextafter(1 + 1 / 60, direction)

    assert ra_formatter(hours, 0) == "01:01:00"


def test_existing_plots_utility_reexports_the_lightweight_formatter():
    assert plots.ra_formatter is ra_formatter


@pytest.fixture(scope="module")
def polar_time_formatter():
    path = (
        Path(__file__).resolve().parents[1]
        / "scripts"
        / "run_monthly_simulation.py"
    )

    tree = ast.parse(path.read_text())

    definition = next(
        node
        for node in ast.walk(tree)
        if isinstance(node, ast.FunctionDef)
        and node.name == "format_time"
    )

    namespace = {"np": np}

    exec(
        compile(
            ast.Module(
                body=[definition],
                type_ignores=[],
            ),
            str(path),
            "exec",
        ),
        namespace,
    )

    return namespace["format_time"]


@pytest.mark.parametrize(
    "dtype",
    [float, np.float32, np.float64],
)
@pytest.mark.parametrize(
    "angle",
    [
        0.0,
        np.pi / 12,
        np.pi,
        2 * np.pi,
        -np.pi / 12,
        np.nextafter(np.pi / 12, -np.inf),
        np.nextafter(np.pi / 12, np.inf),
    ],
)
def test_polar_time_formatter_preserves_day_conversion(
    polar_time_formatter, dtype, angle
):
    value = dtype(angle)
    total_seconds = (value / (2 * np.pi)) * 86400

    expected = (
        f"{int(total_seconds // 3600):02d}:"
        f"{int((total_seconds % 3600) // 60):02d}"
    )

    assert polar_time_formatter(value) == expected


def test_formatter_renders_correct_matplotlib_tick_labels():
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from matplotlib.ticker import FixedLocator, FuncFormatter

    figure = Figure(figsize=(6, 3))
    canvas = FigureCanvasAgg(figure)
    axes = figure.subplots()

    axes.plot([0.0, 1.0, 2.1], [0.0, 1.0, 0.0])

    axes.xaxis.set_major_locator(
        FixedLocator([0.0, 1 + 1 / 60, 2 + 1 / 60])
    )

    axes.xaxis.set_major_formatter(
        FuncFormatter(ra_formatter)
    )

    canvas.draw()

    assert [
        label.get_text()
        for label in axes.get_xticklabels()
    ] == [
        "00:00:00",
        "01:01:00",
        "02:01:00",
    ]

    assert np.any(
        np.asarray(canvas.buffer_rgba())[:, :, :3] != 255
    )


def test_set_plot_style():
    # Avoid permanently changing Matplotlib settings
    # for other tests.
    with plt.rc_context():
        plots.set_plot_style()

        assert plt.rcParams["axes.grid"] is False
        assert plt.rcParams["lines.linewidth"] == 2.5
        assert plt.rcParams["grid.alpha"] == 0.5
        assert plt.rcParams["savefig.dpi"] == 300
        assert plt.rcParams["font.size"] == 11
        assert plt.rcParams["image.cmap"] == "plasma"
        assert plt.rcParams["legend.frameon"] is False