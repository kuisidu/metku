"""Force-diagram and buckling plots (ported from frame2d): headless smoke + content checks."""

import matplotlib.pyplot as plt
import numpy as np
import pytest

from raami_helpers import portal_frame, simply_supported_beam, solve


@pytest.fixture(autouse=True)
def close_figures():
    yield
    plt.close("all")


def texts():
    return [t.get_text() for ax in plt.gcf().axes for t in ax.texts]


def test_shear_force_diagram_shows_end_shear():
    L, q = 6000.0, -10.0
    f, _ = simply_supported_beam(L=L, q=q)
    solve(f)
    f.plot_shear_force(scale=1, show=False, load_id=0)
    assert any(f"{abs(q) * L / 2e3:.1f} kN" in t.replace("-", "") for t in texts())


def test_normal_force_diagram_of_portal_frame():
    f, _, (c1, b, c2) = portal_frame()
    solve(f)
    f.plot_normal_force(show=False, load_id=0)
    assert any(t.endswith("kN") for t in texts())
    n = c1.fem_elements[0].fint[0]["fx"][0] * 1e-3
    assert f"{n:.1f} kN" in texts()


def test_plot_buckling_requires_analysis_and_titles_factor():
    f, _, _ = portal_frame()
    solve(f)
    with pytest.raises(RuntimeError):
        f.plot_buckling(show=False)
    f.buckling_analysis(0)
    f.plot_buckling(mode=0, show=False)
    assert "alpha_cr" in plt.gca().get_title()
    assert np.isfinite(f.alpha_cr)
