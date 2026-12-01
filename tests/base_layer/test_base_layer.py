from __future__ import annotations

import json
import logging
import time
from typing import Literal

import pytest

from metku.log import disable_logging, enable_logging, get_logger
from metku.models import MetkuModel, MetkuValidationError
from metku.progress import ProgressEvent, ProgressReporter, estimate_eta, format_duration
from metku.units import (
    ENGINEERING,
    SI,
    Force,
    Length,
    Moment,
    Stress,
    UnitError,
    UnitSystem,
    from_si,
    to_quantity,
    to_si,
    ureg,
)


class Plate(MetkuModel):
    t: Length
    width: Length
    N_Ed: Force
    fy: Stress
    M_Ed: Moment = 0.0
    kind: Literal["flat", "bent"] = "flat"


# ---- conversion ----------------------------------------------------------


@pytest.mark.parametrize(
    ("value", "kind", "expected"),
    [
        ("250 mm", "length", 0.25),
        ("0.25 m", "length", 0.25),
        ("250 kN", "force", 250e3),
        ("250kN", "force", 250e3),
        ("355 MPa", "stress", 355e6),
        ("355 N/mm2", "stress", 355e6),
        ("355 N/mm**2", "stress", 355e6),
        ("120 kN*m", "moment", 120e3),
        ("1200 mm**2", "area", 1.2e-3),
        ("180 deg", "angle", 3.141592653589793),
        (5, "length", 5.0),
        (ureg.Quantity(2, "kN"), "force", 2000.0),
    ],
)
def test_to_si(value, kind, expected):
    assert to_si(value, kind) == pytest.approx(expected)


def test_round_trip_in_out():
    assert from_si(to_si("12 kN", "force"), "force", "kN") == pytest.approx(12)
    assert from_si(0.3, "length", "mm") == pytest.approx(300)
    q = to_quantity(2.1e11, "stress", "MPa")
    assert q.magnitude == pytest.approx(2.1e5)


@pytest.mark.parametrize(
    ("value", "kind", "text"),
    [
        ("250 kN", "length", "dimension"),
        ("abc", "length", "Cannot parse"),
        ("250", "length", "no unit"),
        (True, "length", "Invalid"),
        ([1], "length", "Unsupported"),
    ],
)
def test_unit_errors(value, kind, text):
    with pytest.raises(UnitError, match=text):
        to_si(value, kind)


def test_unit_system():
    assert ENGINEERING.parse(250, "length") == pytest.approx(0.25)
    assert ENGINEERING.parse("0.3 m", "length") == pytest.approx(0.3)
    assert ENGINEERING.format(250e3, "force") == "250 kN"
    assert SI.to_display(3.0, "length") == 3.0
    with pytest.raises(UnitError):
        UnitSystem("bad", {"length": "kN"})
    with pytest.raises(UnitError):
        UnitSystem("bad", {"colour": "red"})


# ---- models --------------------------------------------------------------


def make() -> Plate:
    return Plate(t="10 mm", width=0.2, N_Ed="250 kN", fy="355 N/mm2")


def test_normalised_to_si_floats():
    p = make()
    assert p.t == pytest.approx(0.01)
    assert type(p.N_Ed) is float and p.N_Ed == pytest.approx(250e3)
    assert p.fy == pytest.approx(355e6)


def test_json_round_trip():
    p = make()
    data = json.loads(p.to_json())
    assert data["N_Ed"] == "250000.0 N"
    assert Plate.from_json(p.to_json()) == p
    assert Plate.from_dict(p.to_dict()) == p


def test_display_units_round_trip():
    p = make()
    data = p.to_dict(unit_system=ENGINEERING)
    assert data["t"] == "10.0 mm" or data["t"].endswith(" mm")
    assert data["fy"].endswith("MPa")
    assert Plate.from_dict(data) == p


def test_bare_numbers_use_input_units():
    d = {"t": 10, "width": 200, "N_Ed": 250, "fy": 355}
    p = Plate.from_dict(d, unit_system=ENGINEERING)
    assert p.t == pytest.approx(0.01) and p.fy == pytest.approx(355e6)


def test_metadata_embedded():
    data = make().to_dict()
    assert set(data["metadata"]) == {"metku_version", "eurocode_edition", "national_annex"}
    assert data["metadata"]["national_annex"] == "FI"
    assert data["metadata"]["eurocode_edition"] == "gen1"
    p = Plate.from_dict({**data, "metadata": {**data["metadata"], "national_annex": "SE"}})
    assert p.metadata.national_annex == "SE"
    with pytest.raises(MetkuValidationError):
        Plate.from_dict({**data, "metadata": {**data["metadata"], "national_annex": "finland"}})


def test_frozen_and_with_changes():
    p = make()
    with pytest.raises(Exception, match="frozen"):
        p.t = 1.0  # type: ignore[misc]
    q = p.with_changes(t="12 mm")
    assert q.t == pytest.approx(0.012) and p.t == pytest.approx(0.01)


def test_schema_export(tmp_path):
    path = Plate.write_schema(tmp_path / "plate.json")
    schema = json.loads(path.read_text(encoding="utf-8"))
    assert "t" in schema["properties"] and "metadata" in schema["properties"]


def test_strict_validation_messages():
    with pytest.raises(MetkuValidationError) as ei:
        Plate(t="10 kN", widht="1 m", N_Ed="250 kN", fy="abc", kind="curved")
    err = ei.value
    by_loc = {i.location: i for i in err.issues}
    assert "dimension" in by_loc["t"].message and "250 mm" in by_loc["t"].suggestion
    assert by_loc["widht"].suggestion == "Did you mean 'width'?"
    assert by_loc["width"].message == "Field is required."
    assert "flat" in by_loc["kind"].suggestion
    assert "Cannot parse" in by_loc["fy"].message
    assert "Suggestion:" in str(err)


def test_invalid_json():
    with pytest.raises(MetkuValidationError, match="Invalid JSON"):
        Plate.from_json("{oops")
    with pytest.raises(MetkuValidationError, match="object"):
        Plate.from_json("[1]")


# ---- performance ---------------------------------------------------------


def test_internal_path_is_plain_float():
    p = make()
    assert all(type(v) is float for v in (p.t, p.width, p.N_Ed, p.fy))
    n = 20000
    qa, qb = ureg.Quantity(2.0, "m"), ureg.Quantity(3.0, "m")
    t0 = time.perf_counter()
    acc = 0.0
    for _ in range(n):
        acc += p.t * p.width * p.fy
    t_float = time.perf_counter() - t0
    t0 = time.perf_counter()
    for _ in range(n):
        qa * qb
    t_pint = time.perf_counter() - t0
    assert t_float < t_pint / 3


# ---- progress / logging ----------------------------------------------------


def test_eta_and_reporter():
    assert estimate_eta(10, 0, 10) is None
    assert estimate_eta(10, 5, 10) == pytest.approx(10)
    assert estimate_eta(10, 10, 10) == 0.0
    assert format_duration(3723) == "1h02m03s" and format_duration(None) == "?"
    t = iter([0.0, 1.0, 2.0, 3.0])
    events: list[ProgressEvent] = []
    r = ProgressReporter("x", total=4, callback=events.append, clock=lambda: next(t))
    r.advance()
    r.advance(message="half")
    r.finish()
    assert events[0].eta == pytest.approx(3.0)
    assert events[1].fraction == 0.5
    assert events[-1].done and events[-1].fraction == 1.0


def test_logging_library_style(caplog):
    root = get_logger()
    assert any(isinstance(h, logging.NullHandler) for h in root.handlers)
    assert get_logger("foo").name == "metku.foo"
    h = enable_logging("DEBUG")
    try:
        assert h in root.handlers
    finally:
        disable_logging(h)
    assert h not in root.handlers
