import sys
from datetime import datetime, timedelta, timezone

import pytest

import eta

# One degree of arc on the sphere used by eta.py, in nautical miles
ONE_DEGREE_NM = eta.EARTH_RADIUS_NM * eta.math.pi / 180


def test_parse_latlon_accepts_string_or_two_values():
    assert eta.parse_latlon("57.69, 11.98") == (57.69, 11.98)
    assert eta.parse_latlon("57.69", "11.98") == (57.69, 11.98)


def test_parse_latlon_rejects_single_number():
    with pytest.raises(ValueError):
        eta.parse_latlon("57.69")


@pytest.mark.parametrize("distance", [eta.distance_gc_nm, eta.distance_rhumb_nm])
@pytest.mark.parametrize("points, expected", [
    ((57.0, 11.0, 57.0, 11.0), 0),
    ((57.0, 11.0, 58.0, 11.0), ONE_DEGREE_NM),   # along a meridian
    ((0.0, 11.0, 0.0, 12.0), ONE_DEGREE_NM),     # along the equator
    ((0.0, 179.5, 0.0, -179.5), ONE_DEGREE_NM),  # across the date line
])
def test_distance(distance, points, expected):
    assert distance(*points) == pytest.approx(expected, abs=1e-6)


def test_rhumb_line_is_longer_than_great_circle():
    points = (57.0, 11.0, 57.0, -60.0)
    assert eta.distance_rhumb_nm(*points) > eta.distance_gc_nm(*points)


@pytest.mark.parametrize("dest, expected", [
    ((1.0, 0.0), 0),
    ((0.0, 1.0), 90),
    ((-1.0, 0.0), 180),
    ((0.0, -1.0), 270),
])
def test_initial_gc_bearing(dest, expected):
    assert eta.initial_gc_bearing_deg(0.0, 0.0, *dest) == pytest.approx(expected)


@pytest.mark.parametrize("dest, low, high", [
    ((1.0, 1.0), 0, 90),
    ((-1.0, 1.0), 90, 180),
    ((-1.0, -1.0), 180, 270),
    ((1.0, -1.0), 270, 360),
])
def test_rhumb_bearing_quadrants(dest, low, high):
    assert low < eta.rhumb_bearing_deg(0.0, 0.0, *dest) < high


@pytest.mark.parametrize("points, expected", [
    ((57.0, 11.0, 57.0, 12.0), 90),       # due east
    ((57.0, 12.0, 57.0, 11.0), 270),      # due west
    ((57.0, 179.5, 57.0, -179.5), 90),    # due east across the date line
    ((57.0, 11.0, 58.0, 11.0), 0),
    ((58.0, 11.0, 57.0, 11.0), 180),
])
def test_rhumb_bearing_cardinal_directions(points, expected):
    assert eta.rhumb_bearing_deg(*points) == pytest.approx(expected)


def test_travel_time():
    assert eta.travel_time(50, 20) == timedelta(hours=2, minutes=30)


@pytest.mark.parametrize("speed", [0, -5])
def test_travel_time_rejects_non_positive_speed(speed):
    with pytest.raises(ValueError):
        eta.travel_time(50, speed)


def test_parse_departure_defaults_to_stockholm_time():
    departure = eta.parse_departure("2025-08-28T14:30")
    assert departure.replace(tzinfo=None) == datetime(2025, 8, 28, 14, 30)
    assert departure.utcoffset() == timedelta(hours=2)


def test_parse_departure_keeps_explicit_offset():
    assert eta.parse_departure("2025-08-28T14:30+00:00").utcoffset() == timedelta(0)


def test_parse_departure_rejects_invalid_text():
    with pytest.raises(ValueError):
        eta.parse_departure("tomorrow")


@pytest.mark.parametrize("method, name", [("gc", "Great-circle"), ("rhumb", "Rhumb line")])
def test_command_line(monkeypatch, capsys, method, name):
    monkeypatch.setattr(sys, "argv", [
        "eta.py", "--start", "57,11", "--dest", "58", "11",
        "--speed", str(ONE_DEGREE_NM), "--method", method,
        "--depart", "2025-08-28T14:30",
    ])
    eta.main()
    out = capsys.readouterr().out
    assert f"Method: {name}" in out
    assert "Travel time:      01:00:00" in out
    assert "2025-08-28 15:30:00" in out


@pytest.mark.parametrize("depart, expected", [
    ("2026-03-28T22:00", "2026-03-29 09:00:00 CEST"),  # clocks go forward
    ("2026-10-24T22:00", "2026-10-25 07:00:00 CET"),   # clocks go back
    ("2026-06-01T22:00", "2026-06-02 08:00:00 CEST"),  # no change
])
def test_eta_across_daylight_saving_change(monkeypatch, capsys, depart, expected):
    monkeypatch.setattr(sys, "argv", [
        "eta.py", "--start", "57,11", "--dest", "58,11",
        "--speed", str(ONE_DEGREE_NM / 10), "--depart", depart,
    ])
    eta.main()
    assert f"ETA:               {expected}" in capsys.readouterr().out


def test_add_elapsed_keeps_naive_datetimes_naive():
    assert eta.add_elapsed(datetime(2026, 1, 1), timedelta(hours=1)) == datetime(2026, 1, 1, 1)


def test_add_elapsed_measures_real_time():
    start = eta.parse_departure("2026-03-28T22:00")
    arrival = eta.add_elapsed(start, timedelta(hours=10))
    assert arrival.astimezone(timezone.utc) - start.astimezone(timezone.utc) == timedelta(hours=10)
