"""The method of leak_watch.py, without PERD."""

import base64
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import leak_watch as lw

ROOT = Path(__file__).resolve().parents[1]
CAL = lw.SYNTHETIC_CALIBRATION


def _estimate(bands, source_rc, z=2.5):
    return lw.estimate(bands, CAL["sensitivity"], CAL["pixel_m"], CAL["u10_m_s"], CAL["ueff_slope"], CAL["ueff_intercept"], z, 10, source_rc)


def test_the_published_synthetic_rate_is_reproduced():
    bands, truth = lw.synthetic_bands(0)
    mbmp, mbsp = _estimate(bands, truth["source_rc"])
    assert mbmp.name == "MBMP" and mbsp.name == "MBSP"
    assert round(mbmp.rate_kg_h / 1000, 1) == 8.8          # README of the original: 8.8 t/h for 8.0 t/h
    assert abs(mbmp.bearing_deg - 60) < 5                   # the plume blows to 60 degrees


def test_the_technical_notes_table_is_reproduced_at_threshold_three():
    bands, truth = lw.synthetic_bands(0)
    mbmp, mbsp = _estimate(bands, truth["source_rc"], z=3.0)
    assert mbmp.rate_kg_h == pytest.approx(8900, rel=0.01)  # about 8,900 kg/h
    assert mbsp.rate_kg_h == pytest.approx(10700, rel=0.01)  # about 10,700 kg/h
    winds = lw.wind_rates(mbmp, 3.0, 1.0, 0.0, rel_uncertainty=1 / 3)
    assert winds["low"][2] == pytest.approx(5900, rel=0.02) and winds["high"][2] == pytest.approx(11900, rel=0.02)


def test_held_out_scenes_keep_the_multipass_rate_within_twenty_percent_at_eight_tonnes():
    rows = list(lw.study(range(1, 6), [8000.0]))
    errors = [r["MBMP"] / 8000 - 1 for r in rows]
    assert all(0.0 < e < 0.2 for e in errors)
    bench = [abs(r["MBSP"] / 8000 - 1) for r in rows if math.isfinite(r["MBSP"])]
    assert np.mean(np.abs(errors)) < np.mean(bench)


def test_records_round_trip_to_the_same_estimate():
    bands, truth = lw.synthetic_bands(3, 16000.0)
    rows = [tuple(r.get(f) for f in lw.BAND_FIELDS) for r in lw.bands_as_records(bands)]
    again = lw.bands_from_rows(rows)
    assert again.multipass and again.shape == bands.shape
    assert _estimate(again, truth["source_rc"])[0].rate_kg_h == pytest.approx(_estimate(bands, truth["source_rc"])[0].rate_kg_h, rel=1e-3)


def test_a_single_scene_falls_back_to_the_single_pass_retrieval():
    bands, truth = lw.synthetic_bands(0)
    rows = [(r["row"], r["col"], r["b11"], r["b12"], None, None) for r in lw.bands_as_records(bands)]
    single = lw.bands_from_rows(rows)
    assert not single.multipass
    assert [m.name for m in _estimate(single, truth["source_rc"])] == ["MBSP"]
    with pytest.raises(ValueError, match="reference bands"):
        lw.retrieve(single, "MBMP", 0.4, 20, 3, 1, 0)


@pytest.mark.parametrize(
    ("rows", "problem"),
    [
        ([(0, 0, 0.2, 0.2, None, None)], "16 by 16"),
        ([(-1, 0, 0.2, 0.2, None, None)], "whole numbers"),
        ([(0.5, 0, 0.2, 0.2, None, None)], "whole numbers"),
        ([(0, 0, 0.2)], "needs 6"),
        ([(r, c, 2500, 2400, None, None) for r in range(20) for c in range(20)], "digital numbers"),
        ([(r, c, 0.2, 0.2, None, None) for r in range(20) for c in range(20)] + [(3, 4, 0.2, 0.2, None, None)], "row 3, col 4"),
        ([(r, c, 0.2, 0.2, 0.2, None) for r in range(20) for c in range(20)], "Give both"),
        ([(r, c, 0.2 if r < 5 else None, 0.2, None, None) for r in range(20) for c in range(20)], "half of the pixels"),
    ],
)
def test_wrong_pixels_are_named(rows, problem):
    with pytest.raises(ValueError, match=problem):
        lw.bands_from_rows(rows)


def test_a_flat_scene_has_no_plume_and_no_rate():
    flat = [(r, c, 0.25, 0.22, 0.25, 0.22) for r in range(32) for c in range(32)]
    for m in _estimate(lw.bands_from_rows(flat), None):
        assert m.n_pixels == 0 and math.isnan(m.rate_kg_h)


def test_the_picture_is_a_png():
    bands, truth = lw.synthetic_bands(0)
    m = _estimate(bands, truth["source_rc"])[0]
    uri = lw.picture(m.enhancement, m.mask)
    raw = base64.b64decode(uri.split(",", 1)[1])
    assert uri.startswith("data:image/png;base64,") and raw[:8] == b"\x89PNG\r\n\x1a\n"


def test_sensitivity_follows_the_calibration_of_the_original():
    sza, s = lw.sensitivity_for(31.9, 196, 5.0, "S2A")
    assert 20 < sza < 26 and s == pytest.approx(0.040, abs=0.001)   # README table: Permian, July, 0.040


def test_synthetic_detections_link_to_their_facilities():
    det, assets, _ = lw.detections_and_assets("", "")
    det, src = lw.link(det, assets)
    assert len(det) == 127 and det["asset_id"].value_counts().to_dict() == {"WP-01": 68, "WP-22": 45, "CS-07": 14}
    assert set(src["asset_id"]) == {"WP-01", "WP-22", "CS-07"} and src["persistent"].all()


def test_user_tables_with_wind_and_tonnes_per_hour():
    table = "Longitude,Latitude,datetime,emission_t_h,wind_from_deg\n0.005,0.0,2026-01-01,2.5,270\n999,0,2026-01-02,1,270\n0.0051,0.0,2026-01-20,3.0,270\n"
    assets = "asset_id,lon,lat\nUP,0.0,0.0\nDOWN,0.010,0.0\n"
    det, a, _ = lw.detections_and_assets(table, assets, "mine")
    assert len(det) == 2 and det["rate_kg_h"].tolist() == [2500.0, 3000.0]
    det, src = lw.link(det, a, max_km=2, min_detections=2)
    assert det["asset_id"].tolist() == ["UP", "UP"] and len(src) == 1 and bool(src["persistent"].iat[0])
    with pytest.raises(ValueError, match="asset_id, lon and lat"):
        lw.detections_and_assets(table, "id,x\n1,2\n")
    with pytest.raises(ValueError, match="longitude/latitude"):
        lw.detections_and_assets("foo,bar\n1,2\n", "")


def test_the_band_tool_writes_records_that_read_back(tmp_path):
    bands, _ = lw.synthetic_bands(0)
    paths = []
    for name in ("b11", "b12", "b11_ref", "b12_ref"):
        np.save(tmp_path / f"{name}.npy", getattr(bands, name))
        paths.append(str(tmp_path / f"{name}.npy"))
    out = tmp_path / "site.json"
    subprocess.run([sys.executable, str(ROOT / "tools/bands_to_json.py"), *paths, str(out)], check=True, capture_output=True)
    records = json.loads(out.read_text())
    assert len(records) == 160 * 160 and set(records[0]) == set(lw.BAND_FIELDS)
    again = lw.bands_from_rows([tuple(r[f] for f in lw.BAND_FIELDS) for r in records])
    assert again.multipass and np.allclose(again.b12, bands.b12, atol=1e-6)
