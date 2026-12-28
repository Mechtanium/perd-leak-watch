"""The operations of workflow.py and the layouts of their results."""

import asyncio
import json
import math

import pytest
from perd_worker import WorkflowData
from perdlit._runs import Run
from perdlit.results import check_results, render

import leak_watch as lw
import workflow as wf


def collect(gen):
    async def go():
        return [row async for row in gen]

    return asyncio.run(go())


async def _items(items):
    for item in items:
        yield item


def test_methane_plume_streams_the_published_case():
    rows = collect(wf.methane_plume())
    est = {r[1]: r for r in rows if r[0] == "estimate"}
    assert round(est["MBMP"][2] / 1000, 1) == 8.8 and est["MBMP"][7] == pytest.approx(10.1, abs=0.2)
    assert est["MBSP"][2] > est["MBMP"][2]
    winds = {r[1]: r for r in rows if r[0] == "wind"}
    assert winds["low"][4] < winds["central"][4] < winds["high"][4]
    assert winds["central"][4] == pytest.approx(est["MBMP"][2])
    pics = [r for r in rows if r[0] == "picture"]
    assert len(pics) == 2 and pics[0][8].startswith("data:image/png;base64,")
    assert all(len(r) == 9 for r in rows) and rows[-1][0] == "status"


def test_methane_plume_reads_a_file_of_the_user():
    bands, truth = lw.synthetic_bands(0)
    data = WorkflowData.from_records(lw.bands_as_records(bands), name="site.json")
    rows = collect(wf.methane_plume(data=data, source_row=truth["source_rc"][0], source_col=truth["source_rc"][1], pictures=False))
    grid = next(r for r in rows if r[0] == "grid")
    assert grid[2:4] == (160.0, 160.0) and grid[5] == 1.0 and math.isnan(grid[6]) and grid[8] == "site.json"
    est = {r[1]: r for r in rows if r[0] == "estimate"}
    assert round(est["MBMP"][2] / 1000, 1) == 8.8 and math.isnan(est["MBMP"][7])


def test_methane_plume_names_a_wrong_file_and_wrong_settings():
    data = WorkflowData.from_records([{"row": 0, "col": 0, "b11": 0.2, "b12": 0.2}], name="tiny.json")
    with pytest.raises(ValueError, match="16 by 16"):
        collect(wf.methane_plume(data=data))
    with pytest.raises(ValueError, match="sensitivity"):
        collect(wf.methane_plume(sensitivity=0.0))
    with pytest.raises(ValueError, match="effective wind"):
        collect(wf.methane_plume(ueff_slope=0.0, ueff_intercept=0.0))
    with pytest.raises(ValueError, match="outside the grid"):
        collect(wf.methane_plume(source_row=500, source_col=3))


def test_rate_study_summarizes_both_methods():
    rows = collect(wf.rate_study(first_seed=1, seeds=3, rates_kg_h="8000, 16000"))
    summary = {(r[1], r[2]): r for r in rows if r[0] == "summary"}
    assert set(summary) == {("MBMP", 8000.0), ("MBSP", 8000.0), ("MBMP", 16000.0), ("MBSP", 16000.0)}
    assert summary[("MBMP", 8000.0)][3] == 3 and 0 < summary[("MBMP", 8000.0)][6] <= summary[("MBMP", 8000.0)][7] < 20
    assert len([r for r in rows if r[0] == "scene"]) == 6
    with pytest.raises(ValueError, match="rates_kg_h"):
        collect(wf.rate_study(rates_kg_h="a lot"))


def test_link_sources_on_the_synthetic_example_and_on_files():
    rows = collect(wf.link_sources())
    summary = next(r for r in rows if r[0] == "summary")
    assert summary[2:6] == (127.0, 127.0, 3.0, 3.0)
    det = WorkflowData.from_records([{"lon": 0.005, "lat": 0.0, "time": "2026-01-01", "rate_kg_h": 900, "wind_from_deg": 270}])
    assets = WorkflowData.from_records([{"asset_id": "UP", "lon": 0.0, "lat": 0.0}, {"asset_id": "DOWN", "lon": 0.01, "lat": 0.0}])
    rows = collect(wf.link_sources(data=det, assets=assets, max_km=2.0))
    linked = next(r for r in rows if r[0] == "detection")
    assert linked[7] == "UP" and linked[4] == 900.0
    with pytest.raises(ValueError, match="max_km"):
        collect(wf.link_sources(max_km=0))


def test_sensitivity_checks_its_arguments():
    assert wf.sensitivity() == pytest.approx(0.040, abs=0.001)
    with pytest.raises(ValueError, match="S2C"):
        wf.sensitivity(satellite="S2C")
    with pytest.raises(ValueError, match="75 degrees"):
        wf.sensitivity(latitude=61.0, day_of_year=15)


def test_plume_from_pixels_gives_json():
    bands, truth = lw.synthetic_bands(0)
    pixels = [tuple(r.get(f, math.nan) for f in lw.BAND_FIELDS) for r in lw.bands_as_records(bands)]
    text = asyncio.run(wf.plume_from_pixels(_items(pixels), sensitivity=0.4, u10_m_s=3.0, ueff_slope=1.0, ueff_intercept=0.0,
                                            source_row=truth["source_rc"][0], source_col=truth["source_rc"][1]))
    out = json.loads(text)
    assert out["multipass"] and out["estimates"][0]["method"] == "MBMP"
    assert round(out["estimates"][0]["rate_kg_h"] / 1000, 1) == 8.8
    with pytest.raises(ValueError, match="6 values"):
        asyncio.run(wf.plume_from_pixels(_items([(0, 0, 0.2)])))


def test_attribute_stream_links_live_detections():
    items = [(5.9512, 31.7992, math.nan), (6.3011, 31.9513, 270.0), (0.0, 0.0, math.nan)]
    rows = collect(wf.attribute_stream(_items(items)))
    assert [r[2] for r in rows] == ["WP-01", "WP-22", ""]
    custom = json.dumps([{"asset_id": "UP", "lon": 0.0, "lat": 0.0}, {"asset_id": "DOWN", "lon": 0.01, "lat": 0.0}])
    rows = collect(wf.attribute_stream(_items([(0.005, 0.0, 270.0)]), assets_json=custom))
    assert rows[0][2] == "UP" and rows[0][4] is True
    with pytest.raises(ValueError, match="list of records"):
        collect(wf.attribute_stream(_items([]), assets_json='{"a": 1}'))


def test_the_result_layouts_render_without_and_with_outputs():
    assert set(check_results(wf.workflow)) == {"Methane plume", "Held-out rate study"}
    layouts = {layout.title: layout for layout in wf.workflow.results}
    run = Run(id="r", button_id="b", label="methane_plume", state="done", outputs=collect(wf.methane_plume()))
    doc = json.loads(render(layouts["Methane plume"], run))
    assert len(doc["visuals"]) == 8
    run = Run(id="s", button_id="b", label="rate_study", state="done", outputs=collect(wf.rate_study(seeds=2)))
    assert json.loads(render(layouts["Held-out rate study"], run))["visuals"]


def test_a_file_without_reference_bands_gets_the_single_pass_retrieval():
    bands, truth = lw.synthetic_bands(0)
    records = [{"row": r["row"], "col": r["col"], "b11": r["b11"], "b12": r["b12"]} for r in lw.bands_as_records(bands)]
    rows = collect(wf.methane_plume(data=WorkflowData.from_records(records), pictures=False,
                                    source_row=truth["source_rc"][0], source_col=truth["source_rc"][1]))
    assert [r[1] for r in rows if r[0] == "estimate"] == ["MBSP"]
    assert next(r for r in rows if r[0] == "grid")[5] == 0.0
    with pytest.raises(ValueError, match="lacks the fields b12"):
        collect(wf.methane_plume(data=WorkflowData.from_records([{"row": 0, "col": 0, "b11": 0.2}])))
