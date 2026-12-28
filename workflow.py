"""Satellite Leak Watch as a PERD workflow.

The operations serve the Sentinel-2 methane method of oil-gas-leak-watch by Michele Vittorio. ``methane_plume`` finds a methane plume in band 11 and band 12 of a scene, estimates its emission rate with the multi-pass retrieval and the single-pass benchmark, and repeats the rate for low, central and high winds. ``rate_study`` scores both retrievals on synthetic scenes that the original did not use. ``link_sources`` links detections to facilities and clusters them into persistent sources. ``sensitivity`` gives the radiative-transfer factor for a place and a day. ``plume_from_pixels`` estimates a plume from a stream of pixels, and ``attribute_stream`` links a live stream of detections to facilities. The method itself lives in ``leak_watch.py`` and ``src/leakwatch``.
"""

from __future__ import annotations

import asyncio
import json
import math
import threading
from typing import Any, AsyncIterator, Iterator

from perd_worker import WorkflowData, WorkflowStreamInput, WorkflowStreamOutput, workflow

from user_files import table_of

# One row type for the streams, so the page can filter them by their first field.
Row = WorkflowStreamOutput[str, str, float, float, float, float, float, float, str]
LinkRow = WorkflowStreamOutput[str, str, float, float, float, float, float, str, str]


def _num(value: Any) -> float:
    """A finite float, with NaN for a missing value."""
    try:
        value = float(value)
    except (TypeError, ValueError):
        return math.nan
    return value if math.isfinite(value) else math.nan


async def _from_thread(items: Iterator[Any]) -> AsyncIterator[Any]:
    """Run a blocking iterator in a thread, so the worker stays responsive.

    The thread stops at its next item after the caller cancels the job.
    """
    loop = asyncio.get_running_loop()
    queue: asyncio.Queue[Any] = asyncio.Queue()
    cancelled = threading.Event()
    finished = object()

    def work() -> None:
        try:
            for item in items:
                if cancelled.is_set():
                    return
                loop.call_soon_threadsafe(queue.put_nowait, item)
        finally:
            if not cancelled.is_set():
                loop.call_soon_threadsafe(queue.put_nowait, finished)

    task = asyncio.ensure_future(asyncio.to_thread(work))
    try:
        while (item := await queue.get()) is not finished:
            yield item
        await task  # raises the error of the thread, if any
    finally:
        cancelled.set()


def _file_rows(data: WorkflowData, fields: tuple[str, ...], required: int = 4) -> Iterator[tuple]:
    """The records of a file as tuples of ``fields``, read in batches, with None for the optional fields that the file lacks.

    The first ``required`` fields must be there.
    """
    if not data.is_records:
        raise ValueError(f"{data.name} is one JSON document, and the workflow needs a list of pixel records such as {{\"row\": 0, \"col\": 0, \"b11\": 0.25, \"b12\": 0.22}}. tools/bands_to_json.py makes one.")
    columns = set(data.columns)
    missing = [f for f in fields[:required] if f not in columns]
    if missing:
        raise ValueError(f"{data.name} lacks the fields {', '.join(missing)}. A pixel record needs {', '.join(fields[:required])}.")
    present = [f for f in fields if f in columns]
    where = [present.index(f) if f in present else None for f in fields]
    for batch in data.batches(65536, fields=present):
        for item in batch:
            yield tuple(None if k is None else item[k] for k in where)


def _check_calibration(sensitivity: float, pixel_m: float, u10_m_s: float, ueff_slope: float, ueff_intercept: float,
                       z_threshold: float, min_pixels: int, wind_uncertainty: float) -> None:
    import leak_watch as lw

    lw.check_range("sensitivity", sensitivity, 1e-4, 10.0)
    lw.check_range("pixel_m", pixel_m, 1.0, 1000.0)
    lw.check_range("u10_m_s", u10_m_s, 0.1, 30.0)
    lw.check_range("ueff_slope", ueff_slope, 0.0, 5.0)
    lw.check_range("ueff_intercept", ueff_intercept, -5.0, 5.0)
    if not ueff_slope * u10_m_s + ueff_intercept > 0:
        raise ValueError(f"The effective wind {ueff_slope} * {u10_m_s} + {ueff_intercept} m/s is not positive. Raise u10_m_s or the coefficients.")
    lw.check_range("z_threshold", z_threshold, 1.0, 10.0)
    lw.check_range("min_pixels", min_pixels, 1, 100000)
    lw.check_range("wind_uncertainty", wind_uncertainty, 0.0, 0.9)


def _plume_rows(bands: Any, truth: dict | None, sensitivity: float, pixel_m: float, u10_m_s: float, ueff_slope: float,
                ueff_intercept: float, z_threshold: float, min_pixels: int, source_rc: tuple | None,
                wind_uncertainty: float, pictures: bool) -> Iterator[tuple]:
    import numpy as np

    import leak_watch as lw

    ny, nx = bands.shape
    valid = float(np.isfinite(bands.b11).mean())
    yield "grid", "", float(ny), float(nx), valid, float(bands.multipass), _num(truth["rate_kg_h"]) if truth else math.nan, 0.0, bands.source
    if source_rc is not None and not (0 <= source_rc[0] < ny and 0 <= source_rc[1] < nx):
        raise ValueError(f"The source at row {source_rc[0]}, col {source_rc[1]} lies outside the grid of {ny} by {nx} pixels. Give -1 for no source.")
    true_rate = _num(truth["rate_kg_h"]) if truth else math.nan
    methods = lw.estimate(bands, sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept, z_threshold, int(min_pixels), source_rc)
    for m in methods:
        error = 100.0 * (m.rate_kg_h / true_rate - 1) if truth and math.isfinite(m.rate_kg_h) else math.nan
        yield "estimate", m.name, _num(m.rate_kg_h), _num(m.ime_kg), _num(m.length_m), _num(m.u_eff_m_s), float(m.n_pixels), error, (
            "no plume above the threshold" if m.n_pixels == 0 else f"axis bearing {m.bearing_deg:.0f} degrees")
    for label in ("low", "central", "high"):
        rates = [lw.wind_rates(m, u10_m_s, ueff_slope, ueff_intercept, wind_uncertainty)[label] for m in methods]
        main = rates[0]
        bench = rates[1][2] if len(rates) > 1 else math.nan
        yield "wind", label, main[0], main[1], _num(main[2]), _num(bench), true_rate, 0.0, methods[0].name
    if pictures:
        for m in methods:
            yield "picture", m.name, float(m.n_pixels), 0.0, 0.0, 0.0, 0.0, 0.0, lw.picture(m.enhancement, m.mask)
    yield "status", "", 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, f"Estimated the plume of the {bands.source}."


@workflow.output_stream
async def methane_plume(
    seed: int = 0,
    rate_kg_h: float = 8000.0,
    sensitivity: float = 0.4,
    pixel_m: float = 20.0,
    u10_m_s: float = 3.0,
    ueff_slope: float = 1.0,
    ueff_intercept: float = 0.0,
    z_threshold: float = 2.5,
    min_pixels: int = 10,
    source_row: int = -1,
    source_col: int = -1,
    wind_uncertainty: float = 0.5,
    pictures: bool = True,
    data: WorkflowData = None,
) -> Row:
    """Find a methane plume in Sentinel-2 bands and estimate its emission rate in kg/h.

    Without ``data`` the scene is the synthetic scene of the original for ``seed``, with a plume of ``rate_kg_h`` built with an effective wind of 3 m/s. The defaults of the calibration (sensitivity 0.4, U10 3 m/s, slope 1, intercept 0) hold for that scene alone. For a real scene take the sensitivity from ``sensitivity`` (about 0.04 per mol/m²) and the effective wind of Varon et al. (2021), ``ueff_slope`` 0.33 and ``ueff_intercept`` 0.45, with U10 from a reanalysis.

    ``data`` is a JSON file of pixel records ``{"row", "col", "b11", "b12", "b11_ref", "b12_ref"}`` with top-of-atmosphere reflectance. The reference bands of a plume-free date are optional. Without them only the single-pass retrieval runs. ``source_row`` and ``source_col`` name the pixel of a suspected source, and -1 keeps the largest plume.

    The answers are rows of nine fields, and field 0 names their kind.

    - ``("grid", "", rows, cols, valid fraction, multipass 1 or 0, true rate, 0, source)``
    - ``("estimate", method, rate kg/h, IME kg, L m, U_eff m/s, mask pixels, error % against the true rate, note)``
    - ``("wind", low|central|high, U10, U_eff, rate of the main method, rate of the benchmark, true rate, 0, main method)``
    - ``("picture", method, mask pixels, 0, 0, 0, 0, 0, PNG data URI of the enhancement and the mask)``
    - ``("status", "", 1, 1, 0, 0, 0, 0, message)``

    The true rate and the error are NaN for a file of the user's.
    """
    import leak_watch as lw

    _check_calibration(sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept, z_threshold, min_pixels, wind_uncertainty)
    lw.check_range("seed", seed, 0, 2**31 - 1)
    source_rc = None if source_row < 0 or source_col < 0 else (int(source_row), int(source_col))
    yield "status", "", 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, "Reading the scene."
    if data is None:
        lw.check_range("rate_kg_h", rate_kg_h, 100.0, 200000.0)
        bands, truth = await asyncio.to_thread(lw.synthetic_bands, int(seed), float(rate_kg_h))
        if source_rc is None:
            source_rc = truth["source_rc"]
    else:
        truth = None
        if data.is_records and len(data) > lw.MAX_PIXELS:
            raise ValueError(f"{data.name} holds {len(data):,} pixels, and the workflow reads {lw.MAX_PIXELS:,} at most. Cut the scene to the site.")
        bands = await asyncio.to_thread(lambda: lw.bands_from_rows(_file_rows(data, lw.BAND_FIELDS), data.name))
    async for row in _from_thread(_plume_rows(bands, truth, sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept,
                                              z_threshold, min_pixels, source_rc, wind_uncertainty, pictures)):
        yield row


@workflow.result(methane_plume, title="Methane plume", columns=12)
def plume_report(run):
    import perdlit as pl

    with pl.cell(1, 1, width=3, height=2):
        pl.metric("Multi-pass rate (kg/h)", run, field=2, fmt=",.0f", where=[(0, "estimate"), (1, "MBMP")])
    with pl.cell(4, 1, width=3, height=2):
        pl.metric("Single-pass benchmark (kg/h)", run, field=2, fmt=",.0f", where=[(0, "estimate"), (1, "MBSP")])
    with pl.cell(7, 1, width=3, height=2):
        pl.metric("True rate, synthetic (kg/h)", run, field=6, fmt=",.0f", where=(0, "grid"))
    with pl.cell(10, 1, width=3, height=2):
        pl.metric("Mask pixels", run, field=6, fmt=",.0f", where=[(0, "estimate"), (1, "MBMP")])
    with pl.cell(1, 3, width=6, height=7):
        pl.image(run, field=8, where=[(0, "picture"), (1, "MBMP")], caption="Multi-pass enhancement, mask in black")
    with pl.cell(7, 3, width=6, height=7):
        pl.image(run, field=8, where=[(0, "picture"), (1, "MBSP")], caption="Single-pass enhancement, mask in black")
    with pl.cell(1, 10, width=12, height=4):
        pl.feed(run, fields=[1, 2, 3, 4, 5, 6], where=(0, "wind"),
                labels=["Wind", "U10 (m/s)", "U_eff (m/s)", "Main rate (kg/h)", "Benchmark rate (kg/h)", "True rate (kg/h)"],
                empty="No wind scenarios.")
    with pl.cell(1, 14, width=12, height=2):
        pl.text("On 20 held-out synthetic scenes of 8 t/h the multi-pass rate lies 9 % to 17 % above the truth, and the single-pass benchmark lies 36 % below to 75 % above it. A wind error of 50 % moves the rate by 50 %.")


def _study_rows(first_seed: int, seeds: int, rates: list[float], z_threshold: float) -> Iterator[tuple]:
    import numpy as np

    import leak_watch as lw

    rows = []
    total = seeds * len(rates)
    for number, r in enumerate(lw.study(range(first_seed, first_seed + seeds), rates, z_threshold), 1):
        rows.append(r)
        e1 = 100 * (r["MBMP"] / r["true_kg_h"] - 1)
        e2 = 100 * (r["MBSP"] / r["true_kg_h"] - 1)
        yield "scene", f"seed {r['seed']}", float(r["seed"]), r["true_kg_h"], _num(r["MBMP"]), _num(e1), _num(r["MBSP"]), _num(e2), ""
        yield "progress", "", float(number), float(total), 0.0, 0.0, 0.0, 0.0, f"Scene {number} of {total}."
    for rate in rates:
        part = [r for r in rows if r["true_kg_h"] == rate]
        for name in ("MBMP", "MBSP"):
            err = np.array([100 * (r[name] / rate - 1) for r in part])
            found = err[np.isfinite(err)]
            if found.size:
                yield ("summary", name, rate, float(found.size), float(len(part)), _num(np.mean(np.abs(found))), _num(found.min()), _num(found.max()),
                       f"mean error {np.mean(found):+.0f} %")
            else:
                yield "summary", name, rate, 0.0, float(len(part)), math.nan, math.nan, math.nan, "no plume found"


@workflow.output_stream
async def rate_study(first_seed: int = 1, seeds: int = 20, rates_kg_h: str = "2000, 4000, 8000, 16000", z_threshold: float = 2.5) -> Row:
    """Score the multi-pass retrieval and the single-pass benchmark on synthetic scenes of new seeds.

    The original tuned its mask threshold on seed 0, so the seeds from 1 up act as held-out scenes. The wind and the sensitivity are the true ones, so the error comes from the retrieval and the mask. ``rates_kg_h`` is a list of true rates separated by commas.

    - ``("scene", label, seed, true rate, MBMP rate, MBMP error %, MBSP rate, MBSP error %, "")``
    - ``("progress", "", scenes done, scenes, 0, 0, 0, 0, message)``
    - ``("summary", method, true rate, scenes with a plume, scenes, mean abs error %, min error %, max error %, note)``
    """
    import leak_watch as lw

    lw.check_range("first_seed", first_seed, 0, 2**31 - 1000)
    lw.check_range("seeds", seeds, 1, 200)
    lw.check_range("z_threshold", z_threshold, 1.0, 10.0)
    try:
        rates = [float(v) for v in rates_kg_h.replace(";", ",").split(",") if v.strip()]
    except ValueError:
        raise ValueError(f"rates_kg_h must be numbers separated by commas, such as 4000, 8000, not {rates_kg_h!r}.") from None
    if not 1 <= len(rates) <= 10:
        raise ValueError(f"rates_kg_h must name between 1 and 10 rates, not {len(rates)}.")
    for rate in rates:
        lw.check_range("A rate of rates_kg_h", rate, 100.0, 200000.0)
    if seeds * len(rates) > 400:
        raise ValueError(f"The study would run {seeds * len(rates)} scenes. Keep seeds times rates at 400 or fewer.")
    async for row in _from_thread(_study_rows(int(first_seed), int(seeds), rates, float(z_threshold))):
        yield row


@workflow.result(rate_study, title="Held-out rate study", columns=12)
def study_report(run):
    import perdlit as pl

    with pl.cell(1, 1, width=12, height=5):
        pl.feed(run, fields=[1, 2, 3, 4, 5, 6, 7, 8], where=(0, "summary"),
                labels=["Method", "True rate (kg/h)", "Plumes found", "Scenes", "Mean abs error %", "Min error %", "Max error %", "Note"],
                empty="No summary.")
    with pl.cell(1, 6, width=12, height=6):
        pl.feed(run, fields=[1, 3, 4, 5, 6, 7], where=(0, "scene"),
                labels=["Scene", "True rate", "MBMP rate", "MBMP error %", "MBSP rate", "MBSP error %"], empty="No scenes.")


def _link_rows(table: str, assets_table: str, provider: str, max_km: float, radius_km: float, min_detections: int,
               min_span_days: int, max_angle: float) -> Iterator[tuple]:
    import leak_watch as lw

    det, assets, source = lw.detections_and_assets(table, assets_table, provider)
    yield "status", "", float(len(det)), float(0 if assets is None else len(assets)), 0.0, 0.0, 0.0, "", f"Read {source}."
    det, src = lw.link(det, assets, max_km, radius_km, int(min_detections), int(min_span_days), max_angle)
    for s in src.itertuples(index=False):
        yield ("source", str(s.source_id), _num(s.lon), _num(s.lat), _num(s.median_rate_kg_h), _num(s.asset_distance_km),
               float(s.detections), "" if s.asset_id is None else str(s.asset_id),
               f"{'persistent' if s.persistent else 'occasional'}, {int(s.providers)} providers, {int(s.span_days)} days")
    for d in det.itertuples(index=False):
        when = "" if str(d.time) in ("NaT", "nan", "None") else str(d.time)[:19]
        yield ("detection", str(d.detection_id), _num(d.lon), _num(d.lat), _num(d.rate_kg_h), _num(d.asset_distance_km), 0.0,
               "" if d.asset_id is None else str(d.asset_id), f"{d.provider} {when}".strip())
    linked = int(det["asset_id"].notna().sum())
    yield "summary", "", float(len(det)), float(linked), float(len(src)), float(src["persistent"].sum()) if len(src) else 0.0, 0.0, "", (
        f"{linked} of {len(det)} detections linked to an asset, {len(src)} sources.")


@workflow.output_stream
async def link_sources(
    table: str = "",
    assets_table: str = "",
    provider: str = "user",
    max_km: float = 1.0,
    radius_km: float = 1.0,
    min_detections: int = 3,
    min_span_days: int = 14,
    max_angle: float = 60.0,
    data: WorkflowData = None,
    assets: WorkflowData = None,
) -> LinkRow:
    """Link methane detections to facilities and cluster repeated detections into persistent sources.

    ``table`` is CSV text of detections with longitude and latitude columns, and optional time, rate (kg/h or t/h, such as ``emission_t_h``) and ``wind_from_deg`` columns. Common column names of Carbon Mapper, IMEO, EMIT and GHGSat exports are found. ``assets_table`` is CSV text with ``asset_id``, ``lon`` and ``lat``. With both empty the operation uses the synthetic detections of two providers and the four assets of the original. ``data`` and ``assets`` are JSON files from PERD's file manager and take the place of the two tables.

    A detection goes to the nearest asset within ``max_km``. With a wind direction the asset must also lie upwind within ``max_angle`` degrees. Detections within ``radius_km`` form a source, which counts as persistent with ``min_detections`` or more over ``min_span_days`` or more.

    - ``("status", "", detections, assets, 0, 0, 0, "", message)``
    - ``("source", id, lon, lat, median rate kg/h, asset distance km, detections, asset id, note)``
    - ``("detection", id, lon, lat, rate kg/h, asset distance km, 0, asset id, provider and time)``
    - ``("summary", "", detections, linked, sources, persistent sources, 0, "", message)``
    """
    import leak_watch as lw

    table = await asyncio.to_thread(table_of, table, data)
    assets_table = await asyncio.to_thread(table_of, assets_table, assets)
    lw.check_range("max_km", max_km, 0.01, 100.0)
    lw.check_range("radius_km", radius_km, 0.01, 100.0)
    lw.check_range("min_detections", min_detections, 1, 10000)
    lw.check_range("min_span_days", min_span_days, 0, 100000)
    lw.check_range("max_angle", max_angle, 1.0, 180.0)
    async for row in _from_thread(_link_rows(table, assets_table, provider, max_km, radius_km, min_detections, min_span_days, max_angle)):
        yield row


@workflow.unary
def sensitivity(latitude: float = 31.9, day_of_year: int = 196, view_zenith_deg: float = 5.0, satellite: str = "S2A") -> float:
    """Approximate MBSP sensitivity per mol/m² at the Sentinel-2 overpass, scaled from Varon et al. (2021) by the air-mass factor.

    It is a starting value for screening, without aerosols, water vapour or terrain height. ``satellite`` is S2A or S2B. Solar zenith angles of 75 degrees or more are refused.
    """
    import leak_watch as lw

    lw.check_range("latitude", latitude, -90.0, 90.0)
    lw.check_range("day_of_year", day_of_year, 1, 366)
    lw.check_range("view_zenith_deg", view_zenith_deg, 0.0, 60.0)
    if satellite not in ("S2A", "S2B"):
        raise ValueError(f"satellite is S2A or S2B, not {satellite!r}. Sentinel-2C has no published reference value.")
    return float(lw.sensitivity_for(latitude, int(day_of_year), view_zenith_deg, satellite)[1])


@workflow.input_stream
async def plume_from_pixels(
    pixels: WorkflowStreamInput[int, int, float, float, float, float],
    sensitivity: float = 0.04,
    pixel_m: float = 20.0,
    u10_m_s: float = 4.0,
    ueff_slope: float = 0.33,
    ueff_intercept: float = 0.45,
    z_threshold: float = 2.5,
    min_pixels: int = 10,
    source_row: int = -1,
    source_col: int = -1,
) -> str:
    """Plume estimate from a stream of pixels ``(row, col, b11, b12, b11_ref, b12_ref)``, as JSON text.

    The reference bands may be NaN throughout, and only the single-pass retrieval then runs. The defaults are the effective wind of Varon et al. (2021) and a sensitivity of 0.04 per mol/m², a typical value for mid-latitude summer. The result names the method, the rate in kg/h, the rates for low and high winds, the IME, the mask size and the axis bearing of the plume.
    """
    import leak_watch as lw

    _check_calibration(sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept, z_threshold, min_pixels, 0.5)
    rows = []
    async for item in pixels:
        values = tuple(item) if isinstance(item, (tuple, list)) else (item,)
        if len(values) != 6:
            raise ValueError(f"A pixel needs 6 values (row, col, b11, b12, b11_ref, b12_ref), and pixel {len(rows) + 1} has {len(values)}.")
        rows.append(values)
        if len(rows) > lw.MAX_PIXELS:
            raise ValueError(f"The stream holds more than {lw.MAX_PIXELS:,} pixels. Cut the scene to the site.")
    source_rc = None if source_row < 0 or source_col < 0 else (int(source_row), int(source_col))

    def work() -> str:
        bands = lw.bands_from_rows(rows, "the stream")
        out = []
        for m in lw.estimate(bands, sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept, z_threshold, int(min_pixels), source_rc):
            w = lw.wind_rates(m, u10_m_s, ueff_slope, ueff_intercept)
            out.append({
                "method": m.name,
                "rate_kg_h": None if not math.isfinite(m.rate_kg_h) else round(m.rate_kg_h, 1),
                "rate_low_wind_kg_h": None if not math.isfinite(w["low"][2]) else round(w["low"][2], 1),
                "rate_high_wind_kg_h": None if not math.isfinite(w["high"][2]) else round(w["high"][2], 1),
                "ime_kg": round(m.ime_kg, 2),
                "mask_pixels": m.n_pixels,
                "bearing_deg": None if not math.isfinite(m.bearing_deg) else round(m.bearing_deg, 1),
            })
        return json.dumps({"rows": bands.shape[0], "cols": bands.shape[1], "multipass": bands.multipass, "estimates": out})

    return await asyncio.to_thread(work)


@workflow.bi_di
async def attribute_stream(
    detections: WorkflowStreamInput[float, float, float],
    assets_json: str = "",
    max_km: float = 2.0,
    max_angle: float = 60.0,
) -> WorkflowStreamOutput[float, float, str, float, bool]:
    """Link a live stream of detections ``(lon, lat, wind from degrees)`` to the nearest upwind facility.

    ``assets_json`` is JSON text of a list of records with ``asset_id``, ``lon`` and ``lat``. Empty, it stands for the four synthetic assets of the original. A NaN wind direction skips the upwind check. The answers are ``(lon, lat, asset id, distance km, upwind checked)``, with an empty asset id when no asset lies within ``max_km``.
    """
    import pandas as pd

    import leak_watch as lw

    lw.check_range("max_km", max_km, 0.01, 100.0)
    lw.check_range("max_angle", max_angle, 1.0, 180.0)
    if assets_json.strip():
        try:
            records = json.loads(assets_json)
        except ValueError as error:
            raise ValueError(f"assets_json is not valid JSON: {error}") from None
        if not isinstance(records, list) or not all(isinstance(r, dict) for r in records):
            raise ValueError("assets_json must be a list of records such as [{\"asset_id\": \"WP-01\", \"lon\": 5.95, \"lat\": 31.8}].")
        table = pd.DataFrame(records)
        missing = [c for c in ("asset_id", "lon", "lat") if c not in table.columns]
        if missing:
            raise ValueError(f"The records of assets_json lack {', '.join(missing)}.")
        table["lon"] = pd.to_numeric(table["lon"], errors="coerce")
        table["lat"] = pd.to_numeric(table["lat"], errors="coerce")
        table = table.dropna(subset=["lon", "lat"]).reset_index(drop=True)
    else:
        table = lw.synthetic.detections_table()[2]
    async for item in detections:
        values = tuple(item) if isinstance(item, (tuple, list)) else (item,)
        if len(values) != 3:
            raise ValueError(f"A detection needs 3 values (lon, lat, wind from degrees), and this one has {len(values)}.")
        lon, lat, wind = (_num(v) for v in values)
        if not (math.isfinite(lon) and math.isfinite(lat)):
            yield lon, lat, "", math.nan, False
            continue
        asset, km, upwind = await asyncio.to_thread(lw.nearest_upwind, lon, lat, wind, table, max_km, max_angle)
        yield lon, lat, asset, km, upwind
