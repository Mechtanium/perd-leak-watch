r"""Methane plumes in Sentinel-2 bands, their emission rate and the facilities behind them, as plain functions.

This module wraps the library ``leakwatch`` of Michele Vittorio in ``src/`` and adds the pieces that a PERD workflow needs. It runs without PERD. The workflow in ``workflow.py`` and the page in ``page.py`` call it.

The main steps are these.

1. Read band 11 and band 12 of a target scene, and of a plume-free reference scene if there is one, as a grid of pixels.
2. Compute the multi-pass signal (MBMP) and, as a benchmark, the single-pass signal (MBSP) of Varon et al. (2021).
3. Convert the signal to a methane column enhancement with a radiative-transfer sensitivity.
4. Find the plume mask and estimate the source rate with the integrated mass enhancement (IME) of Varon et al. (2018).
5. Repeat the estimate for low, central and high winds.
6. Link detections to facilities and cluster repeated detections into persistent sources.

The source rate is

.. math::

    Q = \frac{U_\mathrm{eff} \, \mathrm{IME}}{L}, \qquad U_\mathrm{eff} = a \, U_{10} + b

where:

- :math:`Q` is the source rate in kg/s, reported in kg/h
- :math:`\mathrm{IME}` is the methane mass in the plume mask in kg
- :math:`L` is the square root of the mask area in m
- :math:`U_{10}` is the wind speed at 10 m in m/s
- :math:`a` and :math:`b` are the coefficients of the effective wind, 0.33 and 0.45 m/s for Sentinel-2 after Varon et al. (2021)
"""

from __future__ import annotations

import base64
import math
import struct
import zlib
from dataclasses import dataclass
from typing import Any, Iterable, Iterator

import numpy as np

from src.leakwatch import synthetic
from src.leakwatch.attribution import attribute, persistent_sources
from src.leakwatch.calibration import UEFF_S2_VARON2021, s2_sensitivity, solar_zenith, wind_scenarios
from src.leakwatch.detections import combine, normalize
from src.leakwatch.methane_s2 import column_enhancement, ime_source_rate, mbmp, mbsp, plume_axis_bearing, plume_mask

#: The most pixels of a scene, 1,000 by 1,000 pixels or 20 km by 20 km at 20 m.
MAX_PIXELS = 1_000_000
#: The fields of a pixel record, with the two reference bands optional.
BAND_FIELDS = ("row", "col", "b11", "b12", "b11_ref", "b12_ref")
#: The illustrative calibration of the synthetic scene of the original. It holds for that scene alone.
SYNTHETIC_CALIBRATION = {"sensitivity": 0.4, "pixel_m": 20.0, "u10_m_s": 3.0, "ueff_slope": 1.0, "ueff_intercept": 0.0}


@dataclass
class Bands:
    """Four band grids of one site. The reference bands are None for a single scene."""

    b11: np.ndarray
    b12: np.ndarray
    b11_ref: np.ndarray | None = None
    b12_ref: np.ndarray | None = None
    source: str = ""

    @property
    def shape(self) -> tuple[int, int]:
        return self.b11.shape

    @property
    def multipass(self) -> bool:
        return self.b11_ref is not None and self.b12_ref is not None


@dataclass
class Method:
    """The plume estimate of one retrieval."""

    name: str
    rate_kg_h: float
    ime_kg: float
    length_m: float
    u_eff_m_s: float
    n_pixels: int
    enhancement: np.ndarray
    mask: np.ndarray
    bearing_deg: float = math.nan


def check_range(name: str, value: Any, low: float, high: float) -> float:
    """``value`` as a float, or a ValueError that names the allowed range."""
    try:
        number = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number between {low} and {high}, not {value!r}.") from None
    if not (math.isfinite(number) and low <= number <= high):
        raise ValueError(f"{name} must lie between {low} and {high}, not {value}.")
    return number


# ----------------------------------------------------------------- band grids
def _number(value: Any) -> float:
    if value is None or isinstance(value, bool):
        return math.nan
    try:
        number = float(value)
    except (TypeError, ValueError):
        return math.nan
    return number if math.isfinite(number) else math.nan


def grid_from_rows(rows: Iterable[tuple], fields: tuple[str, ...], name: str = "the file", max_pixels: int = MAX_PIXELS) -> dict[str, np.ndarray]:
    """Grids of the value fields from records ``(row, col, value, ...)``, with NaN where a pixel is missing.

    Rows and columns count from 0. A ValueError names the first record that is wrong and the reason.
    """
    width = len(fields)
    chunks: list[np.ndarray] = []
    buffer: list[tuple] = []
    count = 0

    def flush() -> None:
        if buffer:
            chunks.append(np.asarray(buffer, float).reshape(len(buffer), width))
            buffer.clear()

    for number, record in enumerate(rows, 1):
        if count >= max_pixels:
            raise ValueError(f"{name} holds more than {max_pixels:,} pixels. Cut the scene to the site, 1,000 by 1,000 pixels at most.")
        if len(record) != width:
            raise ValueError(f"Record {number} of {name} has {len(record)} values, and a pixel needs {width}: {', '.join(fields)}.")
        r, c = record[0], record[1]
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and float(v).is_integer() and v >= 0 for v in (r, c)):
            raise ValueError(f"Record {number} of {name} has row {r!r} and col {c!r}, and both must be whole numbers from 0 up.")
        buffer.append((r, c, *(_number(v) for v in record[2:])))
        count += 1
        if len(buffer) >= 65536:
            flush()
    flush()
    if not count:
        raise ValueError(f"{name} holds no pixels.")
    table = np.concatenate(chunks)
    del chunks
    rr = table[:, 0].astype(np.int64)
    cc = table[:, 1].astype(np.int64)
    ny, nx = int(rr.max()) + 1, int(cc.max()) + 1
    if ny * nx > max_pixels:
        raise ValueError(f"{name} spans {ny} rows by {nx} columns, more than {max_pixels:,} pixels. Cut the scene to the site.")
    if min(ny, nx) < 16:
        raise ValueError(f"{name} spans {ny} rows by {nx} columns, and the plume mask needs at least 16 by 16 pixels.")
    flat = rr * nx + cc
    if np.unique(flat).size < flat.size:
        dup = int(np.argmax(np.bincount(flat) > 1))
        raise ValueError(f"{name} holds the pixel at row {dup // nx}, col {dup % nx} more than once.")
    out = {}
    for k, field in enumerate(fields[2:]):
        grid = np.full((ny, nx), np.nan)
        grid[rr, cc] = table[:, k + 2]
        out[field] = grid
    return out


def bands_from_rows(rows: Iterable[tuple], name: str = "the file", max_pixels: int = MAX_PIXELS) -> Bands:
    """Bands from records ``(row, col, b11, b12, b11_ref, b12_ref)`` of top-of-atmosphere reflectance.

    The reference bands may be None throughout, and the estimate then falls back to the single scene.
    """
    g = grid_from_rows(rows, BAND_FIELDS, name, max_pixels)
    for band in ("b11", "b12"):
        valid = np.isfinite(g[band])
        if valid.mean() < 0.5:
            raise ValueError(f"{band} of {name} is missing on {100 * (1 - valid.mean()):.0f} % of the grid. A scene needs it on at least half of the pixels.")
        if np.any(g[band][valid] < 0) or np.nanmax(g[band]) > 2:
            raise ValueError(f"{band} of {name} holds values outside 0 to 2. Give reflectance, such as 0.25, not digital numbers. Divide Sentinel-2 L1C values by 10,000.")
    has_ref = [np.isfinite(g[b]).mean() >= 0.5 for b in ("b11_ref", "b12_ref")]
    if any(has_ref) and not all(has_ref):
        raise ValueError(f"{name} has only one of the reference bands b11_ref and b12_ref on half of the pixels. Give both, or neither.")
    if all(has_ref):
        for band in ("b11_ref", "b12_ref"):
            v = g[band][np.isfinite(g[band])]
            if np.any(v < 0) or v.max() > 2:
                raise ValueError(f"{band} of {name} holds values outside 0 to 2. Give reflectance, not digital numbers.")
        return Bands(g["b11"], g["b12"], g["b11_ref"], g["b12_ref"], source=name)
    return Bands(g["b11"], g["b12"], source=name)


def synthetic_bands(seed: int = 0, rate_kg_h: float = 8000.0, wind_to_deg: float = 60.0) -> tuple[Bands, dict]:
    """The synthetic scene of the original with a plume of known rate, and its truth.

    The plume was built with an effective wind of 3 m/s, and the sensitivity of the scene is 0.4 per mol/m².
    """
    s = synthetic.methane_scene(rate_kg_h=rate_kg_h, wind_to_deg=wind_to_deg, seed=seed)
    truth = {"rate_kg_h": rate_kg_h, "source_rc": s["source_rc"], "true_ime_kg": s["true_ime_kg"], "wind_to_deg": wind_to_deg}
    return Bands(s["b11"], s["b12"], s["b11_ref"], s["b12_ref"], source=f"synthetic scene, seed {seed}"), truth


def bands_as_records(bands: Bands) -> list[dict]:
    """Bands as the records of a JSON file for PERD's file manager."""
    out = []
    ny, nx = bands.shape
    for r in range(ny):
        for c in range(nx):
            rec: dict[str, Any] = {"row": r, "col": c, "b11": round(float(bands.b11[r, c]), 6), "b12": round(float(bands.b12[r, c]), 6)}
            if bands.multipass:
                rec["b11_ref"] = round(float(bands.b11_ref[r, c]), 6)
                rec["b12_ref"] = round(float(bands.b12_ref[r, c]), 6)
            out.append(rec)
    return out


# -------------------------------------------------------------------- plumes
def retrieve(bands: Bands, method: str, sensitivity: float, pixel_m: float, u10_m_s: float, ueff_slope: float,
             ueff_intercept: float, z_threshold: float = 2.5, min_pixels: int = 10, source_rc: tuple | None = None) -> Method:
    """The plume estimate of ``method``, ``"MBMP"`` or ``"MBSP"``, with the functions of the original."""
    if method == "MBMP":
        if not bands.multipass:
            raise ValueError("MBMP needs the reference bands b11_ref and b12_ref of a plume-free date.")
        signal = mbmp(bands.b11, bands.b12, bands.b11_ref, bands.b12_ref)
    elif method == "MBSP":
        signal = mbsp(bands.b11, bands.b12)
    else:
        raise ValueError(f"method is MBMP or MBSP, not {method!r}.")
    enh = column_enhancement(signal, sensitivity)
    mask = plume_mask(enh, z_threshold=z_threshold, min_pixels=min_pixels, source_rc=source_rc)
    est = ime_source_rate(enh, mask, pixel_m, u10_m_s, ueff_slope, ueff_intercept)
    bearing = plume_axis_bearing(mask, pixel_m)[1] if mask.sum() >= 3 else math.nan
    rate = est.rate_kg_h if est.n_pixels else math.nan
    return Method(method, rate, est.ime_kg, est.length_m, est.u_eff_m_s, est.n_pixels, enh, mask, float(bearing))


def estimate(bands: Bands, sensitivity: float, pixel_m: float, u10_m_s: float, ueff_slope: float, ueff_intercept: float,
             z_threshold: float = 2.5, min_pixels: int = 10, source_rc: tuple | None = None) -> list[Method]:
    """MBMP, if there is a reference scene, and the single-pass benchmark MBSP."""
    names = ["MBMP", "MBSP"] if bands.multipass else ["MBSP"]
    return [retrieve(bands, n, sensitivity, pixel_m, u10_m_s, ueff_slope, ueff_intercept, z_threshold, min_pixels, source_rc) for n in names]


def wind_rates(method: Method, u10_m_s: float, ueff_slope: float, ueff_intercept: float, rel_uncertainty: float = 0.5) -> dict[str, tuple[float, float, float]]:
    """``{label: (U10, U_eff, rate kg/h)}`` for a low, a central and a high wind, with the mask held fixed."""
    out = {}
    for label, u10 in wind_scenarios(u10_m_s, rel_uncertainty).items():
        u_eff = ueff_slope * u10 + ueff_intercept
        rate = u_eff * method.ime_kg / method.length_m * 3600.0 if method.length_m > 0 else math.nan
        out[label] = (float(u10), float(u_eff), float(rate))
    return out


def sensitivity_for(latitude: float, day_of_year: int, view_zenith_deg: float = 5.0, satellite: str = "S2A") -> tuple[float, float]:
    """``(solar zenith angle in degrees, sensitivity per mol/m²)`` at the Sentinel-2 overpass, scaled from Varon et al. (2021)."""
    sza = solar_zenith(latitude, int(day_of_year))
    return sza, s2_sensitivity(sza, view_zenith_deg, satellite)


def study(seeds: Iterable[int], rates_kg_h: Iterable[float], z_threshold: float = 2.5) -> Iterator[dict]:
    """The rate error of MBMP and MBSP on synthetic scenes of other seeds than the published seed 0.

    The surface, the noise and the plume change with the seed. The wind and the sensitivity are the true ones, so the error comes from the retrieval and the mask alone.
    """
    cal = SYNTHETIC_CALIBRATION
    for seed in seeds:
        for rate in rates_kg_h:
            bands, truth = synthetic_bands(int(seed), float(rate))
            row: dict[str, Any] = {"seed": int(seed), "true_kg_h": float(rate)}
            for m in estimate(bands, cal["sensitivity"], cal["pixel_m"], cal["u10_m_s"], cal["ueff_slope"], cal["ueff_intercept"],
                              z_threshold, 10, truth["source_rc"]):
                row[m.name] = m.rate_kg_h
                row[f"{m.name}_pixels"] = m.n_pixels
            yield row


def picture(enhancement: np.ndarray, mask: np.ndarray, scale: int = 0) -> str:
    """A PNG data URI of the enhancement in a blue to red scale, with the mask outlined in black.

    Blue is below the scene median, white at the median and red above it, clipped at the 99.5th percentile of the absolute values.
    """
    field = np.nan_to_num(np.asarray(enhancement, float))
    centre = np.median(field)
    span = max(float(np.percentile(np.abs(field - centre), 99.5)), 1e-12)
    t = np.clip((field - centre) / span, -1, 1)
    red = np.where(t > 0, 1.0, 1.0 + t)
    green = 1.0 - np.abs(t)
    blue = np.where(t < 0, 1.0, 1.0 - t)
    rgb = (np.stack([red, green, blue], axis=-1) * 255).astype(np.uint8)
    m = np.asarray(mask, bool)
    if m.any():
        inner = m.copy()
        inner[1:-1, 1:-1] = m[1:-1, 1:-1] & m[:-2, 1:-1] & m[2:, 1:-1] & m[1:-1, :-2] & m[1:-1, 2:]
        rgb[m & ~inner] = 0
    if not scale:
        scale = max(1, min(4, 480 // max(rgb.shape[:2])))
    rgb = rgb.repeat(scale, axis=0).repeat(scale, axis=1)
    return "data:image/png;base64," + base64.b64encode(png(rgb)).decode()


def png(rgb: np.ndarray) -> bytes:
    """An RGB array of bytes as a PNG file."""
    h, w, _ = rgb.shape
    raw = b"".join(b"\x00" + rgb[y].tobytes() for y in range(h))

    def chunk(kind: bytes, body: bytes) -> bytes:
        return struct.pack(">I", len(body)) + kind + body + struct.pack(">I", zlib.crc32(kind + body) & 0xFFFFFFFF)

    return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", struct.pack(">IIBBBBB", w, h, 8, 2, 0, 0, 0)) + chunk(b"IDAT", zlib.compress(raw, 6)) + chunk(b"IEND", b"")


# ---------------------------------------------------------------- attribution
def read_table(text: str, name: str):
    """A DataFrame from CSV text, with a ValueError that names the table."""
    import io

    import pandas as pd

    if not text.strip():
        raise ValueError(f"The {name} table is empty.")
    try:
        return pd.read_csv(io.StringIO(text), sep=None, engine="python")
    except Exception as error:  # pandas raises several kinds
        raise ValueError(f"The {name} table cannot be read as CSV: {error}") from None


def detections_and_assets(table: str, assets_table: str, provider: str = "user"):
    """Normalized detections and the asset table, or the synthetic example of the original for empty text.

    Detections need longitude and latitude columns, and may have a time, a rate in kg/h or t/h and a wind direction. Assets need ``asset_id``, ``lon`` and ``lat``.
    """
    if not table.strip():
        a, b, assets = synthetic.detections_table()
        det = combine(normalize(a, "provider_A")[0], normalize(b, "provider_B")[0])
        source = "synthetic detections of two providers"
    else:
        raw = read_table(table, "detections").reset_index(drop=True)
        det, used = normalize(raw, provider or "user")
        keep = pd_numeric(raw[used["lon"]]).between(-180, 180) & pd_numeric(raw[used["lat"]]).between(-90, 90)
        wind = next((c for c in raw.columns if str(c).lower() in ("wind_from_deg", "wind_from", "wind_direction")), None)
        det["wind_from_deg"] = pd_numeric(raw[wind])[keep].to_numpy() if wind is not None else math.nan
        if det.empty:
            raise ValueError("The detections table has no row with a longitude between -180 and 180 and a latitude between -90 and 90.")
        source = f"{len(det)} detections, columns {', '.join(f'{k}={v}' for k, v in used.items())}"
        assets = None
    if assets_table.strip():
        assets = read_table(assets_table, "assets")
        missing = [c for c in ("asset_id", "lon", "lat") if c not in assets.columns]
        if missing:
            raise ValueError(f"The assets table needs the columns asset_id, lon and lat, and lacks {', '.join(missing)}.")
        assets["lon"] = pd_numeric(assets["lon"])
        assets["lat"] = pd_numeric(assets["lat"])
        assets = assets.dropna(subset=["lon", "lat"]).reset_index(drop=True)
    return det, assets, source


def pd_numeric(series):
    import pandas as pd

    return pd.to_numeric(series, errors="coerce")


def link(det, assets, max_km: float = 1.0, radius_km: float = 1.0, min_detections: int = 3, min_span_days: int = 14, max_angle: float = 60.0):
    """Detections with their nearest upwind asset, and the persistent sources, as two DataFrames."""
    if "wind_from_deg" not in det.columns:
        det = det.assign(wind_from_deg=math.nan)
    if assets is not None and not assets.empty:
        det = attribute(det, assets, max_km=max_km, wind_from_deg="wind_from_deg", max_angle=max_angle)
    else:
        det = det.assign(asset_id=None, asset_distance_km=math.nan, upwind_ok=None)
    src = persistent_sources(det, radius_km=radius_km, min_detections=min_detections, min_span_days=min_span_days)
    if not src.empty and assets is not None and not assets.empty:
        near = attribute(src[["lon", "lat"]].reset_index(drop=True), assets, max_km=max_km)
        src = src.reset_index(drop=True).assign(asset_id=near["asset_id"], asset_distance_km=near["asset_distance_km"])
    else:
        src = src.assign(asset_id=None, asset_distance_km=math.nan)
    return det, src


def nearest_upwind(lon: float, lat: float, wind_from_deg: float, assets, max_km: float, max_angle: float) -> tuple[str, float, bool]:
    """``(asset_id, distance km, upwind checked)`` of one detection, with "" for no asset within ``max_km``."""
    import pandas as pd

    one = pd.DataFrame({"lon": [lon], "lat": [lat], "wind_from_deg": [wind_from_deg]})
    out = attribute(one, assets, max_km=max_km, wind_from_deg="wind_from_deg", max_angle=max_angle)
    asset = out["asset_id"].iat[0]
    flag = out["upwind_ok"].iat[0]
    return ("" if asset is None else str(asset)), float(out["asset_distance_km"].iat[0]), bool(flag)


__all__ = [
    "BAND_FIELDS", "Bands", "MAX_PIXELS", "Method", "SYNTHETIC_CALIBRATION", "UEFF_S2_VARON2021", "bands_as_records", "bands_from_rows",
    "check_range", "detections_and_assets", "estimate", "grid_from_rows", "link", "nearest_upwind", "picture", "retrieve",
    "sensitivity_for", "study", "synthetic_bands", "wind_rates",
]
