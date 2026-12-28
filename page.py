"""The page of the Satellite Leak Watch workflow, with the scene and the calibration on the left.

The Methane plume tab runs ``methane_plume`` and shows the rate of the multi-pass retrieval beside the single-pass benchmark. The Held-out study tab runs ``rate_study`` on synthetic scenes of new seeds. The Facilities tab runs ``link_sources``. The Sensitivity tab runs ``sensitivity`` for a place and a day.
"""

import perdlit as pl

from workflow import link_sources, methane_plume, rate_study, sensitivity

SYNTHETIC = "Synthetic scene of the original"
MINE = "My band grid"


def run_line(run: pl.Run, idle: str) -> None:
    """The state of a run in words."""
    if run.state == "running":
        pl.caption("Running. The results fill in as the answers arrive.")
    elif run.state == "error":
        pl.markdown(f"**The run failed.** `{run.error}`")
    elif run.state == "done" and run.started_at and run.finished_at:
        pl.caption(f"Finished in {run.finished_at - run.started_at:.1f} s.")
    elif run.state == "detached":
        pl.caption("The page restarted during this run. Run it again for its results.")
    else:
        pl.caption(idle)


# --------------------------------------------------------------------- sidebar
bands = None
with pl.sidebar:
    pl.header("Scene")
    source = pl.radio("Source", [SYNTHETIC, MINE], key="source")
    seed, rate = 0, 8000.0
    if source == MINE:
        bands = pl.get_data(
            "Band grid",
            type="json",
            key="bands",
            help="A list of pixel records with the fields row and col (from 0), b11 and b12 (top-of-atmosphere reflectance, such as 0.25) and, for the multi-pass retrieval, b11_ref and b12_ref of a plume-free date. 1,000,000 pixels at most. tools/bands_to_json.py in the workflow's repository makes one from NumPy or CSV grids.",
        )
    else:
        seed = pl.number_input("Scene seed", 0, 2**31 - 1, 0, 1, key="seed", help="Seed 0 is the published scene of the original.")
        rate = pl.number_input("True rate (kg/h)", 100.0, 200000.0, 8000.0, 500.0, key="rate")

    pl.header("Calibration")
    mine = source == MINE
    sens = pl.number_input(
        "Sensitivity (per mol/m²)", 0.0001, 10.0, 0.04 if mine else 0.4, 0.001, key=f"sens_{mine}",
        help="The fractional band 12 signal per mol/m² of methane. The Sensitivity tab gives a starting value for a place and a day. The synthetic scene uses 0.4.",
    )
    pixel_m = pl.number_input("Pixel size (m)", 1.0, 1000.0, 20.0, 1.0, key="pixel")
    u10 = pl.number_input("Wind speed U10 (m/s)", 0.1, 30.0, 4.0 if mine else 3.0, 0.1, key=f"u10_{mine}", help="From a reanalysis such as ERA5 for the image hour.")
    slope = pl.number_input("Effective wind slope", 0.0, 5.0, 0.33 if mine else 1.0, 0.01, key=f"slope_{mine}",
                            help="U_eff = slope × U10 + intercept. Varon et al. (2021) give 0.33 and 0.45 m/s for Sentinel-2. The synthetic scene was built with U_eff = 3 m/s, so it uses slope 1 and intercept 0.")
    intercept = pl.number_input("Effective wind intercept (m/s)", -5.0, 5.0, 0.45 if mine else 0.0, 0.01, key=f"intercept_{mine}")
    spread = pl.number_input("Wind uncertainty (fraction)", 0.0, 0.9, 0.5, 0.05, key="spread")

    pl.header("Plume mask")
    z = pl.number_input("Robust z threshold", 1.0, 10.0, 2.5, 0.1, key="z")
    min_px = pl.number_input("Smallest plume (pixels)", 1, 100000, 10, 1, key="min_px")
    src_row = pl.number_input("Source row (-1 for none)", -1, 100000, -1, 1, key="src_row")
    src_col = pl.number_input("Source column (-1 for none)", -1, 100000, -1, 1, key="src_col")

# ------------------------------------------------------------------------ page
pl.title("Satellite Leak Watch")
pl.markdown(
    "Methane absorbs light near 2,200 nm (Sentinel-2 band 12) and barely near 1,600 nm (band 11). "
    "The workflow finds a plume in the ratio of the two bands, converts it to a methane column and estimates the emission rate from the mass in the plume and the wind. "
    "The **multi-pass** retrieval subtracts a plume-free reference date and is the main method. The **single-pass** retrieval uses one date and serves as the benchmark."
)

plume_tab, study_tab, link_tab, sens_tab = pl.tabs(["Methane plume", "Held-out study", "Facilities", "Sensitivity"], key="tabs")

with plume_tab:
    ready = source != MINE or bands is not None
    if not ready:
        pl.caption("Choose a file with Band grid in the sidebar to begin.")
    run = pl.button(
        "Estimate the plume",
        callable=methane_plume,
        kwargs={
            **({} if bands is None else {"data": bands}),
            "seed": int(seed),
            "rate_kg_h": float(rate),
            "sensitivity": float(sens),
            "pixel_m": float(pixel_m),
            "u10_m_s": float(u10),
            "ueff_slope": float(slope),
            "ueff_intercept": float(intercept),
            "z_threshold": float(z),
            "min_pixels": int(min_px),
            "source_row": int(src_row),
            "source_col": int(src_col),
            "wind_uncertainty": float(spread),
        },
        key="plume",
        disabled=not ready,
    )
    run_line(run, "The synthetic scene of 160 by 160 pixels takes about one second, and a grid of 1,000 by 1,000 pixels about half a minute.")
    pl.progress(run, field=2, total=1, where=(0, "status"), label=8, key="plume_progress")

    a, b, c, d = pl.columns(4)
    a.metric("Multi-pass rate (kg/h)", run, field=2, fmt=",.0f", where=[(0, "estimate"), (1, "MBMP")])
    b.metric("Single-pass benchmark (kg/h)", run, field=2, fmt=",.0f", where=[(0, "estimate"), (1, "MBSP")])
    if source != MINE:
        c.metric("True rate (kg/h)", run, field=6, fmt=",.0f", where=(0, "grid"))
        d.metric("Multi-pass error (%)", run, field=7, fmt="+.1f", where=[(0, "estimate"), (1, "MBMP")])
    else:
        c.metric("Multi-pass mask (pixels)", run, field=6, fmt=",.0f", where=[(0, "estimate"), (1, "MBMP")])
        d.metric("Single-pass mask (pixels)", run, field=6, fmt=",.0f", where=[(0, "estimate"), (1, "MBSP")])
    pl.caption(
        "The original publishes 8.8 t/h for the true 8.0 t/h of seed 0, and this workflow gives 8,806 kg/h. "
        "On 20 held-out scenes of 8 t/h the multi-pass rate lies 9 % to 17 % above the truth, and the single-pass benchmark lies 36 % below to 75 % above it. "
        "A file without reference bands gets the single-pass retrieval alone."
    )

    a, b = pl.columns(2)
    with a:
        pl.image(run, field=8, where=[(0, "picture"), (1, "MBMP")], caption="Multi-pass column enhancement, red above the median, mask in black")
    with b:
        pl.image(run, field=8, where=[(0, "picture"), (1, "MBSP")], caption="Single-pass column enhancement, mask in black")

    pl.subheader("Rate for low, central and high winds")
    pl.feed(
        run, fields=[1, 2, 3, 4, 5], where=(0, "wind"),
        labels=["Wind", "U10 (m/s)", "U_eff (m/s)", "Main method (kg/h)", "Benchmark (kg/h)"],
        height=170, key="winds", empty="The wind scenarios appear after the estimate.",
    )
    pl.feed(
        run, fields=[1, 3, 4, 5, 6, 8], where=(0, "estimate"),
        labels=["Method", "IME (kg)", "L (m)", "U_eff (m/s)", "Mask pixels", "Note"],
        height=140, key="estimates", empty="The estimates appear after the run.",
    )
    pl.caption(
        "The rate is proportional to the effective wind, so a wind error of 50 % moves it by 50 %. "
        "Report the range, not a single number. A detection is a lead for verification, not a finding of wrongdoing."
    )

with study_tab:
    pl.markdown(
        "The original set its mask threshold on the published scene of seed 0. The study builds synthetic scenes of new seeds and several true rates, with the true wind and sensitivity, and scores both retrievals."
    )
    a, b, c = pl.columns(3)
    first_seed = a.number_input("First seed", 0, 2**31 - 1000, 1, 1, key="first_seed")
    seeds = b.number_input("Seeds", 1, 200, 20, 1, key="seeds")
    rates = c.text_input("True rates (kg/h)", "2000, 4000, 8000, 16000", key="rates")
    study = pl.button(
        "Run the study", callable=rate_study, kwargs={"first_seed": int(first_seed), "seeds": int(seeds), "rates_kg_h": rates, "z_threshold": float(z)}, key="study",
    )
    run_line(study, "A scene takes about 20 ms, so the default 80 scenes take about two seconds.")
    scenes = int(seeds) * max(1, len([r for r in rates.split(",") if r.strip()]))
    pl.progress(study, field=2, total=scenes, where=(0, "progress"), label=8, key="study_progress")
    pl.feed(
        study, fields=[1, 2, 3, 4, 5, 6, 7, 8], where=(0, "summary"),
        labels=["Method", "True rate (kg/h)", "Plumes found", "Scenes", "Mean abs error %", "Min error %", "Max error %", "Note"],
        height=280, key="summary", empty="The summary appears after the last scene.",
    )
    pl.caption(
        "The multi-pass rate is biased upward for small plumes, by about 38 % at 2 t/h and 14 % at 8 t/h, and is close to the truth at 16 t/h. "
        "The single-pass benchmark misses some plumes of 2 and 4 t/h and scatters far more. These scenes share the generator of the original, so the study checks the estimator under its own assumptions."
    )

with link_tab:
    pl.markdown("Detections from several providers are merged into one table, linked to the nearest upwind facility and clustered into sources. A source seen on many dates is far more useful to an operator than a single plume.")
    own = pl.radio("Detections", ["Synthetic detections of the original", "My files"], key="link_source")
    det_file = asset_file = None
    if own == "My files":
        a, b = pl.columns(2)
        with a:
            det_file = pl.get_data(
                "Detections", type="json", key="detections",
                help="A list of records with longitude and latitude (lon, lat or the names of Carbon Mapper, IMEO, EMIT or GHGSat exports), and optional time, emission rate in kg/h or t/h, and wind_from_deg. tools/to_json.py makes one from a CSV file.",
            )
        with b:
            asset_file = pl.get_data(
                "Facilities", type="json", key="assets",
                help="A list of records with asset_id, lon and lat in degrees, and any other fields. tools/to_json.py makes one from a CSV file.",
            )
    a, b, c = pl.columns(3)
    max_km = a.number_input("Search radius for a facility (km)", 0.01, 100.0, 1.0, 0.1, key="max_km")
    radius_km = b.number_input("Cluster radius (km)", 0.01, 100.0, 1.0, 0.1, key="radius_km")
    min_det = c.number_input("Detections of a persistent source", 1, 10000, 3, 1, key="min_det")
    link_ready = own != "My files" or det_file is not None
    links = pl.button(
        "Link detections to facilities",
        callable=link_sources,
        kwargs={
            **({} if det_file is None else {"data": det_file}),
            **({} if asset_file is None else {"assets": asset_file}),
            "max_km": float(max_km), "radius_km": float(radius_km), "min_detections": int(min_det),
        },
        key="links",
        disabled=not link_ready,
    )
    run_line(links, "The synthetic example of 127 detections takes about one second.")
    a, b, c = pl.columns(3)
    a.metric("Detections", links, field=2, fmt=",.0f", where=(0, "summary"))
    b.metric("Linked to a facility", links, field=3, fmt=",.0f", where=(0, "summary"))
    c.metric("Persistent sources", links, field=5, fmt=",.0f", where=(0, "summary"))
    pl.feed(
        links, fields=[1, 7, 4, 6, 5, 2, 3, 8], where=(0, "source"),
        labels=["Source", "Facility", "Median rate (kg/h)", "Detections", "Distance (km)", "Lon", "Lat", "Note"],
        height=220, key="sources", empty="The sources appear after the run.",
    )
    pl.feed(
        links, fields=[1, 7, 4, 5, 2, 3, 8], where=(0, "detection"),
        labels=["Detection", "Facility", "Rate (kg/h)", "Distance (km)", "Lon", "Lat", "Provider and time"],
        height=260, key="detections_feed", empty="The detections appear after the run.",
    )
    pl.caption("A link to a facility is a hypothesis until it is confirmed on site or by the operator.")

with sens_tab:
    pl.markdown("A starting value of the sensitivity for the Sentinel-2 overpass at 10:30, scaled from Varon et al. (2021) by the air-mass factor. It leaves out aerosols, water vapour and terrain height, so use it to screen and run a radiative-transfer model for reported rates.")
    a, b, c, d = pl.columns(4)
    lat = a.number_input("Latitude (degrees)", -90.0, 90.0, 31.9, 0.1, key="lat")
    doy = b.number_input("Day of the year", 1, 366, 196, 1, key="doy")
    vza = c.number_input("View zenith (degrees)", 0.0, 60.0, 5.0, 0.5, key="vza")
    sat = d.selectbox("Satellite", ["S2A", "S2B"], key="sat")
    one = pl.button("Compute the sensitivity", callable=sensitivity,
                    kwargs={"latitude": float(lat), "day_of_year": int(doy), "view_zenith_deg": float(vza), "satellite": sat}, key="sens_run")
    run_line(one, "Instant.")
    if one.state == "done" and isinstance(one.result, (int, float)):
        pl.metric("Sensitivity (per mol/m²)", round(float(one.result), 4), fmt=".4f")
    else:
        pl.metric("Sensitivity (per mol/m²)", "Not computed yet")

pl.caption(
    "Method, synthetic scenes and detections by Michele Vittorio, oil-gas-leak-watch, MIT licence. All bundled data are synthetic. No real scene has been run through this rework."
)
