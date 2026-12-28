# Satellite Leak Watch

Methane plume detection in Sentinel-2 imagery, emission rates with their wind range, and attribution of detections to oil and gas facilities, as a PERD workflow. The method, the synthetic scenes and the synthetic detections come from [oil-gas-leak-watch](https://github.com/mvittorio-dev/oil-gas-leak-watch) by Michele Vittorio, released under the MIT licence. This rework adds PERD operations, a page, a reader for band grids from PERD's file manager and a held-out study of the emission rate on synthetic scenes that the original did not use.

**All bundled data are synthetic.** The workspace has no internet access, so it cannot download Sentinel-2 scenes. Bring a band grid of your own site as a JSON file, as described below. No real scene has been run through this rework.

## Method

Methane absorbs light strongly near 2,200 nm (Sentinel-2 band 12) and weakly near 1,600 nm (band 11). A large plume therefore darkens band 12 slightly relative to band 11.

- **Single pass (MBSP).** Band 12 is scaled to band 11 across the scene by least squares, and the fractional difference is the signal (Varon et al., 2021). Surfaces with an unusual ratio of the two bands also show up as methane. This retrieval serves as the benchmark.
- **Multi pass (MBMP).** The single-pass signal of a plume-free reference date is subtracted, so persistent surface patterns cancel. This is the main method.

A radiative-transfer sensitivity $s$ turns the signal $\Delta R$ into a methane column enhancement $\Omega = \Delta R / s$ in mol/m². A robust z-score of the lightly smoothed enhancement above a threshold (2.5 by default) gives the plume mask, the connected region nearest to a suspected source or the largest one. The emission rate follows from the integrated mass enhancement (Varon et al., 2018).

$$Q = \frac{U_\mathrm{eff} \, \mathrm{IME}}{L}, \qquad U_\mathrm{eff} = a \, U_{10} + b$$

where:

- $Q$ is the source rate, reported in kg/h
- $\mathrm{IME}$ is the methane mass in the mask in kg
- $L$ is the square root of the mask area in m
- $U_{10}$ is the wind speed at 10 m in m/s, from a reanalysis such as ERA5 for the image hour
- $a$ and $b$ are 0.33 and 0.45 m/s for Sentinel-2 at 20 m (Varon et al., 2021)

The rate is proportional to the effective wind, so the workflow repeats it for a low, a central and a high wind (±50 % by default). Detections from several providers are merged into one schema, linked to the nearest facility that lies upwind and clustered into persistent sources.

## Operations

| Operation | Mode | Use |
| --- | --- | --- |
| `methane_plume` | output stream | Plume mask, rate, IME and wind range with MBMP and the MBSP benchmark, and pictures of the enhancement, for the synthetic scene or a band grid |
| `rate_study` | output stream | Rate error of both retrievals on synthetic scenes of new seeds and several true rates |
| `link_sources` | output stream | Detections linked to facilities and clustered into persistent sources |
| `sensitivity` | unary | Starting value of the sensitivity for a latitude, a day of the year and a view angle |
| `plume_from_pixels` | input stream | Plume estimate from a stream of pixels, as JSON text |
| `attribute_stream` | bidirectional stream | Nearest upwind facility for a live stream of detections |

The defaults of `methane_plume` hold for the synthetic scene alone, which was built with a sensitivity of 0.4 per mol/m² and an effective wind of 3 m/s. For a real scene, take the sensitivity from `sensitivity` (about 0.04 per mol/m² for mid-latitude summer) and set the wind coefficients to 0.33 and 0.45. The page does so when **My band grid** is chosen.

## A file of your own

On the page, choose **My band grid** and press **Band grid**. The button offers the JSON files of PERD's file manager, and the operation reads the chosen one itself. A file is a list of pixel records with these fields.

| Field | Content |
| --- | --- |
| `row`, `col` | Pixel position, whole numbers from 0 |
| `b11`, `b12` | Top-of-atmosphere reflectance of bands 11 and 12, such as 0.25 (Sentinel-2 L1C values divided by 10,000) |
| `b11_ref`, `b12_ref` | The same bands on a plume-free reference date, optional |

The grid must be at least 16 by 16 pixels and at most 1,000 by 1,000 pixels, which is 20 km by 20 km at 20 m. Cut and resample both dates to the same grid before you convert them. `python tools/bands_to_json.py b11.npy b12.npy b11_ref.npy b12_ref.npy site.json` writes such a file from NumPy arrays or CSV grids. Without reference bands only the single-pass retrieval runs. The page names the first wrong record and the reason.

The **Facilities** tab takes two more files. Detections need longitude and latitude, under the names of the original (`lon`, `longitude`, `plume_longitude` and others), and may have a time, an emission rate in kg/h or t/h and a `wind_from_deg` column. Facilities need `asset_id`, `lon` and `lat` in degrees. `python tools/to_json.py table.csv` turns a CSV table into such a file.

## Results

### Reproduction

The README of the original states 8.8 t/h for the synthetic plume of a true 8.0 t/h, with the multi-pass retrieval and the correct wind. The workflow gives 8,806 kg/h with the same scene, threshold and calibration. The technical notes of the original give about 8,900 kg/h for the multi-pass and 10,700 kg/h for the single-pass retrieval at a threshold of 3.0, and the workflow gives 8,921 and 10,685 kg/h. The radar demo of the original (slick score 0.86, look-alike 0.04) and its attribution of 68, 45 and 14 detections to three facilities are reproduced as well, and its 15 tests pass.

### Held-out scenes and benchmark

The original set its threshold of 2.5 on the published scene of seed 0. The rate study builds 20 scenes for each true rate from seeds 1 to 20, with new surfaces, noise and plumes, and the true wind and sensitivity. The error therefore comes from the retrieval and the mask alone.

| True rate | Multi pass, error range | Multi pass, mean abs error | Single pass, plumes found | Single pass, error range | Single pass, mean abs error |
| --- | --- | --- | --- | --- | --- |
| 2 t/h | +23 % to +54 % | 38 % | 14 of 20 | −31 % to +519 % | 169 % |
| 4 t/h | +17 % to +35 % | 27 % | 18 of 20 | −43 % to +125 % | 30 % |
| 8 t/h | +9 % to +17 % | 14 % | 20 of 20 | −36 % to +75 % | 29 % |
| 16 t/h | −3 % to +3 % | 2 % | 20 of 20 | −8 % to +46 % | 24 % |

The multi-pass retrieval beats the single-pass benchmark at all rates and finds all plumes. It overestimates small plumes, because the mask of a faint plume is small and $L$ shrinks faster than the mass in it. The published seed 0 with +10 % is typical of 8 t/h. The synthetic scenes share the generator of the original, so the study checks the estimator under its own assumptions and does not validate it on real scenes. On real scenes the wind adds an error of the same size as its own, and Sentinel-2 detects only sources of the order of tonnes per hour over bright, homogeneous surfaces (Varon et al., 2021, Gorroño et al., 2023).

## Left out

The TROPOMI hotspot screening, the Sentinel-1 oil-slick scoring, the OGC API service and the GIS plug-ins of the original stay in the repository in `src/leakwatch` and `integrations/`, but have no PERD operations. The page of the original README is in [docs/UPSTREAM_README.md](docs/UPSTREAM_README.md), and the technical notes are in [TECHNICAL_NOTES.md](TECHNICAL_NOTES.md).

## Responsible use

A detection is a lead for verification, not a finding of wrongdoing. A link to a facility is a hypothesis until it is confirmed on site or by the operator. Publish the wind range with every rate. Commercial detections come with licence limits of their own, so check them before you publish results built on them.

## Data

All data in this repository are synthetic and generated by the code of the original, `src/leakwatch/synthetic.py`. Real Sentinel-2 imagery is free under the Copernicus licence and can be obtained through the Copernicus Data Space Ecosystem outside of PERD.

## Credits and licence

Method, synthetic data and tests by Michele Vittorio, [oil-gas-leak-watch](https://github.com/mvittorio-dev/oil-gas-leak-watch), MIT licence, copyright 2026 Michele Vittorio (see [LICENSE](LICENSE) and [CITATION.cff](CITATION.cff)). The PERD rework is released under the same licence.

## References

- Varon, D. J., et al. (2021). High-frequency monitoring of anomalous methane point sources with multispectral Sentinel-2 satellite observations. *Atmospheric Measurement Techniques*, 14(4), 2771–2785. https://doi.org/10.5194/amt-14-2771-2021
- Varon, D. J., et al. (2018). Quantifying methane point sources from fine-scale satellite observations of atmospheric methane plumes. *Atmospheric Measurement Techniques*, 11(10), 5673–5686. https://doi.org/10.5194/amt-11-5673-2018
- Gorroño, J., Varon, D. J., Irakulis-Loitxate, I., & Guanter, L. (2023). Understanding the potential of Sentinel-2 for monitoring methane point emissions. *Atmospheric Measurement Techniques*, 16(1), 89–107. https://doi.org/10.5194/amt-16-89-2023
