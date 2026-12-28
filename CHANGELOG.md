# Changelog

## 0.1.0

- First version as a PERD workflow, built on oil-gas-leak-watch by Michele Vittorio at commit 83a24ea.
- The Sentinel-2 methane retrievals, the emission rate by integrated mass enhancement and the attribution of detections to facilities run as PERD operations, with live attribution for a stream of detections.
- The page takes band grids and detection tables from PERD's file manager as JSON lists of records. `tools/bands_to_json.py` and `tools/to_json.py` make such files.
- A held-out study scores the multi-pass retrieval and the single-pass benchmark on synthetic scenes of new seeds and several true rates.
