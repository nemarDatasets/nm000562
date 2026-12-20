# Conversion code

## Files

- `convert_to_bids.py`: converts the figshare release (28319411) to BIDS iEEG. Modes: `convert <PARADIGM>` and `finalize`.
- `bids_common_figshare.py`: helpers for the figshare conversion (EDF/annotation parsing, sidecar and README writers, report writer).
- `bids_common.py`: TSV/JSON writers and the BrainVision header writer used by the helpers above.
- `nsx_fix.py`: NSx reader that skips empty data packets, plus the per-recording signal sanity check.
- `conversion_report.json`: per-file source checksums, date-normalisation counts, and round-trip results.
- `PATHS.md`: the placeholders to set before re-running the scripts.

Imports: `convert_to_bids.py` imports `bids_common_figshare`, which imports `bids_common`. `nsx_fix.py` is standalone. All imports resolve to these files, the Python standard library, or the third-party packages `numpy`, `mne`, and `h5py`.

The scripts read their working directory from the environment variable `R` (see `PATHS.md`). They were not edited for this release beyond renaming and removing campaign labels.
