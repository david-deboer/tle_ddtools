# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Overview

`tle_ddtools` is a Python package for downloading Two-Line Element (TLE) satellite data (e.g. from Celestrak), converting it to a compact time-series archive in `.npz` files, merging archives, and regenerating TLE files for a chosen epoch. It uses Skyfield/sgp4 for TLE parsing and export.

## Commands

- Install (editable): `pip install -e .` (the environment is conda-managed per `.vscode/settings.json`)
- `pyproject.toml` declares no runtime dependencies. Imports need `numpy`, `astropy`, `matplotlib`, `sgp4`, `skyfield`, `requests`, `beautifulsoup4`, and `sopp` (only for `sopp_engine.py`).
- Installed CLI scripts:
  - `tle_ddupdate.py [group] [--base-path ./tle] [--base-url URL]` fetches TLEs from Celestrak into `--base-path` and saves `tle_<timestamp>.npz`. If `--base-url` does not start with `http`, it parses the local `*.tle` files instead.
  - `tle_ddconcat.py -d ./tle [-s starter.npz] [-o out.npz] [-g 'tle*.npz'] [--cleanup]` merges archives into `T<YYMMDD>_<YYMMDD>.npz`.
- There is no test suite or linter config. `convert2sky/self2sky_check.py` is a one-off script that checks the old-to-Skyfield conversion.

## Architecture

There are two data representations (see README.md). Most functions convert between them:

1. **tld** ("two-line dict"): `{satnum: {name, epoch_jd, archived, <Skyfield Satrec field names>...}}`. `tle_parser.read_tle_files()` produces it from TLE files, and `tle_parser.write_tlds_to_file()` writes it back out through `EarthSatellite_from_tld` → `sgp4.exporter.export_tle`.
2. **taz** ("TLE archive zip"): the `.npz` archive format. It holds a pickled dict saved under the key `data`: `{satID: {'S': [static fields], epoch_key: float32 array shape (2,7), ...}}`.
   - The layout is defined in `src/tle_ddtools/__init__.py`. `TAZ_S` lists the static fields and `TAZ_E` gives the per-epoch `line1`/`line2` field order. `return_ind(name)` maps a field name to its index.
   - **Epoch encoding:** float32 can't hold an MJD precisely, so each epoch is split with `epoch_to_tuple` (`modf(mjd * EPOCH_FACTOR)`, where `EPOCH_FACTOR=100`). The integer part becomes the dict key and the fractional part is stored as `epochmodf`. The archive (download) time is split the same way into `arcmjdf` + `arcmodf`. Reconstruct with `tuple_to_epoch` / `get_times(key, entry)`, which returns `(tle_epoch_mjd, archived_mjd)`.
   - Conversions: `tle_parser.tlds_to_taz()` and `tle_parser.taz_to_tld(satz, epoch_key, satID)`.
   - I/O: `tle_utils.savedataz()` and `tle_utils.readdataz()`. `readdataz` returns `{'lim': (min_archived_dt, max_archived_dt), 'data': ...}`, so callers must use `['data']`.

Modules:
- `updatetle.py`: scrapes the Celestrak index page with BeautifulSoup, downloads each group (skipping debris and cesium), and returns taz data.
- `tle_concat.py`: `concatz()` merges taz files per satID/epoch key; later files win. It also contains the `Analysis` class for summary plots.
- `tle_gen.py`: `tle_file_from_epoch()` picks each satellite's entry whose *archived* time is closest to a target date and writes a `.tle` file.
- `sopp_engine.py`: a wrapper around the SOPP library that computes satellite tracks over HCRO. Facility coordinates are hard-coded.

## Gotchas

- `read_tle_files(format='csv')` raises `ValueError("CSV format not implemented")`, but `updatetle_web` defaults to `format='csv'`.
- The `satID` branch of `tlds_to_taz` references an undefined `sats` variable.
- `scripts/tle_ddupdate.py` is described in its own docstring as messy. Only `--archived now` works.
- `arc/` holds old, superseded parser code, and `build/` is setuptools output. Neither is part of the package.
- Large `.npz` archives live in the repo root and `convert2sky/` and are untracked. Don't commit them.
