# autolocvt

Automatic detection and location of volcano-tectonic (VT) earthquakes with
[PhaseNet](https://github.com/AI4EPS/PhaseNet) (P and S picks), MeanShift (association)
and [NonLinLoc](https://github.com/ut-beg-texnet/NonLinLoc) (probabilistic location).

Version 2.0.0 is the code used for the catalog of Villarrica Volcano (January 2023 to December 2024)
in the article cited below. [CHANGELOG.md](CHANGELOG.md) lists the corrections with respect to version 1.

The repository includes a 30-minute example with real waveforms.

## Installation

Linux, Python 3.9 or 3.10 (TensorFlow 2.11 constraint).

```bash
python3.10 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

NonLinLoc is the only dependency that pip does not install. The article used version 7.1.05.

```bash
git clone https://github.com/ut-beg-texnet/NonLinLoc.git
cd NonLinLoc/src && mkdir -p bin && cmake . && make
```

Set `NLLBIN` in `.env` to the `bin/` folder with `Vel2Grid`, `Grid2Time`, `NLLoc`, `LocSum` and `Grid2GMT`.

## Example

Villarrica Volcano, 2023-02-28, 16:10 to 16:40 UTC. Network TC: seven proximal stations (KIK, PCH, VN2, TRA, VT2,
CHP, MRN) and one distal station (LIM).

```bash
cp .env.example .env                    # set NLLBIN
python aux_create_NLL_inputs.py         # travel-time grids, once
python examples/run_example.py
```

The example takes one to two minutes on a desktop computer. Expected result: 18 detected events, 13 of them located.
The largest event (ML 2.8) should be located within a few hundred meters of the reference location, which was
obtained at OVDAS with the operational version of the workflow:

| | Origin time (UTC) | Latitude | Longitude | Depth (km b.s.l.) |
|---|---|---|---|---|
| Reference | 2023-02-28 16:23:52.57 | −39.4233 | −71.8811 | 2.46 |
| This example | 2023-02-28 16:23:52.51 | −39.4245 | −71.8814 | 2.66 |

The locations differ slightly from the catalog of the article, which used more stations and 60-minute blocks.

Results are written to `data/Villarrica/evs/`: phases (`evs_detect`, pickled tables), waveforms (`evs_waves`),
locations (`evs_quakeml`), location clouds (`evs_scat`) and figures (`evs_fig`).

## Processing your own data

1. Set the volcano, the stations and the parameters in `.env`. The file `.env.example` has the values of the article.
2. Add your stations to `static/estaciones-scnl.json`, one entry per component, and one StationXML file per station
   to `invs/`. The inventories are used only for amplitudes and magnitudes. Station codes have an `S` in front of the
   site code (`SVN2` for `VN2`).
3. Add your volcano to `static/volcanes.json` and its velocity model to `static/<volcano>_VelMod.txt`.
4. Run `python aux_create_NLL_inputs.py` again after changing stations, velocity model or grid.
5. Provide the waveforms in one of two ways:
   - a folder with `<station>.mseed` files, with the option `--waveforms`;
   - an Earthworm or Winston wave server: set `PORT` in `.env` and add the fields `server` and `historico`
     (host names of the real-time and archive servers) to the entries of `static/estaciones-scnl.json`.
     Host names are not included in this repository.

```bash
# one time window
python main.py --ini 2023-02-28T16:10:00 --fin 2023-02-28T16:40:00 --waveforms examples/waveform_30min

# a period, as in the article: 60-minute blocks with 64 s of extra data on each side
python process_period.py --label run1 --ini 2023-01-01T00:00:00 --fin 2025-01-01T00:00:00

# selection criteria of the article, and comparison with a reference catalog
python select_catalog.py --label run1 --out catalog.csv
python match_catalogs.py --label run1 --reference manual.csv
```

`phasenet_server.py` loads the PhaseNet model once and keeps it in memory. To use it in long runs, start it in another
terminal and set `PHASENET_SERVER=True`.

## What the results mean

The workflow detects impulsive P and S arrivals. It does not classify the event. The article supports only the events
that have a location and pass the selection criteria of `select_catalog.py`. A detection without a location is not a
confirmed earthquake.

## Repository layout

| Path | Description |
|------|-------------|
| `main.py` | One time window |
| `process_period.py` | A period, in blocks, with the results in SQLite (tables described in `lib/base_local.py`) |
| `select_catalog.py` | Selection criteria of the article |
| `match_catalogs.py` | One-to-one matching with a reference catalog |
| `paper_tests/sensitivity.py` | Parameter sensitivity, EQTransformer and PyOcto |
| `paper_tests/frequency_index.py` | Frequency index of a list of events |
| `aux_create_NLL_inputs.py` | NonLinLoc travel-time grids |
| `lib/` | Modules of the workflow |
| `static/`, `invs/` | Metadata, velocity model and instrument responses of the example |
| `examples/` | 30-minute block of waveforms and example program |
| `PhaseNet/` | Copy of PhaseNet (see `PhaseNet/VENDORED_FROM.txt`) |

## Not included

The continuous waveforms, the manual catalog and the automatic catalog of the article belong to the Observatorio
Volcanológico de Los Andes del Sur (OVDAS-SERNAGEOMIN) and are not part of this repository. The metadata cover only the
eight stations of the example.

## License

MIT, see [LICENSE](LICENSE). PhaseNet has its own license, in `PhaseNet/LICENSE`.

## Citation

> Morales Méndez, S. (2026). *autolocvt* (version 2.0.0) [software]. Zenodo.

Each version has its own DOI. The [Zenodo record](https://doi.org/10.5281/zenodo.21250179) lists all versions; use the
DOI of the version you ran.

If you use the example waveforms, also cite OVDAS-SERNAGEOMIN as the source of the data.
