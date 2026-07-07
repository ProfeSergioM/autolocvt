# autolocvt

Automatic detection and location pipeline for volcano-tectonic (VT) earthquakes
using [PhaseNet](https://github.com/AI4EPS/PhaseNet) (neural-network P/S picker)
and [NonLinLoc](https://github.com/ut-beg-texnet/NonLinLoc) (probabilistic location).

A self-contained 30-minute real-waveform example is included.

## Installation

Requires **Python ≤ 3.10** (TensorFlow 2.11 constraint).

```bash
git clone <repo-url>
cd autolocvt
python3.10 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

### NonLinLoc

The only dependency not handled by pip. Build from source:

```bash
git clone https://github.com/ut-beg-texnet/NonLinLoc.git
cd NonLinLoc/src && mkdir -p bin && cmake . && make
```

Set `NLLBIN` in your `.env` to the `bin/` directory containing `Vel2Grid`,
`Grid2Time`, `NLLoc`, `LocSum`, and `Grid2GMT`.

## Example

30-minute real waveform block, Villarrica volcano (Chile), 2023-02-28.

| Field | Value |
|-------|-------|
| Network / stations | TC — VN2, MRN, VT2, TRA, PCH, LIM, KIK, CHP |
| Time window | 2023-02-28T16:10:00 – 16:40:00 UTC |
| Reference event | OVDAS auto-id 524486634, origin 2023-02-28 16:23:52.57 UTC |
| Reference hypocenter | lat −39.423327, lon −71.881055, depth 2.46 km (NLLoc, 16 phases, 8 stations) |

Waveforms are in `examples/waveform_30min/*.mseed` (standard SEED headers, real recordings).

```bash
cp .env.example .env                    # edit NLLBIN path
python aux_create_NLL_inputs.py         # build NLL travel-time grids (once)
python examples/run_example.py
```

Output (picks, locations, figures) is written to `evs/` and `results/`.

## Repository layout

| Path | Description |
|------|-------------|
| `main.py` | Pipeline entry point for a time window |
| `lib/` | Pipeline modules: waveform ingestion, PhaseNet runner, pick association, NLL wrapper, figures |
| `aux_create_NLL_inputs.py` | Builds NonLinLoc velocity grids for a given volcano/network |
| `static/` | Station/volcano metadata and velocity models |
| `invs/` | StationXML inventories for the example stations |
| `examples/` | 30-min waveform block, env file, and end-to-end script |
| `PhaseNet/` | Vendored phase picker ([AI4EPS/PhaseNet](https://github.com/AI4EPS/PhaseNet), see `PhaseNet/VENDORED_FROM.txt`) |

## License

MIT — see [LICENSE](LICENSE).

## Citation

If you use this software, cite this repository:

> Morales, S. (2025). *autolocvt*. Zenodo. https://doi.org/10.5281/zenodo.21250179

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21250179.svg)](https://doi.org/10.5281/zenodo.21250179)

If you use the example waveform data, also cite OVDAS-SERNAGEOMIN as the
original source of the seismic data.
