# Changelog

## 2.0.0 (December 2026)

Code used for the revised catalog of Villarrica Volcano, 2023–2024.

### Corrections

- **S arrival times.** Files passed to NonLinLoc lost the leading zeros of the milliseconds of S arrivals.
- **S phases at the same sample.** When two proximal stations had an S pick at the same sample, one of them was lost.
- **Distal S phases.** The S search at a distal station could take a pick of another station.
- **Amplitude criterion at distal stations.** The amplitude is now compared with the minimum amplitude of the proximal
  stations. It was compared with the first station of the list.
- **Detection threshold.** The threshold is now set explicitly (`MIN_P_PROB`, `MIN_S_PROB`; 0.4 in the article).
  Version 1 used the default of PhaseNet, 0.3.
- **Local magnitude.** The amplitude window starts at the P arrival of each station and its length is three times the
  S–P time. It was 122 s for all events.
- **Waveform download.** Repeated packets and packets with mixed byte order are detected and corrected.
- **NonLinLoc.** The random seed is fixed, so a run can be repeated with the same result.

### Added

- `process_period.py`: processing of long periods in blocks, with a margin of 64 s, and results in SQLite.
- `select_catalog.py` and `match_catalogs.py`: selection criteria and one-to-one matching of the article.
- `paper_tests/`: sensitivity tests and frequency index.
- `phasenet_server.py`: keeps the PhaseNet model in memory.
- Option `--waveforms`, to use local miniSEED files.

### Changed

- The working files of each volcano are now in `data/<volcano>/`.
- The parameters of `.env.example` are those of the article. In the example, LIM is now a distal station.
- `lib/NLL.py`, which was not used, was removed.

## 1.0.0 (July 2026)

First public version, https://doi.org/10.5281/zenodo.21250179
