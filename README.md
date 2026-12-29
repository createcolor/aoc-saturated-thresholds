# aoc-saturated-thresholds

Data and code for

> *Extending colour discrimination measurements to saturated colours with an acousto-optic colorimeter.*
> Behavior Research Methods (citation to be added).

The package contains the threshold measurements of the study and a script that recomputes Tables 2–5 of the paper from them:

| Table | Content |
|---|---|
| 2 | Differences between the thresholds on the AOC and on the display (NRMSE, STRESS) |
| 3 | Agreement with published data at the standard centres (STRESS) |
| 4 | Intra- and interobserver variability |
| 5 | Uniformity of colour-difference metrics at threshold (STRESS) |

## Quick start

Python 3.12 was used.

```bash
pip install -r requirements.txt
python fetch_published_data.py        # only needed for Table 3
python reproduce_tables.py --check
```

`reproduce_tables.py` writes `output/table2.csv` to `output/table5.csv` and `output/tables.md`, and prints the tables. With `--check` it also compares every printed value with the values in the paper (`expected/`) and reports `matches the paper` or lists the differences. The run takes a few seconds.

Table 3 compares our thresholds with the data of Gladilin et al. (2025) and Witt (1999). These are not included here, because the repository they come from states no licence. `fetch_published_data.py` downloads them from the public repository of Gladilin et al. (https://github.com/iitpvisionlab/StrictSubstitutionColorimetry) into `data/published/`. It also checks that their content is the same as that of the copies used for the paper. Without them, Table 3 is skipped and Tables 2, 4 and 5 are still computed.

## Contents

| File | Content |
|---|---|
| `data/thresholds.csv` | All threshold settings of the five observers (described below) |
| `data/aoc_primaries.csv` | The four AOC primaries at each standard centre: wavelength and drive level at the centre |
| `data/aoc_primary_spectra.csv` | Measured spectrum of each of these primaries per unit of drive |
| `data/published_sources.json` | Download addresses and content fingerprints of the published data |
| `analysis.py` | Data loading, ellipse fit, NRMSE and STRESS (Eq. 1), the colour-difference metrics, and the conversion of the standard centres to the CIE 2015 2° observer |
| `reproduce_tables.py` | Tables 2–5 |
| `fetch_published_data.py` | Downloads the published data for Table 3 |
| `expected/` | The values printed in Tables 2–5 of the paper |

## Threshold data

`data/thresholds.csv` has one row per setting, 2,990 in all: 1,991 on the AOC (five observers, ten centres, eight directions, usually five settings) and 999 on the display (the same observers at the five standard centres).

| Column | Meaning |
|---|---|
| `device` | `aoc` = acousto-optic colorimeter, `display` = EIZO CG245W display |
| `centre` | Colour centre. Standard: `white` (called Grey in the paper), `red`, `yellow`, `green`, `blue`. Saturated: `sat_green`, `sat_cyan`, `sat_violet_blue`, `sat_purple`, `sat_bright_red` |
| `observer` | Observer 1–5, numbered as in the paper |
| `frame` | Standard observer of the coordinates: `1964_10` = CIE 1964 10°, `2015_2` = CIE 2015 2°. Standard centres are in CIE 1964 10°, saturated centres in CIE 2015 2° |
| `cx`, `cy`, `cY` | Chromaticity and luminance (cd/m²) of the centre |
| `direction` | Direction 0–7 in the chromaticity diagram, at `direction` × 45° counterclockwise from the +x axis |
| `repeat` | Number of the setting in that direction, from 0 |
| `x`, `y` | Chromaticity of the test colour when the observer reported a difference. The test colour has the luminance of the centre |

The threshold in a direction is the median of an observer's settings, and the group threshold is the median over observers.

Nine settings are not included. In them the test colour reached the limit of the range of the AOC primaries before the observer saw a difference, so they give only a lower limit of the threshold. They were made by observers 4 and 5, in direction 1 at Sat bright red and direction 5 at Sat purple, and were excluded from the analysis in the paper as well. Every observer kept at least two settings in each direction.

A few cells therefore have fewer than five settings: observer 4 in direction 1 at Sat bright red (3) and direction 5 at Sat purple (3), and observer 5 in directions 5, 6 and 7 at Sat purple (2, 4 and 4). Observer 4 made four settings in direction 0 at Blue on the display.

## AOC primaries

Table 5 compares the ten AOC centres in one observer, CIE 2015 2°. The standard centres were specified in CIE 1964 10°, so they are converted. The AOC shows every colour as a mixture of four primaries, so a colour specified for one observer has a definite colour for another once the drive levels of the primaries are known. `aoc_primaries.csv` gives the drive levels at each centre (`reference_drive`, in the units of the AOC software). `aoc_primary_spectra.csv` gives the measured spectrum of each primary per unit of drive (columns `<centre>_ch<channel>`, 410–730 nm in steps of 10/3 nm, arbitrary units). A test colour is taken as the exact solution with the least relative change of the drive levels from the centre, the rule the AOC software uses. Both colours are then integrated with the CIE 2015 2° colour-matching functions.

## Notes

- Metrics in Table 5 use the measured white of the booth lamp (x 0.3389, y 0.3520, CIE 1964 10°) at 100 cd/m², with an adapting luminance of 100 cd/m², a relative background luminance of 70 and an average surround. J<sub>z</sub>a<sub>z</sub>b<sub>z</sub> and ICtCp use absolute luminance.
- The paper marks the lowest value in each row of Table 5 in bold. The output files contain the values only.
- The figures, the bootstrap intervals and the other numbers in the text are not part of this package.

## Licence

MIT, see `LICENSE`. It does not cover the published data that `fetch_published_data.py` downloads, which remain with their authors.
