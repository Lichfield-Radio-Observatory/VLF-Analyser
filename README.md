# VLF Analyser V2.1 (BETA) – 171226

**Lichfield Radio Observatory** · Andrew Thornett · [astronomy.me.uk](https://astronomy.me.uk)

VLF Analyser is a free program for analysing very-low-frequency (VLF) radio recordings and finding **sudden ionospheric disturbances (SIDs)** caused by solar flares. It reads data from:

- the **UKRAA VLF receiver** (Radio-SkyPipe files),
- the **SuperSID** monitor (Stanford SOLAR Center / AAVSO),
- **SpectrumLab** screenshots from a loop antenna (e.g. the LRO 134 cm loop).

It builds quiet-day curves, finds and scores SID candidates, matches them with the GOES X-ray flare list, and offers FFT, multi-day, survey, all-stations, compare, thumbnail and report views.

**New in V2.1:** *SIDs over time compared with GOES flares* – after a survey, the SIDs found are counted per day, week, month, quarter or year and drawn above the GOES flares on the same days, with a correlation test; one button saves the SID list, the days, the counts (CSV) and the charts (PNG).

## What is in this repository

| Folder / file | Contents |
|---|---|
| `Standalone/` | The standalone Python program (Windows) with install and run batch files |
| `GRC/` | GNU Radio Companion version (one .grc file, Python embedded) |
| `GRC_small_blocks/` | GNU Radio version built from small blocks showing the connections |
| `Whole data set analysis/` | Batch tool that analyses every recording in your folders |
| `Whole data set results/` | Draft paper and presentation (every LRO recording 2009–2026 analysed), and the monthly SIDs vs GOES flares chart and table |
| `Samples/` | Sample data |
| `VLF_Analyser_V2.1_Manual.pdf / .docx` | Full manual with step-by-step guide |

## Getting started

1. Install Python 3.13 for Windows.
2. In `Standalone/`, run the install batch file, then the run batch file.
3. Use **File → Open folder** to load your UKRAA, SuperSID or SpectrumLab data.

**GNU Radio editions:** install GNU Radio 3.10 for Windows (radioconda), open `GRC/VLF_Analyser_V2.1.grc` in GNU Radio Companion and press Execute (F6). `GRC_small_blocks/VLF_Analyser_V2.1_small_blocks.grc` is the same program split into small linked blocks.

See the manual for full instructions, including the GNU Radio versions.

## Disclaimer – permanent BETA

VLF Analyser is **beta software and will stay that way**. It is written by an amateur radio astronomer; every release is tested, but no guarantee can be given that all bugs have been found.

- **No warranty:** provided free and "as is", without any guarantee that it is fit for a purpose or that its results are correct.
- **No liability:** the author accepts no liability for any loss or damage, including damage to equipment, loss of data, or decisions and publications based on its results. Use entirely at your own risk.
- **Security:** no known security weaknesses, but none can be guaranteed. Keep backups and run it on a computer and network you trust.

The full text is in `DISCLAIMER.txt`.

## Licence

GNU Affero General Public License v3.0 (AGPL-3.0) – see `LICENSE`.

## Feedback and problem reports

Please send bug reports, wrong results or suggestions to **contact@astronomy.me.uk**. Include the version number (shown in the title bar), what you did and what happened. The program's **Send feedback** form does this for you.

Copyright © 2026 Andrew Thornett, Lichfield Radio Observatory.
