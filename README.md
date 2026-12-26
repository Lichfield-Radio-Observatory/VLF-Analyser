# VLF Analyser V2.5 (BETA) – 261226

**Lichfield Radio Observatory** · Andrew Thornett · [astronomy.me.uk](https://astronomy.me.uk)

VLF Analyser is a free program for analysing very-low-frequency (VLF) radio recordings and finding **sudden ionospheric disturbances (SIDs)** caused by solar flares. It reads data from:

- the **UKRAA VLF receiver** (Radio-SkyPipe files),
- the **SuperSID** monitor (Stanford SOLAR Center / AAVSO),
- **SpectrumLab** screenshots from a loop antenna (e.g. the LRO 134 cm loop).

It builds quiet-day curves, finds and scores SID candidates, matches them with the GOES X-ray flare list, and offers FFT, multi-day, survey, all-stations, compare, thumbnail and report views.

**V2.5 (26 December 2026):** The batch tool "Whole data set analysis" now asks for the folders of your recordings in a window, and remembers them. Until now they had to be typed into the program text, and it left out folders that had moved. One folder may hold the files of several receivers. Recordings added later are analysed the next time; results of other folders or versions are kept apart. No analysis has changed.

**V2.4 (25 December 2026):** New: Make a film. The program makes a narrated film of itself (a tour), of the results of the data that is loaded, or of both, in a length that you choose, with two synthesised voices. No analysis has changed. The films are made by LRO Film Maker V1.1 by Andrew Thornett, which is part of this program. It uses NumPy (BSD licence) and Pillow (MIT-CMU licence), the voices that belong to Windows, and FFmpeg (LGPL/GPL, ffmpeg.org) if that is installed on the computer. FFmpeg is not supplied with this program.

**V2.3 (25 December 2026):** flares are no longer hidden behind an earlier change. Up to V2.2, a change that had not returned to normal hid every later change in the same direction for up to 4 hours – for example the M8.1 flare of 20 August 2026 on the LRO loop antenna. On every usable LRO recording from 2012 to 2026, V2.3 finds SIDs at 16.5% of M flares (V2.2: 14.1%; by luck alone 4.7% and 3.8%) and at 33% of X flares (V2.2: 30%; by luck alone 6.6% and 5.6%). The gain is largest on the UKRAA receiver (M flares 24% to 32%) and smallest on the SuperSID (12.2% to 13.6%). Results of older versions should be worked out again before they are compared; the draft paper and the monthly chart in this repository were made with V2.1.

**V2.2 (25 December 2026):** the example position shown in the Settings window is now the same as the default (52.5, −1.5). Nothing else in the program has changed. The manual has a corrected section on recorder clocks and a new monthly chart.

**New in V2.1:** *SIDs over time compared with GOES flares* – after a survey, the SIDs found are counted per day, week, month, quarter or year and drawn above the GOES flares on the same days, with a correlation test; one button saves the SID list, the days, the counts (CSV) and the charts (PNG).

## What is in this repository

| Folder / file | Contents |
|---|---|
| `Standalone/` | The standalone Python program (Windows) with install and run batch files |
| `GRC/` | GNU Radio Companion version (one .grc file, Python embedded) |
| `GRC_small_blocks/` | GNU Radio version built from small blocks showing the connections |
| `Whole data set analysis/` | Batch tool that analyses every recording in your folders |
| `Whole data set results/` | Draft paper and presentation V1.3, 25 December 2026 (every LRO recording 2012–2026 analysed, with the recorder clocks corrected), and the monthly chart and table of SID candidates and GOES flares from the same analysis |
| `Samples/` | Sample data |
| `VLF_Analyser_V2.5_Manual.pdf / .docx` | Full manual with step-by-step guide |

## Getting started

1. Install Python 3.13 for Windows.
2. In `Standalone/`, run the install batch file, then the run batch file.
3. Use **File → Open folder** to load your UKRAA, SuperSID or SpectrumLab data.

**GNU Radio editions:** install GNU Radio 3.10 for Windows (radioconda), open `GRC/VLF_Analyser_V2.5.grc` in GNU Radio Companion and press Execute (F6). `GRC_small_blocks/VLF_Analyser_V2.5_small_blocks.grc` is the same program split into small linked blocks.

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
