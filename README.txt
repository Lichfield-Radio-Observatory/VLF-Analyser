VLF Analyser V2.5 BETA  (26 December 2026) - permanent BETA
Analysis of VLF receiver recordings: sudden ionospheric disturbances (SIDs)
and GOES X-ray flares
Author: Andrew Thornett
Copyright (c) 2026 Andrew Thornett.
Free software under the GNU Affero General Public License, version 3
(AGPL-3.0), with NO WARRANTY. The full licence is in LICENSE.txt.

PLATFORM
  Designed to run under Windows 10 and Windows 11.

CONTENTS
  GRC\VLF_Analyser_V2.5.grc          GNU Radio Companion edition (the whole
                                     program is stored inside the flowgraph)
  GRC_small_blocks\VLF_Analyser_V2.5_small_blocks.grc
                                     GNU Radio Companion edition in SMALL BLOCKS:
                                     the program split into 118 blocks, one job
                                     each, joined by solid stream arrows that follow
                                     the logic; the program travels along the
                                     arrows to the launcher (see the appendix of
                                     the manual)
  Standalone\VLF_Analyser_V2.5.py    Standalone edition
  Standalone\Run VLF Analyser.bat    double-click to start the Standalone edition
  Standalone\Install packages (numpy matplotlib h5py).bat
                                     installs the packages it needs
  Standalone\requirements.txt       package versions tested with this version
  Standalone\Make offline install archive.bat
                                     makes a ZIP with Python and every package
                                     for a computer with no internet
  VLF_Analyser_V2.5_Manual.docx      user manual (Word)
  VLF_Analyser_V2.5_Manual.pdf       user manual (PDF)
  Whole data set analysis\           batch analysis of every recording of every
                                     receiver into CSV files; a window asks
                                     for your folders (README inside)
  Samples\GOES flares 17-24 Nov 2026 (SWPC list).csv
                                     a GOES flare list in the form the program
                                     reads (GOES > Open a GOES file)
  LICENSE.txt                        GNU AGPL-3.0
  DISCLAIMER.txt                     disclaimer and beta status (also in each
                                     edition's folder)

STANDALONE EDITION
  1. Install Python 3.8 or later from python.org (Windows installer) and
     tick "Add Python to PATH".
  2. Double-click Standalone\Install packages (numpy matplotlib h5py).bat
     (or in a Command Prompt, in the Standalone folder:
     pip install -r requirements.txt  - the package versions tested).
     h5py is optional but recommended: it reads NOAA's GOES science files,
     giving the X-ray curve and flare list for any date since 2017.
  3. Double-click Standalone\Run VLF Analyser.bat. A data folder dropped
     onto the .bat file opens straight away.

GRC EDITION
  1. Install GNU Radio 3.10 for Windows with radioconda.
  2. Start GNU Radio Companion, open GRC\VLF_Analyser_V2.5.grc and press
     Execute (F6).
  3. Use the buttons: Open VLF Analyser / Open a data folder / Open data
     files / User manual / Show program and log folder. VLF Analyser opens in
     its own window; its program file, settings, GOES downloads and log are
     kept in %USERPROFILE%\.vlf_analyser
  If h5py is missing, use GOES > Install h5py in the program, or in the
  radioconda prompt:  conda install h5py

THREE KINDS OF RECEIVER
  UKRAA VLF receiver     Radio-SkyPipe .spd files (one station, volts)
  LRO 134 cm loop antenna            hourly screenshots plotDDMMYY-HHMM.jpg; the traces are
                         read back from the pictures colour by colour and the
                         hours joined into whole days (Tools > Screenshot
                         settings; Analyse > Day mosaic)
  SuperSID               all SuperSID .csv formats: one station per file,
                         all stations per file (extended) and raw files
  SEVERAL RECEIVERS AT ONCE (V1.8): File > Add another receiver's folder
  loads another receiver beside those already loaded; every station of every
  receiver is analysed, with the receiver's name added to each station's
  name. File > Receivers loaded: names and positions of the receivers.
  Analyse > SIDs matching GOES flares lists every SID on every receiver and
  station that matches a GOES flare; click > show for its trace.
  For several stations choose one in the Station box (second toolbar
  row; the arrow buttons beside it step through the stations) (its transmitter is
  chosen from its name) or use Analyse > All stations, which also finds SIDs
  seen on several stations at the same time.
  Clocks: in summer the UKRAA files and the loop screenshots are exactly one
  hour apart - Tools > Settings has a 'UK clock time (BST)' switch for each.

FIRST USE
  File > Open data folder: choose the folder holding the month folders of
  your Radio-SkyPipe recordings (e.g. ...\2611\261117\UT261117000006_....spd).
  Then Tools > Settings: enter your receiver's latitude and longitude (west
  negative) and the transmitter (DHO38 23.4 kHz is chosen).

WHAT IT DOES (details in the manual)
  * Reads Radio-SkyPipe .spd files (every channel), SuperSID files and
    CSV/TXT files; joins several files per day; searches all sub-folders.
  * A whole day on one chart, zoomable (mouse wheel, buttons, box zoom):
    signal, quiet-day curve, residual, GOES X-ray flux and flares; daylight on
    the signal path; sunrise and sunset at receiver, transmitter and path
    middle; transmitter-off periods.
  * SID detection with start, peak, end, rise and fall times, size (V and
    dB), signal-to-noise, exponential decay time, a score out of 100 and a
    verdict (confirmed by GOES / likely / possible / unlikely / path in
    darkness / repeats daily); traditional importance and definiteness.
  * Finds changes that repeat at the same time every day (local
    interference) and sunrise/sunset effects, so they are not taken as SIDs.
  * Data quality: gaps (one-hour gaps flagged as possible clock changes),
    clipping at the receiver's input limit, spikes, dead receiver,
    transmitter off the air.
  * GOES X-ray data downloaded automatically from NOAA NCEI (science files),
    NOAA SWPC (last 7 days) or the Heliophysics Event Knowledgebase; the VLF
    response measured at every flare.
  * Many-day survey: detection rate by flare class, coincidence (binomial)
    and contingency (Fisher) tests, flare size against SID size (Spearman),
    SID delay after the flare, superposed epoch analysis with a permutation
    test.
  * Time series and FFT of any part of the data (Welch averaging, windows,
    Lomb-Scargle for gaps) with findings in plain words; spectrograms.
  * Overview picture of hundreds of days; daily levels and trends
    (Mann-Kendall, Sen's slope); sunrise and sunset dips through the year;
    comparison of days (Welch t, Mann-Whitney, Kolmogorov-Smirnov); signal
    statistics (normality tests, autocorrelation).
  * Reports (HTML or Word): a day, a survey, and a draft paper for the SARA
    journal "Radio Astronomy"; SID event lists; CSV of everything; charts as
    PNG/PDF/SVG.
  * Live view of today's recording; synthetic practice data with known SIDs;
    offline install archive.
  * New in V1.6: corrections from the re-audit of V1.5 (receiver kept as
    part of station names when receivers are mixed, more file formats read
    correctly, short days listed, transmitter contradictions not guessed,
    GOES list completeness, survey exposure, gap limit for spectra, typed
    settings, headless self-test with 15 checks and exit code).
  * V1.5: corrections from the software audit of 8 Dec 2026
    (station identity in surveys, blank CSV cells, fractions of a second,
    summer-time first hour, per-day receiver units, transmitter by
    frequency, GOES coverage and flags, survey statistics, dB, FFT,
    Cancel, settings checks) and Tools > Self-test.
  * V1.4: the loop is named the LRO 134 cm loop antenna throughout;
    Help > How LRO 134 cm loop screenshots are combined (also in the
    manual); beta disclaimer.
  * V1.3: multi-day chart; 'please wait' window with green bar,
    percentage and Cancel while days are read; Clear all loaded files;
    picture files listed in the open dialog; list of loaded files with
    the receiver of each; charts drawn at once.
  * V1.2: 'Opening folder' window with a green progress bar,
    percentage and Cancel; Smooth box for the plots (2-120 min, moving
    average / running median / Gaussian; display only); receiver type
    (UKRAA, LRO 134 cm loop antenna, SuperSID) shown on every chart.
  * V1.1: day chart window (double-click a SID in the survey),
    thumbnails of many days, statistics of 2 or more days (ANOVA, Welch,
    Kruskal-Wallis, Brown-Forsythe, Holm-corrected pairs, autocorrelation),
    draft presentation and poster, multi-station receivers.

MAKING A FILM (V2.4)
  Press "Make a film..." (second row of buttons) for a narrated film of the
  program, of the results on the screen, or of both, 2 to 15 minutes long.
  It needs the voices of Windows 10 or 11. FFmpeg (ffmpeg.org) is used if
  it is there. More in the manual.
  The films are made by LRO Film Maker V1.1 by Andrew Thornett, which is
  part of this program. It uses NumPy (BSD licence) and Pillow (MIT-CMU
  licence), the voices that belong to Windows, and FFmpeg (LGPL/GPL,
  ffmpeg.org) if that is installed on the computer. FFmpeg is not supplied
  with this program.

DEVELOPMENT HISTORY AND ACKNOWLEDGEMENTS
  VLF Analyser was written by Andrew Thornett in November 2026 to analyse
  his UKRAA VLF receiver recordings of DHO38 (23.4 kHz), as a companion to
  his Tweako Pico program, whose layout and features it follows. Ideas also
  came from Radio-SkyPipe (Radio-Sky Publishing), SuperSID (Stanford SOLAR
  Center / AAVSO) and the UKRAA VLF receiver notes. No code from any of them
  is included. GOES X-ray data: NOAA NCEI and NOAA SWPC; flare lists also
  from the Heliophysics Event Knowledgebase (LMSAL).

VERSION HISTORY
  V1.0  24 Nov 2026  First version.

  V1.1  24 Nov 2026  134 cm loop screenshots and day mosaic; all SuperSID
                     formats; several stations per receiver; All stations
                     window and multi-station SIDs; clock (BST) settings; day
                     chart window from the survey (double-click a SID);
                     thumbnails; statistics of 2 or more days; draft
                     presentation (PowerPoint, PDF, Word) and poster; Word
                     files without extra packages; GRC small-blocks edition.
  V1.2  24 Nov 2026  'Opening folder' progress window (green bar, %, time
                     left, Cancel); Smooth box for plots; receiver type on
                     every chart; live view re-reads in the background;
                     All stations search results always visible;
                     small blocks joined by solid stream connections;
                     choose stations to show, separately or on one plot.
  V1.3  1 Dec 2026   Multi-day chart; please-wait window with progress and
                     Cancel; Clear all loaded files; pictures in the open
                     dialog; list of loaded files and receivers; charts
                     drawn at once (e.g. while Zoom is running); all
                     134 cm loop screenshot sizes; screenshot cache;
                     fast indexing of big SuperSID folders.
  V1.4  8 Dec 2026   LRO 134 cm loop antenna naming; how screenshots are
                     combined (Help menu, Screenshot settings, manual);
                     beta disclaimer.
  V1.5  8 Dec 2026   Corrections from the software audit; built-in
                     Self-test (Tools menu or --selftest).
  V1.6  8 Dec 2026   Corrections from the re-audit of V1.5; self-test with
                     15 checks (Tools menu, or --selftest: no display
                     needed, exit code 0 only if all pass).
  V1.7  9 Dec 2026   The larger pieces of work left open by the audits:
                     other matching flares kept; GOES coverage minute by
                     minute; background jobs separated; tested package
                     versions (requirements.txt), download and offline-
                     archive checksums, memory limit; checksum check in the
                     small-blocks launcher; screenshot accuracy measured
                     (Tools > Screenshot reading accuracy test); FFT
                     false-alarm chance calibrated; SID score checked
                     against 386 days of GOES flares, day/night noise in the
                     detector, verdicts now 'Strong / Possible SID
                     candidate'; self-test 20 checks.
  V1.8  9 Dec 2026   Several receivers loaded at once, each with its own
                     name and position (File > Add another receiver's
                     folder; File > Receivers loaded); Analyse > SIDs
                     matching GOES flares: every station of every
                     receiver, table with receiver and station, click
                     to see the trace with the SID and flare marked;
                     self-test 21 checks.
  V1.9  9 Dec 2026   Signal drops to nothing and back and sudden steps found
                     and left out; SIDs next to them marked Doubtful; data
                     warnings pop up; plain-language interpretation of every
                     day and SID trace; logbook notes; from 1420MHz Drift
                     Scan Studio: five-part disclaimer, Send feedback form,
                     session log and crash prompt, provenance files,
                     Diagnostics; self-test 23 checks.

  V2.0  9 Dec 2026   Full disclaimer as in 1420MHz Drift Scan Studio;
                     feedback address contact@astronomy.me.uk built in;
                     F12 saves a picture of any window; manual with a
                     step-by-step guide (screenshots), menu reference and
                     questions and answers. Tested on the author's PC with
                     three receivers: UKRAA SIDs no longer missed when other
                     receivers are loaded; GOES search seconds per day, not
                     minutes; Station box on its own toolbar row with full
                     names; right receiver and units in Multi-day titles;
                     date ranges end on the day shown; All stations works in
                     the background; one trace window per click.

  V2.1  17 Dec 2026  SIDs over time compared with GOES flares (Analyse menu,
                     or the button in the survey window): the SIDs a survey
                     finds, counted per day, week, month, quarter or year,
                     drawn above the GOES flares on the same days, with a
                     correlation test; one button saves the SID list, days,
                     counts (CSV) and the charts (PNG) to a folder.

  V2.2  25 Dec 2026  The example position shown in Tools > Settings is now the
                     same as the default (52.5, -1.5). Nothing else in the
                     program has changed. Manual: section on recorder
                     clocks and monthly chart of all recordings corrected.

  V2.3  25 Dec 2026  Flares are no longer hidden behind an earlier change. Up
                     to V2.2 a change that had not returned to normal hid
                     every later change in the same direction, for up to 4
                     hours: for example the M8.1 flare of 20 August 2026 on
                     the LRO loop antenna (20.9 kHz). Now a change that
                     begins while the last one is still returning is found
                     as well. More SIDs are found than before, so work out
                     older results again before comparing them. Self-test 24
                     checks.

  V2.4  25 Dec 2026  New: Make a film. The program makes a narrated film of
                     itself (a tour), of the results of the data that is
                     loaded, or of both, in a length that you choose, with two
                     synthesised voices. No analysis has changed.

  V2.5  26 Dec 2026  The batch tool "Whole data set analysis" now asks for the
                     folders of your recordings in a window, and remembers
                     them. Until now they had to be typed into the program
                     text, and it left out folders that had moved. One folder
                     may hold the files of several receivers. Recordings added
                     later are analysed the next time; results of other
                     folders or versions are kept apart. No analysis has
                     changed.

DISCLAIMER AND BETA STATUS (also in DISCLAIMER.txt)
  BETA SOFTWARE
    VLF Analyser is beta software, and it will stay that way. It is written
    by an amateur radio astronomer, and although every release is tested
    before it is published, I cannot promise that every bug or problem has
    been found and removed. For that reason no version is ever declared
    final: every release carries the BETA label.

  NO WARRANTY
    The software is provided free of charge and "as is", without any
    warranty or guarantee of any kind, express or implied - including any
    guarantee that it is fit for a particular purpose or that its results
    are correct. The GNU Affero General Public License (AGPL-3.0) under
    which it is released says the same.

  NO LIABILITY
    The author - Andrew Thornett - accepts no liability for any loss, damage
    or other problem arising from the use of the software or from being
    unable to use it. That includes damage to equipment, loss or corruption
    of data, and decisions or publications based on its results. Anyone who
    uses the software does so entirely at their own risk.

  SECURITY
    As far as we are aware the software has no security weaknesses, but we
    cannot guarantee that there are none, so it must be used at your own
    risk. Take the precautions you would take with any software: keep
    backups of your data and run it on a computer and network you trust.

  PLEASE REPORT PROBLEMS
    If you find a bug, a wrong result or anything that does not work as the
    manual describes, please let me know - contact@astronomy.me.uk,
    astronomy.me.uk, or Help > Send feedback in the program - with the
    version number (in the title bar), what you did and what happened. Every
    report helps to make the software better.

FEEDBACK
  Please send problem reports, questions and ideas to
  contact@astronomy.me.uk (the address is built into the program).
  Help > Send feedback (or the yellow Feedback button) opens a form that
  can open your email program with the report filled in, copy it, or save
  it. Press F12 in any window to save a picture of it to attach.
