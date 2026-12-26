#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# SPDX-License-Identifier: AGPL-3.0-only
"""
VLF Analyser V1.6 - analysis of VLF receiver recordings (UKRAA VLF receiver,
Radio-SkyPipe .spd files, SuperSID and plain text/CSV files) with sudden
ionospheric disturbance (SID) detection, GOES X-ray flare comparison,
statistics, FFT / spectra and reports.

Author   : Andrew Thornett
Version  : V1.6  (2026-12-08)
Copyright: (c) 2026 Andrew Thornett.

    This program is free software: you can redistribute it and/or modify it
    under the terms of the GNU Affero General Public License as published by
    the Free Software Foundation, version 3.

    This program is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY
    or FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero General Public
    License (LICENSE.txt, or <https://www.gnu.org/licenses/agpl-3.0.html>)
    for more details.

Platform: designed to run under Windows 10 and Windows 11.

Requirements: Python 3.8+ for Windows from python.org (includes tkinter),
plus:              pip install numpy matplotlib
Optional:          pip install h5py     (reads NOAA GOES science files for any
                                         past date - without it, past flare
                                         lists come from the HEK and the
                                         X-ray curve only for the last 7 days)
                   pip install scipy    (not needed; used if present)

Run:  python VLF_Analyser_V1.6.py [folder or files]
"""
import os
import sys
import re
import io
import json
import math
import time
import hashlib
import struct
import calendar
import datetime as _dt
import urllib.request
import urllib.parse

import numpy as np

VERSION = "V2.5"
VERSION_DATE = "2026-12-26"
PROGRAM = "VLF Analyser"
AUTHOR = "Andrew Thornett"
COPYRIGHT = "Copyright (c) 2026 Andrew Thornett. Free software under the GNU AGPL-3.0, with no warranty."
STATUS = "BETA"
# Disclaimer and beta status (the same five parts as in 1420MHz Drift Scan Studio; V1.9)
FEEDBACK_EMAIL = "contact@astronomy.me.uk"   # where feedback and problem reports go (also in the manual)
DISCLAIMER_PARTS = [
    ("Beta software", "VLF Analyser is beta software, and it will stay that way. It is written by an amateur radio "
     "astronomer, and although every release is tested before it is published, I cannot promise that every bug or "
     "problem has been found and removed. For that reason no version is ever declared final: every release carries "
     "the BETA label."),
    ("No warranty", "The software is provided free of charge and \"as is\", without any warranty or guarantee of any "
     "kind, express or implied - including any guarantee that it is fit for a particular purpose or that its results "
     "are correct. The GNU Affero General Public License (AGPL-3.0) under which it is released says the same."),
    ("No liability", "The author - Andrew Thornett - accepts no liability for any loss, damage or other problem "
     "arising from the use of the software or from being unable to use it. That includes damage to equipment, loss "
     "or corruption of data, and decisions or publications based on its results. Anyone who uses the software does "
     "so entirely at their own risk."),
    ("Security", "As far as we are aware the software has no security weaknesses, but we cannot guarantee that there "
     "are none, so it must be used at your own risk. Take the precautions you would take with any software: keep "
     "backups of your data and run it on a computer and network you trust."),
    ("Please report problems", "If you find a bug, a wrong result or anything that does not work as the manual "
     "describes, please let me know - %s, astronomy.me.uk, or Help > Send feedback in the program - with the version "
     "number (in the title bar), what you did and what happened. Every report helps to make the software better."
     % FEEDBACK_EMAIL),
]
DISCLAIMER = "\n\n".join("%s. %s" % (h, t) for h, t in DISCLAIMER_PARTS)
DISCLAIMER_SHORT = ("BETA software - provided free, with no warranty and no liability; use it at your own risk. "
                    "Please report any problem to %s. See Help > Disclaimer and beta status." % FEEDBACK_EMAIL)

DAY = 86400.0

# ---------------------------------------------------------------------------
# VLF transmitters (positions approximate, to about 0.1 degree)
# ---------------------------------------------------------------------------
TRANSMITTERS = [
    # call, kHz, site, lat, lon
    ("DHO38", 23.4, "Rhauderfehn, Germany", 53.08, 7.62),
    ("GQD", 19.6, "Anthorn, UK", 54.91, -3.28),
    ("GBZ", 19.58, "Anthorn, UK", 54.91, -3.28),
    ("ICV", 20.27, "Tavolara, Italy", 40.92, 9.73),
    ("HWU", 18.3, "Rosnay, France", 46.71, 1.24),
    ("HWU", 21.75, "Rosnay, France", 46.71, 1.24),
    ("FTA", 20.9, "Sainte-Assise, France", 48.54, 2.58),
    ("NSY", 45.9, "Niscemi, Sicily", 37.13, 14.44),
    ("TFK/NRK", 37.5, "Grindavik, Iceland", 63.85, -22.47),
    ("JXN", 16.4, "Noviken, Norway", 66.98, 13.87),
    ("NAA", 24.0, "Cutler, Maine, USA", 44.65, -67.28),
    ("NML", 25.2, "LaMoure, North Dakota, USA", 46.37, -98.33),
    ("NLK", 24.8, "Jim Creek, Washington, USA", 48.20, -121.92),
    ("NPM", 21.4, "Lualualei, Hawaii", 21.42, -158.15),
    ("NWC", 19.8, "Exmouth, Australia", -21.82, 114.17),
    ("GQD", 22.1, "Skelton, UK", 54.73, -2.88),
    ("TBB", 26.7, "Bafa, Turkey", 37.41, 27.32),
    ("JJI", 22.2, "Ebino, Japan", 32.04, 130.81),
    ("NAU", 40.75, "Aguada, Puerto Rico", 18.40, -67.18),
]


SITE_ALIASES = {"RAMSLOH": "RHAUDERFEHN", "DHO": "RHAUDERFEHN", "CUTLER": "CUTLER", "ROSNAY1": "ROSNAY",
                "ROSNAY2": "ROSNAY", "ASSISE": "SAINTE-ASSISE", "LAMOURE": "LAMOURE", "LUALUALEI": "LUALUALEI",
                "GRINDAVIK": "GRINDAVIK", "NOVIKEN": "NOVIKEN", "TAVOLARA": "TAVOLARA", "NISCEMI": "NISCEMI"}


def _freq_in_name(n):
    """Frequency in kHz written in a channel name ('23k4', '22.1 kHz', '23400'), or None."""
    m = re.search(r"(\d+)K(\d+)", n)
    if m:
        return float(m.group(1) + "." + m.group(2))
    m = re.search(r"(\d+(?:\.\d+)?)\s*KHZ", n)
    if m:
        return float(m.group(1))
    m = re.search(r"(?<![A-Z0-9])(\d{4,5}(?:\.\d+)?)\s*(?:HZ)?(?![\d])", n)
    if m:
        return float(m.group(1)) / 1000.0
    m = re.search(r"(?<![\d.])(\d{1,3}\.\d+)(?![\d.])", n)          # a bare frequency, e.g. 'GQD 22.1'
    if m and 3 <= float(m.group(1)) <= 100:
        return float(m.group(1))
    m = re.fullmatch(r"\s*(\d+(?:\.\d+)?)\s*", n)
    if m:
        f = float(m.group(1))
        return f / 1000.0 if f > 1000 else f
    return None


def tx_for_channel(name):
    """Transmitter for a channel name such as 'NAA', 'DHO', '23k4', 'GQD 22.1 kHz', 'ROSNAY2 21.75 kHz';
    None if unknown. A frequency in the name decides between transmitters that share a call sign or
    site (GQD 19.6 Anthorn / GQD 22.1 Skelton, HWU 18.3 / 21.75)."""
    n = str(name).upper().strip()
    f = _freq_in_name(n)
    if f is not None and not 3 <= f <= 100:
        f = None
    cands = []
    for w in re.findall(r"[A-Z]{4,}", n):
        w2 = SITE_ALIASES.get(w, w)
        cands += [tx for tx in TRANSMITTERS if w2 in tx[2].upper() and tx not in cands]
    if not cands:
        for tx in TRANSMITTERS:
            for c in re.split(r"[/ ]", tx[0].upper()):
                if c and (n == c or (len(c) >= 3 and re.match(r"^[A-Z]{3}", n) and n.startswith(c[:3]))):
                    if tx not in cands:
                        cands.append(tx)
    if cands:
        if f is not None:
            best = min(cands, key=lambda t: abs(t[1] - f))
            if abs(best[1] - f) <= 0.15:
                return best
            return None          # name and frequency contradict each other (e.g. 'NAA 23.4 kHz'): ask (F06)
        if len({(t[1], t[2]) for t in cands}) > 1:
            return None          # ambiguous (e.g. 'GQD' alone is 19.6 or 22.1 kHz): ask the user
        return cands[0]
    if f is None:
        return None
    best = min(TRANSMITTERS, key=lambda t: abs(t[1] - f))
    return best if abs(best[1] - f) <= 0.06 else None


DEFAULT_SETTINGS = {
    "rx_name": "My VLF receiver",
    "rx_lat": 52.5,           # central England - set your own in Settings
    "rx_lon": -1.5,
    "rx_set": False,
    "tx_index": 0,            # DHO38 23.4 kHz
    "channel": 0,
    "data_folder": "",
    "qdc_days": 7,            # days either side used for the quiet-day curve
    "qdc_past_only": False,
    "bin_s": 60,              # analysis step (s)
    "det_threshold": 4.0,     # SID trigger: rise in robust sigmas
    "det_polarity": "either", # up / down / either
    "det_min_snr": 3.0,
    "terminator_min": 45,     # minutes either side of sunrise/sunset treated with caution
    "goes_sats": "18,19,16",
    "goes_auto": True,
    "match_before_min": 10,   # a SID may start up to this many minutes before the GOES flare start...
    "match_after_min": 10,    # ...and up to this many minutes after the flare peak
    "units": "V",
    "last_day": "",
    "adc_max": 2.44,          # LabJack U3 low-voltage input limit (~2.44 V) - UKRAA .spd files only
    "tx_auto": True,          # choose the transmitter from the channel name (multi-station receivers)
    "spd_bst": False,         # Radio-SkyPipe times are UK clock time (BST in summer), not UT
    "shot_bst": False,        # screenshot file-name times are UK clock time (BST in summer)
    "smooth_min": 0,          # display smoothing of the plotted traces, minutes (0 = off)
    "smooth_method": "Moving average",
    "cache_mb": 0,            # memory for files kept in memory, MB (0 = automatic: about a quarter of the RAM)
}

SMOOTH_CHOICES = ["Off", "2 min", "5 min", "10 min", "15 min", "20 min", "30 min", "45 min", "60 min", "90 min",
                  "120 min"]
SMOOTH_METHODS = ["Moving average", "Running median", "Gaussian"]



def uk_bst_offset(t):
    """Hours to subtract from UK clock time to get UT at UNIX time t (1 in British Summer Time)."""
    d = utc_dt(t)
    y = d.year

    def last_sunday(month):
        x = _dt.datetime(y, month, 31)
        return x - _dt.timedelta(days=(x.weekday() + 1) % 7)
    a = last_sunday(3).replace(hour=1)
    b = last_sunday(10).replace(hour=1)
    return 1.0 if a <= d < b else 0.0


def bst_mask(t):
    """1 where UK clock time is BST (British Summer Time), else 0 (array of UNIX times, read as UK clock time)."""
    t = np.asarray(t, float)
    out = np.zeros(t.shape)
    if not t.size:
        return out
    for y in range(utc_dt(np.nanmin(t)).year, utc_dt(np.nanmax(t)).year + 1):
        def last_sunday(month):
            x = _dt.datetime(y, month, 31)
            return x - _dt.timedelta(days=(x.weekday() + 1) % 7)
        a = calendar.timegm(last_sunday(3).replace(hour=1).timetuple())
        b = calendar.timegm(last_sunday(10).replace(hour=2).timetuple())
        out[(t >= a) & (t < b)] = 1.0
    return out


def is_flat(lo, hi, volts=True):
    """No usable signal: 5-95 % range tiny (absolute for UKRAA volts, relative otherwise)."""
    if volts:
        return hi - lo < 0.008
    return hi == lo or hi - lo <= 1e-3 * max(abs(hi), abs(lo), 1e-30)


def clip_of(lib, settings, d=None):
    """The receiver's input limit, only for UKRAA / Radio-SkyPipe volts. With a date, decided by that
    day's own files, so a mixed folder never applies the UKRAA limit to other receivers (audit F05)."""
    if d is not None and getattr(lib, "files", None) and lib.files.get(d):
        # only the files that hold the station being analysed count
        want = lib.all_names[lib.channel] if getattr(lib, "all_names", None) and lib.channel < len(lib.all_names) \
            else None
        ps = [p for p in lib.files[d] if want is None or want in lib.names.get(p, [want])] or lib.files[d]
        return float(settings.get("adc_max", 2.44)) if all(p.lower().endswith(".spd") for p in ps) else None
    return float(settings.get("adc_max", 2.44)) if getattr(lib, "volts", True) else None


def station_units(lib, station=None):
    """'V' when the station's recordings are UKRAA / Radio-SkyPipe volts, else 'level' (V2.0: with several
    receivers loaded, the folder-wide units were wrong for some stations)."""
    if len(set(getattr(lib, "st_rx", {}).values())) > 1:
        ps = _station_files(lib, None, station)
        if ps:
            return "V" if all(p.lower().endswith(".spd") for p in ps) else "level"
    return getattr(lib, "units", "V")


def is_volts(lib, d=None):
    """True when the station shown records UKRAA volts on day d (V2.0: decided per station and day, not by
    the folder as a whole - with several receivers loaded, the whole-folder answer was wrong for UKRAA and
    let near-flat days into its quiet-day curve)."""
    if d is not None and getattr(lib, "files", None) and lib.files.get(d):
        return clip_of(lib, {}, d) is not None
    return getattr(lib, "volts", True)


def app_folder():
    d = os.path.join(os.path.expanduser("~"), ".vlf_analyser")
    os.makedirs(d, exist_ok=True)
    return d


_NUM_LIMITS = {"rx_lat": (-90, 90), "rx_lon": (-180, 180), "bin_s": (5, 900), "det_threshold": (1, 50),
               "det_min_snr": (0, 100), "qdc_days": (1, 30), "terminator_min": (0, 240),
               "match_before_min": (0, 180), "match_after_min": (0, 180), "smooth_min": (0, 720),
               "cache_mb": (0, 65536)}


# Package versions this program has been tested with (installed by "Install packages.bat" and the offline
# archive). Newer major versions may change behaviour, so they are kept out until tested.
PACKAGE_SPECS = {"numpy": ">=1.24,<3", "matplotlib": ">=3.6,<4", "h5py": ">=3.8,<4", "scipy": ">=1.10,<2"}
PACKAGE_REQUIRED = ("numpy", "matplotlib")


def _ver_tuple(v):
    out = []
    for x in re.split(r"[.+-]", str(v)):
        m = re.match(r"\d+", x)
        if not m:
            break
        out.append(int(m.group()))
    return tuple(out)


def _ver_ok(v, spec):
    vt = _ver_tuple(v)
    for part in spec.split(","):
        m = re.match(r"\s*(>=|<=|==|<|>)\s*([\d.]+)", part)
        if not m:
            continue
        op, rv = m.group(1), _ver_tuple(m.group(2))
        n = max(len(vt), len(rv))
        a, b = vt + (0,) * (n - len(vt)), rv + (0,) * (n - len(rv))
        if not {">=": a >= b, "<=": a <= b, "==": a == b, "<": a < b, ">": a > b}[op]:
            return False
    return True


def package_report():
    """[(name, installed version or None, tested range, status)] status: ok / outside / missing / optional."""
    out = []
    for k, spec in PACKAGE_SPECS.items():
        v = None
        try:
            mod = __import__(k)
            v = getattr(mod, "__version__", None) or "?"
        except Exception:
            v = None
        if v is None:
            st = "missing" if k in PACKAGE_REQUIRED else "optional"
        else:
            st = "ok" if v == "?" or _ver_ok(v, spec) else "outside"
        out.append((k, v, spec, st))
    return out


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def total_ram_bytes():
    """Physical memory of this computer in bytes (None if it cannot be found)."""
    try:
        if os.name == "nt":
            import ctypes

            class MS(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
            m = MS()
            m.dwLength = ctypes.sizeof(MS)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(m)):
                return int(m.ullTotalPhys)
        else:
            return int(os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES"))
    except Exception:
        pass
    return None


MEM_CAP = {"bytes": 1500 * 2 ** 20}


def apply_memory_settings(s):
    """Set the memory allowed for files held in memory: the user's figure, or automatic
    (a quarter of the RAM, at least 300 MB and at most 4 GB; 1.5 GB if the RAM is not known)."""
    mb = int(s.get("cache_mb", 0) or 0)
    if mb > 0:
        MEM_CAP["bytes"] = max(100, mb) * 2 ** 20
    else:
        ram = total_ram_bytes()
        MEM_CAP["bytes"] = (int(min(4 * 2 ** 30, max(300 * 2 ** 20, ram // 4))) if ram else 1500 * 2 ** 20)
    return MEM_CAP["bytes"]


def obj_nbytes(o, _depth=0):
    """Rough memory taken by what read_any returned (numpy arrays and lists inside it)."""
    if _depth > 4 or o is None:
        return 0
    if isinstance(o, np.ndarray):
        return int(o.nbytes)
    if isinstance(o, (list, tuple)):
        return sum(obj_nbytes(x, _depth + 1) for x in o[:2000]) + 8 * len(o)
    if isinstance(o, dict):
        return sum(obj_nbytes(x, _depth + 1) for x in list(o.values())[:2000])
    if hasattr(o, "__dict__"):
        return sum(obj_nbytes(x, _depth + 1) for x in vars(o).values())
    if isinstance(o, (str, bytes)):
        return len(o)
    return 16


def load_settings():
    """Settings from settings.json; any value that is not a sensible number goes back to its default
    (a damaged file can never stop the program or make it divide by zero - audit F18)."""
    s = dict(DEFAULT_SETTINGS)
    try:
        with open(os.path.join(app_folder(), "settings.json"), "r", encoding="utf-8") as f:
            s.update(json.load(f))
    except Exception:
        pass
    s = normalise_settings(s)
    apply_memory_settings(s)
    return s


_INT_KEYS = ("qdc_days", "tx_index", "cache_mb")
_BOOL_KEYS = ("qdc_past_only", "tx_auto", "spd_bst", "shot_bst", "rx_set")


def normalise_settings(s):
    """One set of rules for settings from the file and from the dialog (audit F18/N02): numbers written as
    text become numbers, whole-number settings must be whole, anything impossible goes back to its default."""
    s = dict(s)
    lim = dict(_NUM_LIMITS)
    lim["adc_max"] = (0.1, 20.0)
    lim["tx_index"] = (0, len(TRANSMITTERS) - 1)
    for k, (lo, hi) in lim.items():
        dflt = DEFAULT_SETTINGS.get(k, lo)
        try:
            x = float(s.get(k, dflt))
            if not (math.isfinite(x) and lo <= x <= hi):
                raise ValueError
            if k in _INT_KEYS:
                if x != int(x):
                    raise ValueError
                x = int(x)
            s[k] = x
        except (TypeError, ValueError, OverflowError):
            s[k] = dflt
    for k in _BOOL_KEYS:
        if k in s and not isinstance(s[k], bool):
            s[k] = str(s[k]).strip().lower() in ("1", "true", "yes", "on")
    if s.get("det_polarity") not in ("either", "up", "down"):
        s["det_polarity"] = DEFAULT_SETTINGS.get("det_polarity", "either")
    # V1.8: position of each receiver (by its name) where it differs from the main receiver position,
    # and names the user gave the receivers
    pos = {}
    for k, v in (s.get("rx_positions") or {}).items() if isinstance(s.get("rx_positions"), dict) else []:
        try:
            la, lo = float(v[0]), float(v[1])
            if math.isfinite(la) and math.isfinite(lo) and -90 <= la <= 90 and -180 <= lo <= 180:
                pos[str(k)] = [la, lo]
        except (TypeError, ValueError, IndexError):
            pass
    s["rx_positions"] = pos
    rn = s.get("rx_names")
    s["rx_names"] = {str(k): str(v).strip()[:40] for k, v in rn.items() if str(v).strip()} \
        if isinstance(rn, dict) else {}
    return s


def save_settings(s):
    """Written to a temporary file first, then put in place, so a crash cannot leave half a file."""
    try:
        p = os.path.join(app_folder(), "settings.json")
        with open(p + ".tmp", "w", encoding="utf-8") as f:
            json.dump(s, f, indent=1)
        os.replace(p + ".tmp", p)
    except Exception:
        pass
    try:
        apply_memory_settings(s)
    except Exception:
        pass


# ---------------------------------------------------------------------------
# Time helpers (all times are UNIX seconds, UT)
# ---------------------------------------------------------------------------
def day_start(d):
    """date -> UNIX seconds at 00:00 UT."""
    return float(calendar.timegm((d.year, d.month, d.day, 0, 0, 0)))


def to_date(t):
    return _dt.datetime.fromtimestamp(float(t), _dt.timezone.utc).date()


def utc_dt(t):
    return _dt.datetime.fromtimestamp(float(t), _dt.timezone.utc).replace(tzinfo=None)


def fmt_hm(t):
    if t is None or not np.isfinite(t):
        return "--:--"
    return utc_dt(t).strftime("%H:%M")


def fmt_dt(t):
    if t is None or not np.isfinite(t):
        return "-"
    return utc_dt(t).strftime("%Y-%m-%d %H:%M:%S")


def ole_to_unix(x):
    return (np.asarray(x, dtype=float) - 25569.0) * DAY


def parse_time_string(s):
    s = s.strip().replace("T", " ").rstrip("Z")
    for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%d/%m/%Y %H:%M:%S",
                "%d/%m/%Y %H:%M", "%Y/%m/%d %H:%M:%S", "%Y%m%d %H%M%S", "%d.%m.%Y %H:%M:%S"):
        try:
            return calendar.timegm(_dt.datetime.strptime(s, fmt).timetuple()) + \
                (float("0." + s.split(".")[-1]) if fmt.endswith("%f") else 0.0)
        except ValueError:
            continue
    return None


def period_words(sec):
    """A period in everyday units."""
    sec = float(sec)
    if sec < 60:
        return "%.1f s" % sec
    if sec < 120:
        return "%.0f s" % sec
    if sec < 2 * 3600:
        return "%.1f min" % (sec / 60.0)
    if sec < 2 * DAY:
        return "%.2f h" % (sec / 3600.0)
    return "%.2f days" % (sec / DAY)


# ---------------------------------------------------------------------------
# Readers
# ---------------------------------------------------------------------------
class Recording:
    """One file: t (UNIX s, sorted), v (n x channels), names, meta."""

    def __init__(self, t, v, names=None, meta=None, path=""):
        t = np.asarray(t, dtype=float)
        v = np.asarray(v, dtype=float)
        if v.ndim == 1:
            v = v[:, None]
        o = np.argsort(t, kind="stable")
        self.t = t[o]
        self.v = v[o]
        self.names = names or ["CH %d" % (i + 1) for i in range(self.v.shape[1])]
        self.meta = meta or {}
        self.path = path


def read_spd(path):
    """Radio-SkyPipe (II) .spd file: header, note, then records of a double OLE
    date followed by one double per channel."""
    with open(path, "rb") as f:
        b = f.read()
    if len(b) < 160:
        raise ValueError("file too short for a Radio-SkyPipe .spd file")
    meta = {"format": "Radio-SkyPipe .spd", "version": b[:10].decode("latin-1", "replace").strip("\x00 ")}
    start, end, lat, lon, maxy, miny = struct.unpack("<6d", b[10:58])
    tz = struct.unpack("<h", b[58:60])[0]
    txt = lambda a, c: b[a:c].decode("latin-1", "replace").strip("\x00 ").strip()
    meta.update(dict(start=start, end=end, lat=lat, lon=lon, maxy=maxy, miny=miny, timezone=tz,
                     source=txt(60, 70), author=txt(70, 90), localname=txt(90, 110), location=txt(110, 150)))
    nch = struct.unpack("<h", b[150:152])[0]
    nl = struct.unpack("<i", b[152:156])[0]
    if nch < 1 or nch > 64 or nl < 0 or 156 + nl > len(b):
        raise ValueError("not a Radio-SkyPipe .spd file (header not recognised)")
    note = b[156:156 + nl].decode("latin-1", "replace")
    meta["note"] = note
    names = []
    for i in range(nch):
        m = re.search(r"CHL%d([^\xff\xc8]*)" % i, note)
        names.append(m.group(1).strip() if m and m.group(1).strip() else "CH %d" % (i + 1))
    m = re.search(r"Requested Sample Period:\s*\W?(\d+)", note)
    if m:
        meta["sample_ms"] = int(m.group(1))
    meta["logged_ut"] = "Logged Using UT" in note
    d = np.frombuffer(b[156 + nl:], dtype="<f8")
    n = len(d) // (nch + 1)
    d = d[:n * (nch + 1)].reshape(n, nch + 1)
    ok = np.isfinite(d[:, 0]) & (d[:, 0] > 20000) & (d[:, 0] < 80000)
    d = d[ok]
    t = ole_to_unix(d[:, 0])
    if not meta["logged_ut"] and tz:
        t = t + tz * 3600.0     # local time + zone -> UT (SkyPipe convention)
    return Recording(t, d[:, 1:], names, meta, path)


def _num(s):
    try:
        return float(s)
    except ValueError:
        return None


def read_text(path, lines=None):
    """CSV / TXT. Understands SuperSID files (# header + values or 'time, value'),
    Radio-SkyPipe text exports and generic 'time, value[, value...]' files where
    time is ISO text, an Excel/OLE serial, UNIX seconds or hours of day. lines: read these lines
    instead of the file (used to look at just the start and end of a big file)."""
    meta = {"format": "text"}
    rows = []
    hdr = {}
    names = None
    if lines is None:
        with open(path, "r", encoding="utf-8", errors="replace") as f:
            lines = f.read().splitlines()
    fast = _fast_time_value(lines, path, meta)
    if fast is not None:
        return fast
    if True:
        import csv as _csv
        for line in lines:
            raw = line.rstrip("\r\n")
            s = raw.strip()
            if not s:
                continue
            if s.startswith("#") or s.startswith(";"):
                m = re.match(r"[#;]\s*([A-Za-z_ ]+?)\s*[=:]\s*(.*)$", s)
                if m:
                    hdr[m.group(1).strip().lower().replace(" ", "_")] = m.group(2).strip()
                continue
            # keep empty fields: a blank cell is a missing value, not a reason to shift the columns (audit F02)
            # csv.reader understands quoted fields ("A, east") and keeps empty ones (audit F02/N01)
            if "," in s:
                parts = [p.strip() for p in next(_csv.reader([s]))]
            elif ";" in s:
                parts = [p.strip() for p in next(_csv.reader([s], delimiter=";"))]
            elif "\t" in raw:
                parts = [p.strip() for p in raw.lstrip(" ").split("\t")]
            else:
                parts = [p for p in re.split(r"\s{2,}", s) if p.strip() != ""]
                if len(parts) == 1 and " " in s and not re.match(r"^[\d.eE+-]+$", s):
                    parts = s.split()
            rows.append(parts)
    if hdr:
        meta["header"] = hdr
    if not rows:
        raise ValueError("no data lines")
    # heading line?
    if all(_num(p) is None for p in rows[0][1:]) and len(rows[0]) > 1 and _num(rows[0][0]) is None \
            and parse_time_string(rows[0][0]) is None:
        names = [p.strip() for p in rows[0][1:]]
        rows = rows[1:]
    # SuperSID (Stanford SOLAR Center / AAVSO software): station names and frequencies in the header
    st_names = None
    mfn = re.match(r"^[^_]+_([A-Za-z][A-Za-z0-9]*)_\d{4}-\d\d-\d\d", os.path.basename(path))
    if "stationsid" not in hdr and "stationid" not in hdr and "station" not in hdr and mfn and \
            ("utc_starttime" in hdr or "site" in hdr):
        hdr["stationid"] = mfn.group(1).upper()
    if "stations" in hdr and "stationsid" not in hdr:
        hdr["stationsid"] = hdr["stations"]
    if "stationsid" in hdr or "stationid" in hdr or "station" in hdr:
        ids = [x.strip() for x in re.split(r"[,;]", hdr.get("stationsid", hdr.get("stationid", hdr.get("station", ""))))
               if x.strip()]
        fr = [x.strip() for x in re.split(r"[,;]", hdr.get("frequencies", hdr.get("frequency", ""))) if x.strip()]
        st_names = ["%s %s kHz" % (i, ("%.2f" % (float(f) / 1000)).rstrip("0").rstrip(".")) if k < len(fr) and _num(fr[k])
                    else i for k, (i, f) in enumerate(zip(ids, fr + [""] * len(ids)))] or None
    for key in ("latitude", "longitude"):
        if key in hdr and _num(hdr[key]) is not None:
            meta[key] = _num(hdr[key])
    if ("utc_starttime" in hdr or "utc_start_time" in hdr) and parse_time_string(rows[0][0]) is None \
            and any(_num(p) is not None for p in rows[0]):
        # SuperSID raw/values-only format: every line is measurements (blank cells allowed), times come
        # from the header (audit N01)
        t0 = parse_time_string(hdr.get("utc_starttime", hdr.get("utc_start_time")))
        dt = float(hdr.get("loginterval", hdr.get("log_interval", "5")))
        w = max(len(r) for r in rows)
        V = np.full((len(rows), w), np.nan)
        for i, r in enumerate(rows):
            for k, p in enumerate(r):
                x = _num(p)
                if x is not None:
                    V[i, k] = x
        t = t0 + dt * np.arange(len(rows))
        meta["format"] = "SuperSID"
        if st_names and len(st_names) > w:
            V = np.hstack([V, np.full((len(V), len(st_names) - w), np.nan)])
            w = len(st_names)
        nm = st_names if st_names and len(st_names) == w else ["Station %d" % (k + 1) for k in range(w)]
        return Recording(t, V, nm, meta, path)
    # time column(s): ISO date + time may be split in two columns
    t = []
    vals = []
    for r in rows:
        tt = None
        k = 1
        if len(r) >= 2 and re.match(r"^\d{4}[-/]\d\d[-/]\d\d$|^\d\d/\d\d/\d{4}$", r[0].strip()):
            tt = parse_time_string(r[0] + " " + r[1])
            k = 2
        if tt is None:
            tt = parse_time_string(r[0])
            k = 1
        if tt is None:
            x = _num(r[0])
            if x is None:
                continue
            tt = x
            meta.setdefault("numeric_time", True)
            meta.setdefault("_numeric_rows", []).append(len(t))
        else:
            meta["iso_time"] = True
        vv = [_num(p) for p in r[k:]]
        if not vv or any(v is None for v in vv):
            vv = [v if v is not None else np.nan for v in vv]
            if not vv:
                continue
        t.append(tt)
        vals.append(vv)
    if not t:
        raise ValueError("no time,value lines recognised")
    bad = meta.pop("_numeric_rows", [])
    if meta.get("numeric_time") and meta.get("iso_time") and len(bad) <= 2 and len(t) > 100 * len(bad):
        # V2.0: one or two broken lines (a line cut short when the recording stopped, e.g. '55, 40603.8') in a
        # file of written-out times are left out instead of refusing the whole file (found on the author's
        # SuperSID files)
        for i in sorted(bad, reverse=True):
            del t[i]
            del vals[i]
        meta.pop("numeric_time", None)
        meta["broken_lines_left_out"] = len(bad)
    if meta.get("numeric_time") and meta.get("iso_time"):
        raise ValueError("this file mixes dates written out and plain numbers as times - it cannot be read safely "
                         "(audit F07)")
    w = max(len(v) for v in vals)
    V = np.full((len(vals), w), np.nan)
    for i, v in enumerate(vals):
        V[i, :len(v)] = v
    t = np.array(t, dtype=float)
    if names is not None and len(names) != V.shape[1]:
        if len(names) > V.shape[1]:            # trailing empty cells: keep a (missing) column for every name
            V = np.hstack([V, np.full((len(V), len(names) - V.shape[1]), np.nan)])
        else:
            names = list(names) + ["CH %d" % (k + 1) for k in range(len(names), V.shape[1])]
    if names is None and st_names and len(st_names) == V.shape[1]:
        names = st_names
        meta["format"] = "SuperSID (with times)"
    if meta.get("numeric_time"):
        if np.nanmedian(t) > 1e8:
            meta["time_kind"] = "UNIX seconds"
        elif 20000 < np.nanmedian(t) < 80000:
            t = ole_to_unix(t)
            meta["time_kind"] = "Excel/OLE date"
        else:
            # hours (or seconds) of day; date from header or file name
            d = date_from_name(path)
            if d is None:
                raise ValueError("the times are times of day, but there is no date in the file name - rename the "
                                 "file to include its date (e.g. ..._2026-06-15.csv)")
            scale = 3600.0 if np.nanmax(t) <= 25 else 1.0
            t = day_start(d) + t * scale
            meta["time_kind"] = "time of day"
    return Recording(t, V, names, meta, path)


_TV = re.compile(r"^\s*(\d{4}-\d\d-\d\d[ T]\d\d:\d\d:\d\d)(\.\d+)?\s*[,;\t]\s*(.*)$")


def _fast_time_value(lines, path, meta):
    """Quick reader for 'YYYY-MM-DD HH:MM:SS[.ffffff], value[, value ...]' files (SuperSID SID and
    extended formats). Station names come from the header (StationID / Stations + Frequencies) or the file name."""
    hdr_lines = [l for l in lines[:80] if l.startswith("#")]
    data = [l for l in lines if l.strip() and not l.startswith("#")]
    if not data or not _TV.match(data[0]) or not _TV.match(data[-1]):
        return None
    ncol = len(re.split(r"\s*[,;\t]\s*", _TV.match(data[0]).group(3).rstrip()))
    ts = []
    rows = []
    fr_s = []
    bad = 0
    for l in data:
        m = _TV.match(l)
        parts = re.split(r"\s*[,;\t]\s*", m.group(3).rstrip()) if m else []
        if not m or len(parts) != ncol or all(_num(x) is None for x in parts) or \
                not re.match(r"^\d{4}-\d\d-\d\d \d\d:\d\d:\d\d$", m.group(1).replace("T", " ")):
            bad += 1                     # a damaged line (e.g. two lines written over each other)
            if bad > max(5, 0.01 * len(data)):
                return None
            continue
        ts.append(m.group(1).replace("T", " "))
        fr_s.append(float(m.group(2)) if m.group(2) else 0.0)
        rows.append(parts)
    try:
        # whole seconds from the date and time, plus the fraction of a second (audit F03)
        t = np.array(ts, dtype="datetime64[s]").astype("int64").astype(float) + np.array(fr_s, dtype=float)
        V = np.array([[_num(x) if _num(x) is not None else np.nan for x in r] for r in rows], dtype=float)
    except ValueError:
        return None
    meta["damaged_lines"] = bad
    hdr = {}
    for l in hdr_lines:
        m = re.match(r"[#;]\s*([A-Za-z_ ]+?)\s*[=:]\s*(.*)$", l)
        if m:
            hdr[m.group(1).strip().lower().replace(" ", "_")] = m.group(2).strip()
    meta["header"] = hdr
    ids = [x.strip() for x in re.split(r"[,;]", hdr.get("stations", hdr.get("stationsid", hdr.get(
        "stationid", hdr.get("station", ""))))) if x.strip()]
    mfn = re.match(r"^[^_]+_([A-Za-z][A-Za-z0-9]*)_\d{4}-\d\d-\d\d", os.path.basename(path))
    if not ids and mfn and hdr:
        ids = [mfn.group(1).upper()]
    fr = [x.strip() for x in re.split(r"[,;]", hdr.get("frequencies", hdr.get("frequency", ""))) if x.strip()]
    raw = " (raw)" if hdr.get("logtype", "").lower().startswith("raw") else ""
    names = []
    for k in range(ncol):
        i = ids[k] if k < len(ids) else ("CH %d" % (k + 1) if ncol > 1 or not ids else ids[0])
        f = _num(fr[k]) if k < len(fr) else None
        names.append(("%s %s kHz" % (i, ("%.2f" % (f / 1000)).rstrip("0").rstrip(".")) if f else i) + raw)
    if not hdr:
        names = ["CH %d" % (k + 1) for k in range(ncol)]
    meta["format"] = ("SuperSID" + (" extended" if ncol > 1 else " (SID format)")) if hdr else "time, value"
    for key in ("latitude", "longitude"):
        if _num(hdr.get(key, "x")) is not None:
            meta[key] = _num(hdr[key])
    return Recording(t, V, names, meta, path)


def date_from_name(path):
    b = os.path.basename(path)
    for pat, f in ((r"UT(\d{6})", "%y%m%d"), (r"(20\d{6})", "%Y%m%d"), (r"(20\d\d-\d\d-\d\d)", "%Y-%m-%d"),
                   (r"(?<!\d)(\d{6})(?!\d)", "%y%m%d")):
        m = re.search(pat, b)
        if m:
            try:
                return _dt.datetime.strptime(m.group(1), f).date()
            except ValueError:
                pass
    return None


def read_any(path):
    ext = os.path.splitext(path)[1].lower()
    if ext == ".spd":
        r = read_spd(path)
        if SPD_BST["on"] and len(r.t):
            r.t = r.t - 3600.0 * bst_mask(r.t)
        return r
    if ext in SHOT_EXT_E:
        return read_screenshot(path)
    if ext in (".csv", ".txt", ".dat", ".log", ".tsv"):
        return read_text(path)
    with open(path, "rb") as f:
        head = f.read(16)
    if re.match(rb"^\d{10}", head):
        return read_spd(path)
    return read_text(path)


SHOT_EXT_E = (".jpg", ".jpeg", ".png", ".bmp", ".gif")
DATA_EXT = (".spd", ".csv", ".txt", ".dat", ".tsv") + SHOT_EXT_E
SPD_BST = {"on": False}


import threading as _threading
_FC_LOCK = _threading.RLock()


class Cancelled(Exception):
    """Raised (through Library.on_read) when the person presses Cancel."""


def _not_a_recording(p):
    """True for text files SuperSID keeps beside its recordings that are not recordings: NOAA SWPC event
    lists ('20250311events.txt', starting ':Product:') and similar reports (V2.0 - found on the author's
    SuperSID folder, where they had been listed as stations)."""
    try:
        with open(p, "r", errors="replace") as f:
            head = f.read(400)
    except OSError:
        return False
    h = head.lstrip()
    return h.startswith(":Product:") or ("Space Weather Prediction Center" in head and "#Event" in head)


class Library:
    """All recordings in a folder (searched recursively), indexed by UT date."""

    def __init__(self):
        self.files = {}         # date -> [paths]
        self.cache = {}         # date -> (t, v) for the selected channel
        self.cache_order = []
        self.channel = 0
        self.root = ""
        self.extra = []         # files opened one by one
        self.messages = []
        self.names = {}         # path -> channel names in that file
        self.all_names = []     # every channel (station) name in the folder, in order of first appearance
        self.volts = True       # Radio-SkyPipe (UKRAA) volts: input-limit clipping applies
        self.shots = False      # screenshots of strip charts
        self.units = "V"
        self.fcache = {}        # path -> what read_any returned (every channel), newest last
        self.fbytes = {}        # path -> rough memory of that file in fcache
        self.spill = {}         # date -> files only listed there because they may run past midnight
        self.on_read = None     # called with the path before a file is really read (progress display)
        self.reads = 0          # files really read so far
        self.rx_roots = []      # folders opened, one or more receivers each (V1.8: several receivers at once)
        self.rx_user_names = {} # receiver key -> name chosen by the user (Receivers window)
        self.st_rx = {}         # station name as listed -> receiver name
        self.st_base = {}       # station name as listed -> name in its own files

    def snapshot(self, channel=None):
        """A copy for a background job: same files, station names, receiver kind and file cache, its own
        day cache and station, so the job always reads the station it was started for (audit F01)."""
        import copy as _copy
        s = _copy.copy(self)
        s.files = {d: list(ps) for d, ps in self.files.items()}
        s.names = dict(self.names)
        s.all_names = list(self.all_names)
        s.extra = list(self.extra)
        s.rx_roots = list(getattr(self, "rx_roots", []))
        s.cache = {}
        s.cache_order = []
        s.messages = []
        s.on_read = None
        s._parent = self              # progress and Cancel of the job still reach the copy
        if channel is not None:
            s.channel = channel
        return s

    def read_file(self, p):
        """read_any with a cache of the most recent files (a screenshot holds every station, so
        it is read once, not once per station)."""
        with _FC_LOCK:
            r = self.fcache.pop(p, None)
        if r is None:
            cb = self.on_read or getattr(getattr(self, "_parent", None), "on_read", None)
            if cb:
                try:
                    cb(p)
                except Cancelled:
                    raise
                except Exception:
                    pass
            try:
                r = read_any(p)
            except MemoryError:
                # out of memory: drop everything held and try once more
                with _FC_LOCK:
                    self.fcache.clear()
                    self.fbytes = {}
                if hasattr(self, "cache"):
                    self.cache.clear()
                import gc
                gc.collect()
                self.messages.append("Memory ran short reading %s: files held in memory were released."
                                     % os.path.basename(p))
                r = read_any(p)
            self.reads += 1
        with _FC_LOCK:
            fb = getattr(self, "fbytes", None)
            if fb is None:
                fb = self.fbytes = {}
            if p not in fb:
                fb[p] = obj_nbytes(r)
            self.fcache[p] = r
            cap = MEM_CAP["bytes"]
            # oldest first out, until both the number of files and the memory are within limits
            while len(self.fcache) > 1 and (len(self.fcache) > 3000 or sum(fb.get(k, 0) for k in self.fcache) > cap):
                k = next(iter(self.fcache))
                self.fcache.pop(k)
                fb.pop(k, None)
        return r

    def memory_used(self):
        """Bytes held by files kept in memory, and the limit."""
        with _FC_LOCK:
            fb = getattr(self, "fbytes", {}) or {}
            return sum(fb.get(k, 0) for k in self.fcache), MEM_CAP["bytes"]

    def to_read(self, days, channel=None):
        """How many files of these days are not yet in memory (for progress bars) - only the files that hold
        the station being analysed, as no others are read."""
        ch = self.channel if channel is None else channel
        want = self.all_names[ch] if ch < len(self.all_names) else None
        ps = set()
        for d in days:
            for p in self.files.get(d, []):
                known = self.names.get(p)
                if want is not None and known and len(self.all_names) > 1 and want not in known:
                    continue
                if p not in self.fcache:
                    ps.add(p)
        return len(ps)

    def receiver_of(self, p):
        """The kind of receiver a file comes from, from what it is."""
        x = p.lower()
        if x.endswith(".spd"):
            return "UKRAA VLF receiver (Radio-SkyPipe)"
        if x.endswith(SHOT_EXT_E):
            return "LRO 134 cm loop antenna (screenshot)"
        try:
            with open(p, "r", errors="replace") as f:
                head = "".join(f.readline() for _ in range(40)).lower()
        except OSError:
            head = ""
        if "supersid" in head or "stations" in head or "stationid" in head or "logtype" in head:
            return "SuperSID"
        return "Text / CSV file"

    def clear(self):
        self.__init__()

    def scan(self, root, progress=None, cancel=None):
        """Index every recording under root. progress(stage, done, total, name) is called as it goes
        (stage 'find' while listing the folders, 'read' while reading the files); cancel() returning
        True stops the scan (returns None)."""
        self.root = root
        self.rx_roots = [root]
        self.files = {}
        self.names = {}
        self.cache = {}
        self.cache_order = []
        self.fcache = {}
        self.fbytes = {}
        self.spill = {}
        self.messages = []
        paths = []
        for dp, dn, fn in os.walk(root):
            dn.sort()
            for f in sorted(fn):
                if f.lower().endswith(DATA_EXT):
                    paths.append(os.path.join(dp, f))
            if cancel and cancel():
                return None
            if progress:
                progress("find", len(paths), 0, dp)
        n = len(paths)
        last = 0.0
        for i, p in enumerate(paths):
            if cancel and cancel():
                return None
            self._index(p)
            now = time.time()
            if progress and (now - last > 0.1 or i == n - 1):
                last = now
                progress("read", i + 1, n, p)
        for p in self.extra:
            self._index(p)
        self._kind()
        return n

    def copy_for_adding(self):
        """A copy to add another folder to in the background: same index, its own lists, so a cancelled
        or failed add leaves the loaded recordings exactly as they were."""
        s = self.snapshot()
        s._parent = None
        s.spill = {d: set(v) for d, v in self.spill.items()}
        s.base_names = dict(self.__dict__.get("base_names", {}))
        s.rx_user_names = dict(getattr(self, "rx_user_names", {}))
        return s

    def add_folder(self, root, progress=None, cancel=None):
        """Index every recording under root as one more receiver (or several, if it holds more than one
        kind), keeping what is already loaded. Returns the number of files, or None if cancelled."""
        root = os.path.normpath(root)
        if any(os.path.normcase(root) == os.path.normcase(os.path.normpath(r)) for r in self.rx_roots):
            raise ValueError("this folder is already loaded")
        paths = []
        for dp, dn, fn in os.walk(root):
            dn.sort()
            for f in sorted(fn):
                if f.lower().endswith(DATA_EXT):
                    paths.append(os.path.join(dp, f))
            if cancel and cancel():
                return None
            if progress:
                progress("find", len(paths), 0, dp)
        n = len(paths)
        last = 0.0
        for i, p in enumerate(paths):
            if cancel and cancel():
                return None
            self._index(p)
            now = time.time()
            if progress and (now - last > 0.1 or i == n - 1):
                last = now
                progress("read", i + 1, n, p)
        self.rx_roots.append(root)
        if not self.root:
            self.root = root
        self.cache = {}
        self.cache_order = []
        self._kind()
        return n

    def rx_key(self, p):
        """Which receiver a file belongs to: (the loaded folder it is in, or 'files' for files opened one
        by one, and the kind of receiver)."""
        tag = self._rx_tag(p)
        np_ = os.path.normcase(os.path.normpath(p))
        best = ""
        for r in getattr(self, "rx_roots", []):
            rr = os.path.normcase(os.path.normpath(r))
            if (np_.startswith(rr + os.sep) or np_.startswith(rr + "/")) and len(rr) > len(best):
                best = r
        return (best or "files", tag)

    def _rx_label_map(self, allp):
        """Receiver key -> name shown to the user: 'UKRAA', 'LRO loop', 'SuperSID', 'Text', with the
        folder name added when two receivers of one kind are loaded, unless the user named it."""
        keys = []
        firsts = {}
        for p in sorted(allp):
            k = self.rx_key(p)
            if k not in firsts:
                firsts[k] = p
                keys.append(k)
        kindname = {}
        rc = self.__dict__.setdefault("_recv_cache", {})
        for k in keys:
            if k[1] == "text":
                p = firsts[k]
                if p not in rc:
                    rc[p] = self.receiver_of(p)
                kindname[k] = "SuperSID" if rc[p] == "SuperSID" else "Text"
            else:
                kindname[k] = k[1]
        self._rx_kinds = dict(kindname)
        out = {}
        for k in keys:
            nm = (getattr(self, "rx_user_names", {}) or {}).get("%s|%s" % k)
            if not nm:
                nm = kindname[k]
                if sum(1 for j in keys if kindname[j] == kindname[k]) > 1:
                    nm += " (%s)" % (os.path.basename(k[0].rstrip("\\/")) or k[0] if k[0] != "files"
                                     else "single files")
            out[k] = nm
        return out

    def receivers(self):
        """Every loaded receiver: list of dicts with key, name, kind, folder, number of files, first and
        last day and its stations (as listed in the Station box)."""
        allp = sorted({p for v in self.files.values() for p in v})
        lab = self._rx_label_map(allp)
        kinds = getattr(self, "_rx_kinds", {})
        out = {}
        for d in sorted(self.files):
            for p in self.files[d]:
                k = self.rx_key(p)
                r = out.setdefault(k, {"key": "%s|%s" % k, "name": lab.get(k, k[1]), "kind": kinds.get(k, k[1]),
                                       "folder": k[0], "files": set(), "first": d, "last": d, "stations": []})
                r["files"].add(p)
                r["last"] = d
                for nm in self.names.get(p, []):
                    if nm not in r["stations"]:
                        r["stations"].append(nm)
        res = []
        for r in out.values():
            r["files"] = len(r["files"])
            res.append(r)
        return res

    def station_receiver(self, name):
        """Name of the receiver a station (as listed) comes from ('' if unknown)."""
        return self.st_rx.get(name, "")

    def station_base(self, name):
        """A station's own name, without the receiver added to it."""
        return self.st_base.get(name, name)

    @staticmethod
    def _rx_tag(p):
        x = p.lower()
        return "UKRAA" if x.endswith(".spd") else "LRO loop" if x.endswith(SHOT_EXT_E) else "text"

    def _kind(self):
        allp = [p for v in self.files.values() for p in v]
        # with recordings from more than one kind of receiver, the receiver becomes part of every station's
        # name ('NAA [UKRAA]', 'NAA [text]'), so volts and uncalibrated levels never join one series (F01/F05)
        base = self.__dict__.setdefault("base_names", {})
        for p in set(allp):
            if p not in base:
                base[p] = list(self.names.get(p, []))
        # V1.8: every receiver loaded (each folder, and each kind within a folder) is kept apart: with more
        # than one, the receiver's name is added to every station's name ('NAA [UKRAA]', 'NAA [SuperSID]')
        lab = self._rx_label_map(set(allp))
        nrx = len(lab)
        self.st_rx, self.st_base = {}, {}
        for p in set(allp):
            rn = lab.get(self.rx_key(p), "")
            self.names[p] = ["%s [%s]" % (n, rn) for n in base[p]] if nrx > 1 else list(base[p])
            for b, nm in zip(base[p], self.names[p]):
                self.st_rx[nm] = rn
                self.st_base[nm] = b
        seen = []
        for p in sorted(set(allp)):
            for nm in self.names.get(p, []):
                if nm not in seen:
                    seen.append(nm)
        self.all_names = seen or ["CH 1"]
        n = max(1, len(allp))
        self.volts = sum(1 for p in allp if p.lower().endswith(".spd")) > 0.5 * n
        self.shots = sum(1 for p in allp if p.lower().endswith(SHOT_EXT_E)) > 0.5 * n
        self.units = "V" if self.volts else "level"

    def add_files(self, paths):
        for p in paths:
            if p not in self.extra:
                self.extra.append(p)
            self._index(p)
        self.cache = {}
        self.cache_order = []
        self._kind()

    def _index(self, p):
        if p.lower().endswith(SHOT_EXT_E):
            sp = shot_span(p)
            if sp is None:
                return            # a picture that is not a dated screenshot
            self.names[p] = [c[0] for c in _SHOT_CFG["cfg"]["colours"]]
            for x in {to_date(sp[0]), to_date(sp[1] - 1)}:
                lst = self.files.setdefault(x, [])
                if p not in lst:
                    lst.append(p)
            return
        if p.lower().endswith(".txt") and _not_a_recording(p):
            self.messages.append("%s: a NOAA/SWPC event list or report, not a VLF recording - left out" %
                                 os.path.basename(p))
            return
        d = date_from_name(p)
        dates = [d] if d else []
        quick = self._quick_text(p) if not p.lower().endswith(".spd") else None
        if quick is not None:
            names, dates = quick
            self.names[p] = names
        elif not d or not p.lower().endswith(".spd"):
            try:
                r = read_any(p)
                self.names[p] = list(r.names)
                if len(r.t):
                    d0, d1 = to_date(r.t[0]), to_date(r.t[-1])
                    dates = []
                    x = d0
                    while x <= d1:
                        dates.append(x)
                        x += _dt.timedelta(days=1)
            except Exception as e:
                self.messages.append("%s: %s" % (os.path.basename(p), e))
                return
        elif p.lower().endswith(".spd"):
            # a SkyPipe file may run past midnight - index the next day too
            dates.append(d + _dt.timedelta(days=1))
            self.spill.setdefault(d + _dt.timedelta(days=1), set()).add(p)
            if SPD_BST.get("on"):
                # on UK summer time, the first hour of a file named for a day belongs to the day before in UT
                # (audit F04)
                dates.append(d - _dt.timedelta(days=1))
                self.spill.setdefault(d - _dt.timedelta(days=1), set()).add(p)
            if not self.names.get(p):
                try:
                    self.names[p] = list(read_spd(p).names)
                except Exception:
                    self.names[p] = ["CH 1"]
        for x in dates:
            lst = self.files.setdefault(x, [])
            if p not in lst:
                lst.append(p)

    @staticmethod
    def _quick_text(p, big=200000):
        """For a big text file, its station names and dates from its first and last lines only (reading
        thousands of whole SuperSID files just to index them took far too long). None: read it all."""
        try:
            size = os.path.getsize(p)
        except OSError:
            return None
        if size < big:
            return None
        try:
            with open(p, "rb") as f:
                head = f.read(12288).decode("utf-8", "replace").splitlines()[:-1]
                f.seek(max(0, size - 4096))
                tail = f.read().decode("utf-8", "replace").splitlines()[1:]
            hdr_lines = [s for s in head if s.strip().startswith(("#", ";"))]
            h = read_text(p, head)
            if not len(h.t):
                return None
            t0 = float(h.t[0])
            if h.meta.get("format") == "SuperSID":
                t1 = t0                         # SuperSID files hold one UT day
            else:
                first = [s for s in head if s.strip() and not s.strip().startswith(("#", ";"))][:1]
                tl = read_text(p, hdr_lines + first + tail)
                t1 = float(tl.t[-1]) if len(tl.t) else t0
            if not (0 < t0 < 4e9) or t1 < t0 or t1 - t0 > 400 * DAY:
                return None
            dates = []
            x, x1 = to_date(t0), to_date(t1)
            while x <= x1:
                dates.append(x)
                x += _dt.timedelta(days=1)
            return list(h.names), dates
        except Exception:
            return None

    def dates(self):
        """Dates that hold data (dates only reached by a file running past midnight are
        kept only if that file really has data on them)."""
        out = []
        for d in sorted(self.files):
            sp = self.spill.get(d)
            if sp and all(p in sp for p in self.files[d]):
                try:
                    t0 = day_start(d)
                    # listed if it holds any data at all (a short day is listed, not hidden - audit F04);
                    # the program opens on a day with plenty of data instead (App.after_open)
                    if not any(np.any((r.t >= t0) & (r.t < t0 + DAY)) for r in
                               (self.read_file(p) for p in self.files[d])):
                        continue
                except Cancelled:
                    raise
                except Exception:
                    continue
            out.append(d)
        return out

    def day(self, d, channel=None):
        """(t, v) for UT date d, all files joined, sorted, duplicates removed."""
        ch = self.channel if channel is None else channel
        key = (d, ch)
        with _FC_LOCK:
            hit = self.cache.get(key)
        if hit is not None:
            return hit
        t0 = day_start(d)
        T, V = [], []
        want0 = self.all_names[ch] if ch < len(self.all_names) else None
        for p in self.files.get(d, []):
            known = self.names.get(p)
            if want0 is not None and known and len(self.all_names) > 1 and want0 not in known:
                continue              # this file holds other stations only: not read at all (V2.0 - speed)
            try:
                r = self.read_file(p)
            except Cancelled:
                raise                 # Cancel must stop the job, not give an empty day
            except Exception as e:
                self.messages.append("%s: %s" % (os.path.basename(p), e))
                continue
            want = self.all_names[ch] if ch < len(self.all_names) else None
            nms = self.names.get(p) or list(r.names)
            if len(nms) != r.v.shape[1]:
                nms = list(r.names)
            if want is not None and want in nms:
                c = nms.index(want)
            elif (len(self.all_names) <= 1 or want is None) and r.v.shape[1] == 1:
                c = 0                 # single-channel files (e.g. UKRAA) - the only column
            elif len(self.all_names) <= 1 and ch < r.v.shape[1]:
                c = ch
            else:
                continue              # this file has no such station: never substitute another one
            m = (r.t >= t0) & (r.t < t0 + DAY) & np.isfinite(r.v[:, c])
            T.append(r.t[m])
            V.append(r.v[m, c])
        if T:
            t = np.concatenate(T)
            v = np.concatenate(V)
            o = np.argsort(t, kind="stable")
            t, v = t[o], v[o]
            if len(t) > 1:          # only exact repeats (overlapping files) are dropped
                keep = np.concatenate([[True], np.diff(t) > 1e-6])
                t, v = t[keep], v[keep]
            g = np.isfinite(v)
            t, v = t[g], v[g]
        else:
            t = np.zeros(0)
            v = np.zeros(0)
        with _FC_LOCK:
            self.cache[key] = (t, v)
            self.cache_order.append(key)
            while len(self.cache_order) > 60:
                self.cache.pop(self.cache_order.pop(0), None)
        return t, v

    def has_data(self, d):
        t, v = self.day(d)
        return len(t) > 10

    def may_hold(self, d, channel=None):
        """False only when every file of day d is known to hold other stations only, so the day can be
        skipped without reading anything (V2.0 - speed for stations that are only seen now and then)."""
        ch = self.channel if channel is None else channel
        if len(self.all_names) <= 1 or ch >= len(self.all_names):
            return True
        want = self.all_names[ch]
        for p in self.files.get(d, []):
            known = self.names.get(p)
            if not known or want in known:
                return True
        return False

    def channel_names(self):
        return list(self.all_names) or ["CH 1"]


# ---------------------------------------------------------------------------
# Basic signal tools
# ---------------------------------------------------------------------------
def bin_series(t, v, t0, step, n):
    """Mean of v in bins [t0+k*step, t0+(k+1)*step); NaN where empty."""
    out = np.full(n, np.nan)
    if len(t) == 0:
        return out
    k = np.floor((t - t0) / step).astype(int)
    m = (k >= 0) & (k < n) & np.isfinite(v)
    if not m.any():
        return out
    s = np.bincount(k[m], weights=v[m], minlength=n)
    c = np.bincount(k[m], minlength=n)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(c > 0, s / np.maximum(c, 1), np.nan)
    return out


def smooth_display(y, step_s, settings):
    """Smoothed copy of a trace for display only (the analysis always uses the unsmoothed data).
    The width is settings['smooth_min'] minutes; NaN gaps are respected (not bridged)."""
    y = np.asarray(y, dtype=float)
    try:
        m = float(settings.get("smooth_min", 0) or 0)
    except (TypeError, ValueError):
        m = 0.0
    if m <= 0 or len(y) < 3:
        return y
    w = int(round(m * 60.0 / max(1e-6, float(step_s))))
    if w < 2:
        return y
    meth = settings.get("smooth_method", "Moving average")
    if meth == "Running median":
        out = nan_running(y, w | 1, "median")
    elif meth == "Gaussian":
        sig = w / 2.355                      # width chosen = full width at half maximum
        h = int(3 * sig) + 1
        k = np.exp(-0.5 * (np.arange(-h, h + 1) / sig) ** 2)
        g = np.isfinite(y)
        num = np.convolve(np.where(g, y, 0.0), k, "same")
        den = np.convolve(g.astype(float), k, "same")
        with np.errstate(invalid="ignore", divide="ignore"):
            out = np.where(den > 0.2 * k.sum(), num / np.maximum(den, 1e-12), np.nan)
    else:
        out = nan_running(y, w | 1, "mean")
    out = np.asarray(out, dtype=float)
    out[~np.isfinite(y)] = np.nan
    return out


def smooth_label(settings):
    try:
        m = float(settings.get("smooth_min", 0) or 0)
    except (TypeError, ValueError):
        m = 0
    if m <= 0:
        return ""
    meth = settings.get("smooth_method", "Moving average").lower()
    return "smoothed %g min (%s)" % (m, meth)


def _station_files(lib, d=None, station=None, most=3):
    """A few files that hold a station (the one shown if not given) - on day d, or on any day."""
    names = getattr(lib, "all_names", None) or []
    nm = station
    if nm is None and names and getattr(lib, "channel", 0) < len(names):
        nm = names[lib.channel]
    if not nm or not getattr(lib, "files", None):
        return []
    days = [d] if d is not None else sorted(lib.files)
    out = []
    for dd in days:
        for p in lib.files.get(dd, []):
            if nm in (lib.names.get(p) or ()):
                out.append(p)
                if len(out) >= most:
                    return out
    return out


def receiver_kind(lib, d=None, station=None):
    """Which kind of receiver the open folder (or, with d, that day's files) comes from. With more than one
    receiver loaded, the receiver of the station shown (or of station) only (V2.0)."""
    if len(set(getattr(lib, "st_rx", {}).values())) > 1:
        ps = _station_files(lib, d, station)
        if ps:
            class _One:
                pass
            one = _One()
            one.files = {"x": ps}
            one.__dict__["_recv_cache"] = lib.__dict__.setdefault("_recv_cache", {})
            one.receiver_of = lib.receiver_of
            return receiver_kind(one, "x")
        if station == "" and d is None:
            return " + ".join(sorted(set(lib.st_rx.values())))
    if d is not None and getattr(lib, "files", None) and lib.files.get(d):
        ps = lib.files[d]
        kinds = []
        rc = lib.__dict__.setdefault("_recv_cache", {})
        for p in ps:
            x = p.lower()
            if x.endswith(".spd"):
                k = "UKRAA VLF receiver"
            elif x.endswith(SHOT_EXT_E):
                k = "LRO 134 cm loop antenna (screenshots)"
            else:
                if p not in rc:
                    rc[p] = lib.receiver_of(p)
                k = rc[p]                  # SuperSID, or a plain text / CSV file
            if k not in kinds:
                kinds.append(k)
        return " + ".join(kinds)
    if getattr(lib, "volts", False):
        return "UKRAA VLF receiver"
    if getattr(lib, "shots", False):
        return "LRO 134 cm loop antenna (screenshots)"
    if getattr(lib, "files", None):
        return "SuperSID"
    return "VLF receiver"


def nan_running(x, w, func="mean"):
    """Centred running mean / median ignoring NaN (w in samples, odd)."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    w = max(1, int(w) | 1)
    h = w // 2
    if func == "mean":
        g = np.isfinite(x)
        xs = np.where(g, x, 0.0)
        c1 = np.concatenate([[0], np.cumsum(xs)])
        c2 = np.concatenate([[0], np.cumsum(g)])
        i0 = np.clip(np.arange(n) - h, 0, n)
        i1 = np.clip(np.arange(n) + h + 1, 0, n)
        cnt = c2[i1] - c2[i0]
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(cnt > 0, (c1[i1] - c1[i0]) / np.maximum(cnt, 1), np.nan)
    pad = np.concatenate([np.full(h, np.nan), x, np.full(h, np.nan)])
    try:
        win = np.lib.stride_tricks.sliding_window_view(pad, w)
    except AttributeError:
        win = np.array([pad[i:i + w] for i in range(n)])
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        if func == "median":
            return np.nanmedian(win, axis=1)
        if func == "min":
            return np.nanmin(win, axis=1)
        if func == "max":
            return np.nanmax(win, axis=1)
        if func == "mad":
            med = np.nanmedian(win, axis=1)
            return 1.4826 * np.nanmedian(np.abs(win - med[:, None]), axis=1)
    raise ValueError(func)


def robust_sigma(x):
    x = np.asarray(x, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 3:
        return np.nan
    s = 1.4826 * np.median(np.abs(x - np.median(x)))
    if s <= 0:
        s = np.std(x)
    return s


def hampel(x, w=7, k=6.0):
    """Replace isolated spikes (> k robust sigmas from the running median) by the median."""
    med = nan_running(x, w, "median")
    dev = np.abs(x - med)
    s = robust_sigma(x - med)
    if not np.isfinite(s) or s == 0:
        return x.copy(), np.zeros(len(x), bool)
    bad = dev > k * s
    y = x.copy()
    y[bad] = med[bad]
    return y, bad


def fill_gaps(x, maxgap=None):
    """Linear interpolation over NaN (only gaps up to maxgap samples if given)."""
    x = np.asarray(x, dtype=float).copy()
    g = np.isfinite(x)
    if g.sum() < 2:
        return x
    idx = np.arange(len(x))
    y = np.interp(idx, idx[g], x[g])
    if maxgap is not None:
        # leave long gaps as NaN
        bad = ~g
        start = None
        for i in range(len(x) + 1):
            b = i < len(x) and bad[i]
            if b and start is None:
                start = i
            elif not b and start is not None:
                if i - start > maxgap or start == 0 or i == len(x):
                    y[start:i] = np.nan
                start = None
    return y


# ---------------------------------------------------------------------------
# Sun and path geometry
# ---------------------------------------------------------------------------
def solar_zenith(t, lat, lon):
    """Solar zenith angle (degrees) at UNIX time(s) t, latitude/longitude in degrees.
    Low-precision formulae of the Astronomical Almanac (good to ~0.01 deg)."""
    t = np.asarray(t, dtype=float)
    n = t / DAY + 2440587.5 - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360.0)
    g = np.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2 * g)
    eps = np.radians(23.439 - 4e-7 * n)
    ra = np.arctan2(np.cos(eps) * np.sin(lam), np.cos(lam))
    dec = np.arcsin(np.sin(eps) * np.sin(lam))
    gmst = np.radians(((18.697374558 + 24.06570982441908 * n) % 24.0) * 15.0)
    ha = gmst + np.radians(lon) - ra
    la = np.radians(lat)
    cz = np.sin(la) * np.sin(dec) + np.cos(la) * np.cos(dec) * np.cos(ha)
    return np.degrees(np.arccos(np.clip(cz, -1, 1)))


def great_circle_points(lat1, lon1, lat2, lon2, n=21):
    p1 = np.radians([lat1, lon1])
    p2 = np.radians([lat2, lon2])
    v1 = np.array([np.cos(p1[0]) * np.cos(p1[1]), np.cos(p1[0]) * np.sin(p1[1]), np.sin(p1[0])])
    v2 = np.array([np.cos(p2[0]) * np.cos(p2[1]), np.cos(p2[0]) * np.sin(p2[1]), np.sin(p2[0])])
    om = np.arccos(np.clip(np.dot(v1, v2), -1, 1))
    out = []
    for f in np.linspace(0, 1, n):
        if om < 1e-9:
            v = v1
        else:
            v = (np.sin((1 - f) * om) * v1 + np.sin(f * om) * v2) / np.sin(om)
        out.append((np.degrees(np.arcsin(v[2])), np.degrees(np.arctan2(v[1], v[0]))))
    return out


def path_length_km(lat1, lon1, lat2, lon2):
    a = np.radians([lat1, lon1, lat2, lon2])
    c = np.sin(a[0]) * np.sin(a[2]) + np.cos(a[0]) * np.cos(a[2]) * np.cos(a[3] - a[1])
    return 6371.0 * float(np.arccos(np.clip(c, -1, 1)))


D_REGION_SZA = 99.0      # sun still lights the D region (~80 km) up to about this zenith angle
GROUND_SZA = 90.833      # sunrise / sunset at the ground


class PathGeometry:
    def __init__(self, rx_lat, rx_lon, tx):
        self.rx = (rx_lat, rx_lon)
        self.tx = tx
        self.tx_pos = (tx[3], tx[4])
        self.points = great_circle_points(rx_lat, rx_lon, tx[3], tx[4], 21)
        self.length_km = path_length_km(rx_lat, rx_lon, tx[3], tx[4])
        self.mid = self.points[len(self.points) // 2]

    def daylight_fraction(self, t, sza_limit=GROUND_SZA):
        """Fraction (0-1) of the path with the sun above the limit (ground: sunrise)."""
        t = np.asarray(t, dtype=float)
        f = np.zeros(t.shape)
        for la, lo in self.points:
            f += solar_zenith(t, la, lo) < sza_limit
        return f / len(self.points)

    def mid_sza(self, t):
        return solar_zenith(t, *self.mid)

    def sun_times(self, d):
        """Sunrise/sunset (ground, UT) at Rx, Tx and path midpoint, and the times the
        path becomes fully/partly lit at D-region height."""
        t0 = day_start(d)
        t = t0 + np.arange(0, DAY + 60, 60.0)
        out = {}
        for name, (la, lo) in (("Rx", self.rx), ("Tx", self.tx_pos), ("Mid", self.mid)):
            z = solar_zenith(t, la, lo)
            up = z < GROUND_SZA
            rise = [t[i + 1] for i in range(len(t) - 1) if not up[i] and up[i + 1]]
            sets = [t[i + 1] for i in range(len(t) - 1) if up[i] and not up[i + 1]]
            out[name] = (rise[0] if rise else None, sets[-1] if sets else None, bool(up.all()), bool((~up).all()))
        f = self.daylight_fraction(t, GROUND_SZA)
        full = np.where(f >= 0.999)[0]
        out["path_full_day"] = (t[full[0]], t[full[-1]]) if len(full) else (None, None)
        fd = self.daylight_fraction(t, D_REGION_SZA)
        anyd = np.where(fd > 0)[0]
        out["path_D_lit"] = (t[anyd[0]], t[anyd[-1]]) if len(anyd) else (None, None)
        return out


def terminator_times(geom, d):
    st = geom.sun_times(d)
    ts = []
    for k in ("Rx", "Tx", "Mid"):
        r, s, _, _ = st[k]
        for x, lab in ((r, "sunrise"), (s, "sunset")):
            if x is not None:
                ts.append((x, "%s %s" % (k, lab)))
    return sorted(ts)


# ---------------------------------------------------------------------------
# Data quality
# ---------------------------------------------------------------------------
def quality_day(t, v, adc_max=2.44, floor=None):
    """Quality findings for one day of raw samples."""
    q = {"n": int(len(t)), "coverage": 0.0, "gaps": [], "clipped": 0, "spikes": 0, "flat": False,
         "median_dt": np.nan, "messages": []}
    if len(t) < 10:
        q["messages"].append("No data.")
        q["flat"] = True
        return q
    dt = np.diff(t)
    md = float(np.median(dt))
    q["median_dt"] = md
    q["coverage"] = float(min(1.0, len(t) * md / DAY))
    big = np.where(dt > max(3 * md, 30 if adc_max else 300))[0]
    for i in big:
        g = (t[i], t[i + 1], dt[i])
        q["gaps"].append(g)
    vmax = np.nanmax(v)
    if adc_max and vmax >= adc_max * 0.995:
        q["clipped"] = int(np.sum(v >= vmax - 1e-9))
        if q["clipped"] > 2:
            q["messages"].append("%d samples at the input limit (%.3f V): receiver output clipped." %
                                 (q["clipped"], vmax))
    y, bad = hampel(v, 9, 8.0)
    q["spikes"] = int(bad.sum())
    # dead receiver / no signal: tiny variation compared to a normal day
    lo, hi = np.nanpercentile(v, [5, 95])
    q["p5"], q["p95"] = float(lo), float(hi)
    q["range"] = float(hi - lo)
    scale = max(abs(hi), abs(lo), 1e-30)
    if (hi - lo < 0.008) if adc_max else (hi - lo <= 1e-3 * scale or hi == lo):
        q["flat"] = True
        q["messages"].append("Very little variation all day (5-95%% range %.4g): receiver or aerial "
                             "probably not working, or transmitter off all day." % (hi - lo))
    for a, b, g in q["gaps"]:
        msg = "Gap %s - %s UT (%s)" % (fmt_hm(a), fmt_hm(b), period_words(g))
        if abs(g - 3600) < 30:
            msg += " - exactly one hour: possibly a computer clock change (summer time?)"
        q["messages"].append(msg)
    if q["spikes"] > 0:
        q["messages"].append("%d isolated spikes (interference?) - removed before SID detection." % q["spikes"])
    return q


def find_tx_off(tb, vb, step):
    """Find periods when the transmitter was off the air: a sudden drop to a low,
    quiet level and a sudden return (as DHO38's maintenance breaks)."""
    out = []
    x = vb.copy()
    g = np.isfinite(x)
    if g.sum() < 30:
        return out
    d = np.diff(fill_gaps(x))
    s = robust_sigma(d)
    if not np.isfinite(s) or s == 0:
        return out
    lo = np.nanpercentile(x, 2)
    rng = np.nanpercentile(x, 98) - lo
    thr = max(8 * s, 0.15 * rng)
    downs = np.where(d < -thr)[0]
    ups = np.where(d > thr)[0]
    used_until = -1
    for i in downs:
        if i <= used_until:
            continue
        cand = ups[(ups > i) & (ups < i + int(4 * 3600 / step))]
        if not len(cand):
            continue
        j = cand[0]
        seg = x[i + 1:j + 1]
        if len(seg) < 2:
            continue
        before = np.nanmedian(x[max(0, i - 10):i + 1])
        after = np.nanmedian(x[j + 1:j + 11]) if j + 1 < len(x) else before
        level = np.nanmedian(seg)
        quiet = robust_sigma(seg) if len(seg) > 3 else 0
        if (before - level) > thr and (after - level) > thr and quiet < 0.5 * (before - level) \
                and level <= lo + 0.35 * rng:
            out.append((tb[i + 1], tb[j] + step))
            used_until = j
    return out


def find_dropouts(tb, vb, step, max_h=12.0):
    """Square drops to almost nothing and back (V1.9): the signal falls to under 30 % of the level just
    before within two samples, stays there, and jumps back to at least half that level within two samples.
    This is the transmitter or the receiver switching off and on (e.g. the 14 May 2026 SuperSID day), not the
    ionosphere: a SID changes the level over minutes and never takes it to nothing."""
    out = []
    x = np.asarray(vb, float)
    n = len(x)
    if np.isfinite(x).sum() < 30:
        return out
    noise = robust_sigma(np.diff(x[np.isfinite(x)]))
    if not np.isfinite(noise):
        return out
    i = 4
    lim = int(max_h * 3600 / step)
    while i < n - 1:
        pre = np.nanmedian(x[max(0, i - 6):i - 1]) if np.isfinite(x[max(0, i - 6):i - 1]).any() else np.nan
        if not (np.isfinite(pre) and pre > 0 and pre > 6 * noise and np.isfinite(x[i]) and x[i] < 0.3 * pre):
            i += 1
            continue
        if not (np.isfinite(x[i - 1]) and (x[i - 1] < 0.3 * pre or x[i - 2] >= 0.6 * pre or x[i - 1] >= 0.6 * pre)):
            i += 1
            continue
        j = i
        while j < n and j - i < lim and (not np.isfinite(x[j]) or x[j] < 0.5 * pre):
            j += 1
        if j >= n or j - i >= lim:
            i = j
            continue
        # the return must be sudden too: below 30 % at most two samples before reaching half
        k = j - 1
        while k > i and np.isfinite(x[k]) and x[k] >= 0.3 * pre:
            k -= 1
        if j - k <= 2:
            out.append((tb[i] - step / 2, tb[j - 1] + step / 2))
        i = j + 1
    return out


def find_steps(tb, vb, step, skip=()):
    """Sudden jumps of level in one sample that are not part of a dropout (V1.9): 8 times the usual
    sample-to-sample noise and at least 20 % of the level. Times are returned (UT seconds)."""
    x = np.asarray(vb, float)
    if np.isfinite(x).sum() < 30:
        return []
    d = np.diff(x)
    sd = robust_sigma(d[np.isfinite(d)])
    if not np.isfinite(sd) or sd <= 0:
        return []
    lvl = np.abs(nan_running(fill_gaps(x), max(3, int(3600 / step) | 1), "median"))
    big = np.where(np.isfinite(d) & (np.abs(d) > 8 * sd) & (np.abs(d) > 0.2 * np.maximum(lvl[1:], 1e-12)))[0]
    out = []
    for i in big:
        t = tb[i] + step / 2
        if any(a - 2 * step <= t <= b + 2 * step for a, b in skip):
            continue
        if out and t - out[-1] < 3 * step:
            continue
        out.append(t)
    return out


def flag_artefacts(dd, step):
    """Mark SID candidates that start, peak or end within 10 minutes of a dropout, a transmitter-off period
    or a sudden step: the change is then most likely the equipment, not the Sun (V1.9)."""
    edges = []
    for a, b in list(dd.tx_off) + list(getattr(dd, "dropouts", [])):
        edges += [(a, "signal dropout" if (a, b) in getattr(dd, "dropouts", []) else "transmitter-off period"),
                  (b, "signal dropout" if (a, b) in getattr(dd, "dropouts", []) else "transmitter-off period")]
    edges += [(t, "sudden step in the signal") for t in getattr(dd, "steps", [])]
    for e in dd.events:
        e.artefact = ""
        for t, what in edges:
            # the rise of a candidate (start to peak) coinciding with an equipment change; a step at the end of
            # a SID may be its own sharp recovery, so only the rise is tested
            if e.start - 600 <= t <= e.peak + 300:
                e.artefact = what
                if "equipment" not in " ".join(e.notes):
                    e.notes.append("next to a %s (equipment, not solar)" % what)
                break


def assess_day(dd):
    """Warnings about a station-day, most serious first: list of (severity, title, text); severity 'high'
    means the day's SIDs should not be trusted without a look (the program shows these in a pop-up)."""
    w = []
    lit = (dd.daylight >= 0.5) if dd.daylight is not None else np.ones(len(dd.tb), bool)
    t0 = day_start(dd.date)
    hours = lambda spans: sum(b - a for a, b in spans) / 3600.0
    dl_drop = [(a, b) for a, b in dd.dropouts if lit[min(len(lit) - 1, max(0, int((a - t0) / (DAY / len(lit)))))]]
    if dd.dropouts:
        sev = "high" if len(dd.dropouts) >= 3 or hours(dd.dropouts) > 0.5 or dl_drop else "medium"
        w.append((sev, "Signal drops to nothing and back (%d time%s, %.0f min)" % (
            len(dd.dropouts), "" if len(dd.dropouts) == 1 else "s", 60 * hours(dd.dropouts)),
            "The signal falls to almost nothing and jumps straight back, in square steps, at %s UT. This is the "
            "transmitter or the receiver switching off and on (or a loose connection, or the computer missing "
            "samples), not the ionosphere: a SID changes the level over several minutes and never takes it to "
            "nothing. These times are left out of the analysis, and any SID candidate next to them is marked "
            "'Doubtful'. A GOES flare at the same time is a coincidence, not a detection." %
            ", ".join("%s–%s" % (fmt_hm(a), fmt_hm(b)) for a, b in dd.dropouts[:8]) +
            (" ..." if len(dd.dropouts) > 8 else "")))
    if len(dd.steps) >= 3:
        w.append(("high" if len(dd.steps) >= 6 else "medium", "Sudden steps in the signal (%d)" % len(dd.steps),
                  "The level jumps suddenly %d times (at %s UT). Steps in one sample are made by equipment - "
                  "gain or aerial changes, interference switching on and off - not by the Sun." % (
                      len(dd.steps), ", ".join(fmt_hm(t) for t in dd.steps[:6]))))
    if dd.tx_off:
        w.append(("medium", "Transmitter off or signal lost (%d period%s)" % (len(dd.tx_off),
                                                                             "" if len(dd.tx_off) == 1 else "s"),
                  "No usable signal %s UT (left out). Transmitters have maintenance breaks; check the "
                  "transmitter's schedule if this repeats." % ", ".join("%s–%s" % (fmt_hm(a), fmt_hm(b))
                                                                        for a, b in dd.tx_off[:6])))
    q = dd.quality or {}
    if q.get("flat"):
        w.append(("high", "Almost no variation all day",
                  "The receiver or aerial was probably not working, or the transmitter was off all day. Nothing "
                  "on this day can be trusted."))
    cov = float(np.isfinite(dd.vb).mean()) if dd.vb is not None and len(dd.vb) else 0.0
    if cov < 0.5:
        w.append(("medium", "Only %.0f %% of the day recorded" % (100 * cov),
                  "Gaps hide SIDs and make the quiet-day comparison weaker."))
    if q.get("clipped", 0):
        w.append(("medium", "Signal at the input limit",
                  "Some samples reached the receiver's input limit (interference); they are left out."))
    if q.get("spikes", 0) > 50:
        w.append(("low", "Many spikes (%d)" % q["spikes"],
                  "Short spikes, usually local interference; removed before SID detection."))
    if "running median" in (dd.qdc_note or ""):
        w.append(("low", "No quiet-day curve", "Too few neighbouring days, so this day is compared with its own "
                  "3-hour running median: slow SIDs are harder to see and the scores are less reliable."))
    doubt = [e for e in dd.events if getattr(e, "artefact", "") and (e.flare is not None or e.base_score >= 45)]
    if doubt:
        w.append(("high" if any(e.flare is not None for e in doubt) else "medium",
                  "%d SID candidate%s next to equipment changes" % (len(doubt), "" if len(doubt) == 1 else "s"),
                  "At %s UT the change sits next to a dropout, step or transmitter-off period, so it is marked "
                  "'Doubtful' even %s." % (", ".join(fmt_hm(e.peak) for e in doubt[:6]),
                                          "though a GOES flare happened then" if any(e.flare is not None
                                                                                       for e in doubt)
                                          else "if its shape looks like a SID")))
    order = {"high": 0, "medium": 1, "low": 2}
    w.sort(key=lambda x: order[x[0]])
    return w


def _pct(a, b):
    return 100.0 * (a / b - 1.0) if b else np.nan


def interpret_day(dd, geom, settings=None, note=""):
    """Plain-language reading of one station-day trace (V1.9): what it shows, how it behaved through the
    day, the SIDs and flares, the warnings, and how far the day can be trusted. Returns a list of
    (heading, text) paragraphs."""
    out = []
    tx = geom.tx
    stn = getattr(dd, "station_base", "") or getattr(dd, "station", "") or tx[0]
    rx = getattr(dd, "receiver_name", "") or getattr(dd, "receiver", "") or "receiver"
    cov = float(np.isfinite(dd.vb).mean()) if dd.vb is not None and len(dd.vb) else 0.0
    out.append(("What this trace is",
                "%s, station %s: the signal of %s (%.2f kHz, %s) received over a %.0f km path on %s. %.0f %% of "
                "the day has data." % (rx, stn, tx[0], tx[1], tx[2], geom.length_km, dd.date.strftime("%d %B %Y"),
                                       100 * cov)))
    if cov < 0.05 or dd.daylight is None:
        out.append(("Reading", "There is too little data on this day to say anything about it."))
        return out
    lit = dd.daylight >= 0.999
    dark = dd.daylight <= 0.001
    y = dd.vclean
    day_m = np.nanmedian(y[lit]) if np.isfinite(y[lit]).sum() > 30 else np.nan
    ngt_m = np.nanmedian(y[dark]) if np.isfinite(y[dark]).sum() > 30 else np.nan
    u = " V" if dd.units == "V" else ""
    txt = []
    if np.isfinite(day_m) and np.isfinite(ngt_m):
        ch = _pct(day_m, ngt_m)
        txt.append("With the whole path in daylight the median level was %.4g%s, at night %.4g%s (%s%.0f %%). " % (
            day_m, u, ngt_m, u, "+" if ch >= 0 else "", ch))
        txt.append("A clear day/night difference shows the receiver is following the ionosphere: in daylight the "
                   "D region lowers the reflection height and changes the level. " if abs(ch) > 10 else
                   "The day and night levels are similar: on a short path, or near midsummer or midwinter, this "
                   "can be normal; otherwise check the aerial and gain. ")
    elif np.isfinite(day_m):
        txt.append("The path was in daylight for the whole record, median level %.4g%s. " % (day_m, u))
    if dd.terminators:
        txt.append("Sunrise and sunset along the path (the dotted lines) usually make dips or steps that repeat "
                   "every day at those times; they are not SIDs. ")
    hp = y - nan_running(fill_gaps(y), max(3, int(3600 / max(1.0, float((settings or {}).get("bin_s", 60)))) | 1),
                         "median") if np.isfinite(y).sum() > 30 else None
    if hp is not None:
        nd = robust_sigma(hp[lit & np.isfinite(hp)]) if (lit & np.isfinite(hp)).sum() > 30 else np.nan
        nn = robust_sigma(hp[dark & np.isfinite(hp)]) if (dark & np.isfinite(hp)).sum() > 30 else np.nan
        if np.isfinite(nd) and np.isfinite(nn) and nd > 0:
            txt.append("The signal is %s at night than in daylight (short-term scatter %.2g against %.2g), as is usual "
                       "for VLF; SIDs are looked for in daylight, against the daytime scatter. " % (
                           "noisier" if nn > nd else "quieter", nn, nd))
    out.append(("Through the day", "".join(txt)))
    good = [e for e in dd.events if e.score >= 45 and not getattr(e, "artefact", "") and not
            getattr(e, "recurring", False) and max(e.daylight, e.daylight_peak) >= 0.5]
    linked = [e for e in good if e.flare is not None]
    doubt = [e for e in dd.events if getattr(e, "artefact", "")]
    fr = [x for x in (dd.flare_response or []) if x["daylight"] >= 0.5 and np.isfinite(x["z"])]
    big = [x for x in fr if x["flare"]["cls"][:1] in "MX"]
    t = []
    if not good:
        t.append("No SID candidate stands out on this day. ")
    else:
        t.append("%d SID candidate%s scored 45 or more in daylight; %d at the time of a GOES flare. " % (
            len(good), "" if len(good) == 1 else "s", len(linked)))
        best = max(good, key=lambda e: e.score)
        t.append("The strongest, at %s UT (score %.0f), %s over %.0f minutes and took %.0f minutes to return%s. " % (
            fmt_hm(best.peak), best.score, "rose" if best.amp > 0 else "fell", best.rise_min, best.decay_min,
            (" - it matches a GOES %s flare" % best.flare["cls"]) if best.flare is not None else ""))
    if dd.goes is None:
        t.append("No GOES data was used for this day, so no candidate could be checked against a flare. ")
    elif fr:
        seen = [x for x in fr if x["seen"]]
        t.append("%d GOES flare%s happened while the path was in daylight; the signal changed clearly (|z| at least 3) "
                 "at %d of them. " % (len(fr), "" if len(fr) == 1 else "s", len(seen)))
        if big:
            miss = [x for x in big if not x["seen"]]
            if miss:
                t.append("No clear change at the %s flare%s (%s UT): at this receiver even M flares are missed about "
                         "half the time (see the calibration in the manual). " % (
                             ", ".join(x["flare"]["cls"] for x in miss), "" if len(miss) == 1 else "s",
                             ", ".join(fmt_hm(x["flare"]["peak"]) for x in miss)))
    if doubt:
        t.append("%d candidate%s next to equipment changes %s marked Doubtful. " % (
            len(doubt), "" if len(doubt) == 1 else "s", "is" if len(doubt) == 1 else "are"))
    out.append(("SIDs and flares", "".join(t)))
    w = getattr(dd, "warnings", None) or assess_day(dd)
    if w:
        out.append(("Cautions", " ".join("%s: %s" % (ti, tx_) for sev, ti, tx_ in w if sev in ("high", "medium"))
                    or " ".join(ti + "." for sev, ti, tx_ in w)))
    hi = [x for x in w if x[0] == "high"]
    if hi or (dd.quality or {}).get("flat"):
        v = "Use this day with care: the warnings above can imitate SIDs or hide them. Look at the trace before " \
            "counting anything from it."
    elif w:
        v = "A usable day with minor problems (see the cautions)."
    else:
        v = "A good, clean day: its SID candidates and flare checks can be trusted as far as the method allows."
    if linked and not hi:
        v += " The flare-linked SID%s %s the best evidence on this day." % ("" if len(linked) == 1 else "s",
                                                                       "is" if len(linked) == 1 else "are")
    out.append(("Overall", v))
    if note:
        out.append(("Your notes for this day", note))
    return out


def interpret_event(dd, ev, geom, others=()):
    """Plain-language reading of one SID candidate (V1.9). others: other stations that saw the same flare."""
    p = []
    sign = "rise" if ev.amp > 0 else "fall"
    shape_ok = 2 <= ev.rise_min <= 30 and ev.decay_min >= ev.rise_min * 0.8
    p.append("A %s of %s starting %s UT, largest at %s, over in about %.0f minutes. " % (
        sign, ("%+.4f V" % ev.amp) if dd.units == "V" else "%+.3g" % ev.amp, fmt_hm(ev.start), fmt_hm(ev.peak),
        (ev.end - ev.start) / 60.0))
    p.append(("The shape is typical of a SID: a quick %s (%.0f min) and a slower return (%.0f min). " if shape_ok else
              "The shape is not quite typical of a SID (a SID usually changes in 2-30 minutes and returns more "
              "slowly; here %.0f min and %.0f min). ") % ((sign, ev.rise_min, ev.decay_min) if shape_ok else
                                                           (ev.rise_min, ev.decay_min)))
    if ev.flare is not None:
        lag = getattr(ev, "lag_min", np.nan)
        p.append("It matches a GOES %s flare peaking at %s UT%s. " % (
            ev.flare["cls"], fmt_hm(ev.flare["peak"]),
            (" - the VLF peak came %+.0f min after the X-ray peak, %s" % (
                lag, "as expected (the ionosphere responds within minutes)" if -3 <= lag <= 15 else
                "an unusual delay, so the match may be chance")) if np.isfinite(lag) else ""))
        alts = getattr(ev, "flare_alts", [])
        if alts:
            p.append("Other flares fit the time too (%s), so which one caused it is uncertain. " %
                     ", ".join(f["cls"] for f in alts[:3]))
    else:
        p.append("No GOES flare is listed at this time. ")
    if others:
        p.append("The same flare also made a SID on %s - over a different path, which is strong evidence that the "
                 "change was solar. " % ", ".join(others[:4]))
    if getattr(ev, "artefact", ""):
        p.append("CAUTION: it sits next to a %s, so it is most likely the equipment, not the Sun. " % ev.artefact)
    if getattr(ev, "recurring", False):
        p.append("A change at this time happens on other days too, so it is probably local or a sunrise/sunset effect. ")
    if getattr(ev, "near_term_min", 999) < 45:
        p.append("It is within %.0f minutes of sunrise or sunset on the path, where the level changes every day. " %
                 ev.near_term_min)
    verdict = ("Probably equipment, not a SID." if getattr(ev, "artefact", "") else
               "A convincing SID." if ev.flare is not None and shape_ok and ev.score >= 70 and not
               getattr(ev, "recurring", False) else
               "Probably a SID." if ev.flare is not None and ev.score >= 45 else
               "Possibly a SID - no flare to confirm it." if ev.score >= 45 else "Weak: probably not a SID.")
    p.append("Reading: " + verdict)
    return "".join(p)


# ---------------------------------------------------------------------------
# Day analysis: binning, quiet-day curve, residuals
# ---------------------------------------------------------------------------
class DayData:
    """Everything worked out for one UT day."""

    def __init__(self):
        self.date = None
        self.t = None
        self.v = None
        self.tb = None
        self.vb = None
        self.vclean = None
        self.qdc = None
        self.qsig = None
        self.qdc_days = []
        self.qdc_rows = None
        self.terminators = []
        self.units = "V"
        self.qdc_note = ""
        self.resid = None
        self.z = None
        self.daylight = None
        self.dlit = None
        self.tx_off = []
        self.dropouts = []      # square drops to almost nothing and back (V1.9)
        self.steps = []         # sudden jumps of level (V1.9)
        self.warnings = []      # (severity, title, text) - see assess_day
        self.quality = {}
        self.events = []
        self.goes = None
        self.flare_response = []


def mask_clipped(t, v, vh, adc_max):
    """Blank whole bursts that reach the input limit (interference driving the receiver
    to its limit), plus a minute either side."""
    clip = v >= adc_max
    if not clip.any():
        return vh
    vh = vh.copy()
    ok = v[~clip]
    thr = np.percentile(ok, 99.0) if len(ok) > 100 else adc_max
    above = (v > thr) | clip
    # runs of 'above' that contain a clipped sample
    edges = np.diff(np.concatenate([[0], above.astype(int), [0]]))
    starts = np.where(edges == 1)[0]
    ends = np.where(edges == -1)[0]
    for a, b in zip(starts, ends):
        if clip[a:b].any():
            lo = np.searchsorted(t, t[a] - 60)
            hi = np.searchsorted(t, t[b - 1] + 60)
            vh[lo:hi] = np.nan
    return vh


def day_binned(lib, d, step, adc_max=2.44):
    t, v = lib.day(d)
    t0 = day_start(d)
    n = int(DAY // step)
    tb = t0 + (np.arange(n) + 0.5) * step
    if len(t) == 0:
        return tb, np.full(n, np.nan), t, v
    vh, _ = hampel(v, 9, 8.0)
    if adc_max:
        vh = mask_clipped(t, v, vh, adc_max)
    return tb, bin_series(t, vh, t0, step, n), t, v


def clean_binned(tb, vb, step, flat=False):
    """Remove transmitter-off periods; returns (clean series, list of off periods)."""
    if flat:
        return np.full(len(vb), np.nan), []
    off = find_tx_off(tb, vb, step)
    y = vb.copy()
    for a, b in off:
        y[(tb >= a - step) & (tb <= b + step)] = np.nan
    return y, off


def quiet_day_curve(lib, d, step, ndays=7, past_only=False, adc_max=2.44, exclude=None):
    """Median of the same time of day over nearby days (the quiet-day curve), its
    robust scatter, and the days used."""
    n = int(DAY // step)
    rows = []
    used = []
    for k in range(1, 40):
        for sgn in ((-1,) if past_only else (-1, 1)):
            dd = d + _dt.timedelta(days=sgn * k)
            if dd not in lib.files or (exclude and dd in exclude):
                continue
            if hasattr(lib, "may_hold") and not lib.may_hold(dd):
                continue          # no file of that day holds this station: nothing to read
            tb, vb, t, v = day_binned(lib, dd, step, adc_max)
            if np.isfinite(vb).sum() < 0.5 * n:
                continue
            lo, hi = np.nanpercentile(vb, [5, 95])
            if is_flat(lo, hi, is_volts(lib, dd)):
                continue
            y, _ = clean_binned(tb, vb, step)
            rows.append(y)
            used.append(dd)
            if len(used) >= 2 * ndays and not past_only or len(used) >= ndays and past_only:
                break
        if len(used) >= (ndays if past_only else 2 * ndays):
            break
    if len(rows) < 3:
        return None, None, used, None
    A = np.vstack(rows)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        q = np.nanmedian(A, axis=0)
        s = 1.4826 * np.nanmedian(np.abs(A - q[None, :]), axis=0)
    w = max(3, int(900 / step) | 1)
    q = nan_running(fill_gaps(q), w, "median")
    s = nan_running(fill_gaps(s), max(3, int(3600 / step) | 1), "median")
    return q, s, used, A


def analyse_day(lib, d, geom, settings, goes=None):
    """Full analysis of one day: returns DayData."""
    step = float(settings.get("bin_s", 60))
    dd = DayData()
    dd.date = d
    tb, vb, t, v = day_binned(lib, d, step, clip_of(lib, settings, d))
    dd.t, dd.v, dd.tb, dd.vb = t, v, tb, vb
    dd.units = ("V" if clip_of(lib, {}, d) is not None else "level") if lib.files.get(d) else \
        getattr(lib, "units", "V")
    dd.station = lib.all_names[lib.channel] if lib.channel < len(lib.all_names) else ""
    dd.receiver = receiver_kind(lib, d)
    if dd.station and len(getattr(lib, "all_names", [])) > 1 and getattr(lib, "st_rx", None):
        # several receivers: name only the receiver of the station shown (V2.0)
        mine = [p for p in lib.files.get(d, []) if dd.station in (lib.names.get(p) or ())]
        if mine:
            class _One:
                pass
            one = _One()
            one.files = {d: mine}
            one.__dict__["_recv_cache"] = lib.__dict__.setdefault("_recv_cache", {})
            one.receiver_of = lib.receiver_of
            try:
                dd.receiver = receiver_kind(one, d)
            except Exception:
                pass
    dd.quality = quality_day(t, v, clip_of(lib, settings, d))
    flat = dd.quality.get("flat", False)
    dd.vclean, dd.tx_off = clean_binned(tb, vb, step, flat)
    for a, b in dd.tx_off:
        dd.quality["messages"].append("Transmitter off (or signal lost) %s - %s UT: left out of the analysis." %
                                      (fmt_hm(a), fmt_hm(b)))
    # V1.9: square drops to (nearly) nothing and back - transmitter or receiver switching, not the ionosphere
    dd.dropouts = [x for x in find_dropouts(tb, vb, step)
                   if not any(x[0] < b + step and x[1] > a - step for a, b in dd.tx_off)]
    for a, b in dd.dropouts:
        dd.vclean[(tb >= a - step) & (tb <= b + step)] = np.nan
        dd.quality["messages"].append("Signal dropped to almost nothing and came straight back %s - %s UT "
                                      "(transmitter or receiver switching): left out of the analysis." %
                                      (fmt_hm(a), fmt_hm(b)))
    dd.steps = find_steps(tb, vb, step, dd.tx_off + dd.dropouts)
    q, s, used, dd.qdc_rows = quiet_day_curve(lib, d, step, int(settings.get("qdc_days", 7)),
                                 bool(settings.get("qdc_past_only", False)), clip_of(lib, settings, d))
    if q is None:
        w = int(3 * 3600 / step) | 1
        q = nan_running(fill_gaps(dd.vclean), w, "median")
        s = np.full(len(q), robust_sigma(np.diff(dd.vclean)) * 3)
        dd.qdc_note = "Too few neighbouring days: a 3-hour running median of this day is used instead of a quiet-day curve."
    else:
        dd.qdc_note = "Quiet-day curve: median of %d days (%s to %s)." % (
            len(used), min(used).isoformat(), max(used).isoformat())
        # match the level of this day (receiver gain drifts slowly)
        dif = dd.vclean - q
        off = np.nanmedian(dif) if np.isfinite(dif).any() else np.nan
        if np.isfinite(off):
            q = q + off
    dd.qdc, dd.qsig, dd.qdc_days = q, s, used
    dd.resid = dd.vclean - q
    noise = robust_sigma(np.diff(dd.vclean)) / math.sqrt(2) if np.isfinite(dd.vclean).sum() > 10 else np.nan
    floor = np.nanmax([noise * 2 if np.isfinite(noise) else 0, 1e-4])
    with np.errstate(invalid="ignore", divide="ignore"):
        dd.z = dd.resid / np.maximum(s, floor)
    dd.daylight = geom.daylight_fraction(tb, GROUND_SZA)
    dd.dlit = geom.daylight_fraction(tb, D_REGION_SZA)
    dd.terminators = terminator_times(geom, d)
    dd.events = detect_sids(dd, settings, geom)
    flag_artefacts(dd, step)
    dd.goes = goes
    if goes is not None:
        match_goes(dd, goes, settings)
    else:
        for e in dd.events:
            classify_event(e)
    dd.warnings = assess_day(dd)
    return dd


# ---------------------------------------------------------------------------
# SID detection
# ---------------------------------------------------------------------------
IMPORTANCE = [(19, "1-"), (26, "1"), (33, "1+"), (46, "2"), (86, "2+"), (126, "3"), (1e9, "3+")]


def importance_of(minutes):
    for lim, lab in IMPORTANCE:
        if minutes < lim:
            return lab
    return "3+"


class SIDEvent:
    def __init__(self, **kw):
        self.__dict__.update(kw)

    def as_row(self):
        return [fmt_dt(self.start), fmt_hm(self.peak), fmt_hm(self.end), "%.1f" % self.rise_min,
                "%.1f" % self.decay_min, "%+.4f" % self.amp,
                ("%+.2f" % self.amp_db) if np.isfinite(self.amp_db) else "\u2013", "%.1f" % self.snr,
                "%.0f" % self.score, self.verdict, self.importance, str(self.definiteness), self.goes_text]


def detect_sids(dd, settings, geom):
    """Look for the shape of a sudden ionospheric disturbance in the residual:
    a rise (or fall) over a few minutes standing well above the noise, followed by a
    slower return. Each candidate gets a score from its signal-to-noise ratio,
    shape, daylight on the path and distance from sunrise/sunset. A change that begins before
    the last one has returned counts as a change of its own (V2.3)."""
    step = float(settings.get("bin_s", 60))
    thr = float(settings.get("det_threshold", 4.0))
    pol = settings.get("det_polarity", "either")
    term_min = float(settings.get("terminator_min", 45))
    x = dd.resid
    if x is None or np.isfinite(x).sum() < 60:
        return []
    xs = nan_running(x, max(3, int(180 / step) | 1), "mean")
    L = max(1, int(round(180 / step)))           # 3-minute rise
    d = np.full(len(xs), np.nan)
    d[L:] = xs[L:] - xs[:-L]
    sd = robust_sigma(d)
    if not np.isfinite(sd) or sd == 0:
        return []
    # The noise is measured separately in daylight and in darkness (V1.7 calibration): a VLF signal is
    # usually much noisier at night, and one figure for the whole day hid clear daytime SIDs.
    lit = (dd.daylight >= 0.5) if getattr(dd, "daylight", None) is not None else np.ones(len(d), bool)
    sdv = np.full(len(d), sd)
    hp = xs - nan_running(xs, int(3600 / step) | 1, "median")
    nlv = np.full(len(d), robust_sigma(hp))
    for m in (lit, ~lit):
        if np.isfinite(d[m]).sum() >= 60:
            s_ = robust_sigma(d[m])
            if np.isfinite(s_) and s_ > 0:
                sdv[m] = s_
            n_ = robust_sigma(hp[m])
            if np.isfinite(n_) and n_ > 0:
                nlv[m] = n_
    events = []
    polar = {"up": [1], "down": [-1]}.get(pol, [1, -1])
    tb = dd.tb
    n = len(xs)
    win_peak = int(90 * 60 / step)
    for sgn in polar:
        trig = np.where(sgn * d > thr * sdv)[0]
        i = 0
        last = None                              # the last change found in this direction
        while i < len(trig):
            k = trig[i]
            if last is not None and k <= last.ip:
                i += 1
                continue
            # V2.3: a change that begins while the last one is still on its way back is looked at as well.
            # Before V2.3 everything was passed over until the last change had ended - up to 4 hours after its
            # peak if it never came back - and a real flare could be missed (for example the M8.1 flare of
            # 20 August 2026 on the loop antenna at 20.9 kHz, behind a fall that began at 09:59).
            in_tail = last is not None and k <= last.ie
            # start: walk back while still rising
            s0 = k - L
            while s0 > 1 and np.isfinite(d[s0]) and sgn * d[s0] > 0.5 * sdv[k] and k - s0 < int(40 * 60 / step):
                s0 -= 1
            s0 = max(0, s0)
            if in_tail and s0 <= last.ip:        # still the rise of the last change
                i += 1
                continue
            pre = xs[max(0, s0 - int(15 * 60 / step)):s0 + 1]
            base = np.nanmedian(pre) if np.isfinite(pre).any() else xs[s0]
            if not np.isfinite(base):
                i += 1
                continue
            seg = sgn * (xs[k:min(n, k + win_peak)] - base)
            if not np.isfinite(seg).any():
                i += 1
                continue
            # peak = maximum before the curve has fallen back by half
            pk_rel = int(np.nanargmax(seg))
            run = -np.inf
            for j in range(len(seg)):
                if not np.isfinite(seg[j]):
                    continue
                if seg[j] > run:
                    run = seg[j]
                    pk_rel = j
                elif seg[j] < 0.5 * run:
                    break
            p = k + pk_rel
            A = sgn * (xs[p] - base)
            if not np.isfinite(A) or A <= 0:
                i += 1
                continue
            if in_tail and not last.no_return and A < 0.5 * abs(last.amp):
                i += 1                           # a ripple on the normal return of the last change
                continue
            # end: back to 15 % of the amplitude (max 4 h)
            e = p
            lim = min(n - 1, p + int(4 * 3600 / step))
            while e < lim and (not np.isfinite(xs[e]) or sgn * (xs[e] - base) > 0.15 * A):
                e += 1
            no_return = e >= lim
            # exponential decay fit from peak to 20 %
            j1 = p
            while j1 < lim and (not np.isfinite(xs[j1]) or sgn * (xs[j1] - base) > 0.2 * A):
                j1 += 1
            tau, r2 = np.nan, np.nan
            yy = sgn * (xs[p:j1 + 1] - base) / A
            gg = np.isfinite(yy) & (yy > 0.05)
            if gg.sum() >= 4:
                tt = (np.arange(len(yy))[gg]) * step / 60.0
                ly = np.log(yy[gg])
                c = np.polyfit(tt, ly, 1)
                if c[0] < 0:
                    tau = -1.0 / c[0]
                    pred = np.polyval(c, tt)
                    ss = np.sum((ly - ly.mean()) ** 2)
                    r2 = 1 - np.sum((ly - pred) ** 2) / ss if ss > 0 else np.nan
            rise = (p - s0) * step / 60.0
            decay = (e - p) * step / 60.0
            pre_noise = robust_sigma(np.diff(x[max(0, s0 - int(60 * 60 / step)):s0 + 1]))
            nz = np.nanmax([nlv[k], pre_noise if np.isfinite(pre_noise) else 0, 1e-5])
            snr = A / nz
            ts, tp, te = tb[s0] - step / 2, tb[p], tb[e]
            dl = float(dd.daylight[s0]) if dd.daylight is not None else 1.0
            dlp = float(dd.daylight[p]) if dd.daylight is not None else 1.0
            near_term = min([abs(ts - tt_) for tt_, _ in dd.terminators] + [1e9]) / 60.0
            qv = dd.qdc[p] if dd.qdc is not None and np.isfinite(dd.qdc[p]) else np.nan
            # dB only for the UKRAA receiver's output in volts (an amplitude, so 20 log10); screenshot levels
            # and SuperSID values have no stated physical scale, so no dB is claimed for them (audit F14)
            amp_db = 20 * math.log10((qv + sgn * A) / qv) if getattr(dd, "units", "V") == "V" and \
                np.isfinite(qv) and qv > 0 and qv + sgn * A > 0 else np.nan
            # ---- scoring
            sc = 0.0
            notes = []
            sc += min(35.0, 35.0 * (snr - 2) / 8.0) if snr > 2 else 0
            asym = decay / rise if rise > 0 else 0
            if asym >= 1.5:
                sc += 15
            elif asym >= 1.0:
                sc += 8
            else:
                notes.append("falls back as fast as it rose")
            if 2 <= rise <= 40:
                sc += 15
            elif rise < 2:
                notes.append("rise too fast (step or interference?)")
            else:
                sc += 5
                notes.append("slow rise")
            if dl >= 0.99:
                sc += 20
            elif dl >= 0.5:
                sc += 12
                notes.append("path partly in daylight")
            elif dd.dlit is not None and dd.dlit[s0] > 0:
                sc += 3
                notes.append("path dark at ground level")
            else:
                notes.append("night on the path - a SID needs the sun")
            if near_term >= term_min:
                sc += 5
            else:
                notes.append("within %.0f min of %s" % (near_term, "a sunrise/sunset"))
            if np.isfinite(r2) and r2 > 0.8:
                sc += 10
            elif np.isfinite(r2) and r2 > 0.5:
                sc += 5
            if no_return:
                sc -= 10
                notes.append("does not return to the level before it")
            if rise < 1.5 and decay < 3:
                sc = min(sc, 15)
                notes.append("spike")
            if snr < float(settings.get("det_min_snr", 3.0)):
                i += 1
                continue
            # caps: a SID needs a sunlit path; sunrise/sunset changes and quick
            # up-and-down bumps imitate SIDs
            if dl < 0.5 and dlp < 0.5:
                sc = min(sc, 30)
            elif near_term < term_min:
                sc = min(sc, 44)
            if asym < 1.0:
                sc = min(sc, 50)
            seg_d = sgn * d[s0:p + 1]
            slope = np.nanmax(seg_d) if np.isfinite(seg_d).any() else None
            rep_days, n_days = recurrence(dd, s0, p, sgn, A, step, slope) if max(dl, dlp) >= 0.5 else (0, 0)
            if rep_days >= 3 and rep_days >= 0.2 * n_days:
                sc = min(sc, 25)
                notes.append("the same change happens at this time on %d of %d nearby days - %s" % (
                    rep_days, n_days, "the daily sunrise/sunset pattern" if near_term < 60 else
                    "probably local interference or equipment, not a SID"))
            sc = max(0.0, min(100.0, sc))
            ev = SIDEvent(start=ts, peak=tp, end=te, i0=s0, ip=p, ie=e, sign=sgn, amp=sgn * A, amp_db=amp_db,
                          rise_min=rise, decay_min=decay, tau_min=tau, r2=r2, snr=snr, base=base,
                          daylight=dl, daylight_peak=dlp, near_term_min=near_term, score=sc, notes=notes,
                          flare=None, flare_alts=[], goes_cover=None, goes_text="", lag_min=np.nan, no_return=no_return,
                          recurring=(rep_days >= 3 and rep_days >= 0.2 * n_days), rep_days=rep_days,
                          n_days=n_days, base_score=sc)
            if in_tail:                          # the last change ends where this one begins
                last.end, last.ie = ts, s0
                last.decay_min = (s0 - last.ip) * step / 60.0
                last.notes.append("the next change began at %s, before this one had returned" % fmt_hm(ts))
            events.append(ev)
            last = ev
            while i < len(trig) and trig[i] <= p:
                i += 1
    # merge overlapping events (keep the stronger)
    events.sort(key=lambda e: e.start)
    merged = []
    for ev in events:
        if merged and ev.start < merged[-1].end:
            if ev.score > merged[-1].score:
                merged[-1] = ev
            continue
        merged.append(ev)
    for ev in merged:
        classify_event(ev)
    return merged


def recurrence(dd, s0, p, sgn, A, step, slope=None):
    """On how many of the quiet-day-curve days does the same change happen - same sign,
    same minutes, at least half the size and with a rise at least half as steep?
    A daily artefact (timer, heating, a computer job) or the daily sunrise/sunset
    pattern does; a SID does not."""
    R = dd.qdc_rows
    if R is None or len(R) == 0:
        return 0, 0
    L = max(1, int(round(180 / step)))
    a0 = max(L, s0 - 1)
    p1 = min(R.shape[1] - 1, p + 1)
    k = 0
    n = 0
    for row in R:
        pre = row[max(0, a0 - 5):a0 + 1]
        seg = row[a0:p1 + 1]
        if np.isfinite(pre).sum() < 2 or np.isfinite(seg).sum() < 2:
            continue
        n += 1
        ch = np.nanmax(sgn * (seg - np.nanmedian(pre)))
        rr = sgn * (row[a0:p1 + 1] - row[a0 - L:p1 + 1 - L])
        st = np.nanmax(rr) if np.isfinite(rr).any() else -np.inf
        if ch >= 0.5 * A and (slope is None or st >= 0.5 * slope):
            k += 1
    return k, n


def classify_event(ev):
    if getattr(ev, "artefact", ""):
        # next to a dropout, a square step or a transmitter-off period: not counted as a SID (V1.9)
        ev.score = min(ev.score, 35)
    s = ev.score
    if getattr(ev, "artefact", ""):
        ev.verdict = "Doubtful - next to a %s (not solar)" % ev.artefact
    elif getattr(ev, "recurring", False):
        ev.verdict = ("Sunrise/sunset effect (repeats daily)" if ev.near_term_min < 60
                      else "Not a SID - repeats daily (local)")
    elif ev.daylight < 0.5 and ev.daylight_peak < 0.5:
        ev.verdict = "Unlikely - path in darkness"
    elif ev.flare is not None and s >= 40:
        ev.verdict = "SID - GOES flare at the same time"
    elif s >= 70:
        ev.verdict = "Strong SID candidate"
    elif s >= 45:
        ev.verdict = "Possible SID candidate"
    else:
        ev.verdict = "Unlikely to be a SID"
    dur = (ev.end - ev.start) / 60.0
    ev.importance = importance_of(dur)
    # definiteness 0-5 (as used in SID reports)
    df = 0
    if s >= 30:
        df = 1
    if s >= 45:
        df = 2
    if s >= 60:
        df = 3
    if s >= 75:
        df = 4
    if s >= 75 and ev.flare is not None:
        df = 5
    ev.definiteness = df


# ---------------------------------------------------------------------------
# GOES X-ray data
# ---------------------------------------------------------------------------
NCEI = "https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/goes%d/l2/data/%s/%04d/%02d/"
SWPC = "https://services.swpc.noaa.gov/json/goes/primary/"
HEK = ("https://www.lmsal.com/hek/her?cosec=2&cmd=search&type=column&event_type=fl&event_starttime=%s"
       "&event_endtime=%s&event_coordsys=helioprojective&x1=-1200&x2=1200&y1=-1200&y2=1200"
       "&param0=FRM_NAME&op0=%%3D&value0=SWPC&result_limit=500")


def flare_class(flux):
    if flux is None or not np.isfinite(flux) or flux <= 0:
        return "?"
    for lim, c in ((1e-4, "X"), (1e-5, "M"), (1e-6, "C"), (1e-7, "B"), (0, "A")):
        if flux >= lim:
            base = lim if lim > 0 else 1e-8
            return "%s%.1f" % (c, flux / base)
    return "A"


def class_to_flux(c):
    m = re.match(r"\s*([ABCMX])\s*([\d.]+)?", str(c).upper())
    if not m:
        return np.nan
    base = {"A": 1e-8, "B": 1e-7, "C": 1e-6, "M": 1e-5, "X": 1e-4}[m.group(1)]
    return base * (float(m.group(2)) if m.group(2) else 1.0)


class GoesDay:
    def __init__(self):
        self.t = np.zeros(0)
        self.long = np.zeros(0)      # 0.1-0.8 nm (XRS-B), W/m2
        self.short = np.zeros(0)     # 0.05-0.4 nm (XRS-A)
        self.flares = []             # dicts: begin, peak, end, cls, flux, sat
        self.source = []
        self.errors = []
        self.catalogue = False       # True only when a flare list for the day was really obtained

    def ok(self):
        return len(self.t) > 0 or len(self.flares) > 0

    def has_catalogue(self):
        """Is the WHOLE day's flare list known? Only a complete list from NCEI, HEK, a past day of the SWPC
        list or the user's own flare file counts; finding some flares does not prove the list is complete."""
        return bool(getattr(self, "catalogue", False))


def _cache_dir():
    d = os.path.join(app_folder(), "goes_cache")
    os.makedirs(d, exist_ok=True)
    return d


_MANIFEST_LOCK = _threading.RLock()


def _manifest_path():
    return os.path.join(_cache_dir(), "manifest.json")


def _manifest():
    try:
        with open(_manifest_path(), "r", encoding="utf-8") as f:
            m = json.load(f)
        return m if isinstance(m, dict) else {}
    except Exception:
        return {}


def _manifest_put(name, url, data):
    with _MANIFEST_LOCK:
        m = _manifest()
        m[name] = {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data), "url": url,
                   "fetched": time.strftime("%Y-%m-%d %H:%M:%S", time.gmtime())}
        p = _manifest_path()
        try:
            with open(p + ".tmp", "w", encoding="utf-8") as f:
                json.dump(m, f, indent=0)
            os.replace(p + ".tmp", p)
        except Exception:
            pass


def cached_file_ok(name, data):
    """Is a file in the GOES cache the same as when it was downloaded? (SHA-256 recorded at download).
    Files cached by older versions, with no record, are accepted once and recorded."""
    rec = _manifest().get(name)
    if rec is None:
        return True
    return rec.get("bytes") == len(data) and rec.get("sha256") == hashlib.sha256(data).hexdigest()


def http_get(url, cache_name=None, timeout=30, max_age=None):
    """Download (with a file cache). Every download's SHA-256 checksum and size are recorded in
    goes_cache/manifest.json; a cached file that no longer matches (damaged disk, half-written file)
    is downloaded again instead of being used. Only https addresses of NOAA, NASA and LMSAL are fetched."""
    host = urllib.parse.urlparse(url).netloc.lower()
    if not url.lower().startswith("https://") or not any(host == h or host.endswith("." + h) for h in
                                                         ("noaa.gov", "nasa.gov", "lmsal.com")):
        raise RuntimeError("download refused (not a NOAA, NASA or LMSAL https address): %s" % url)
    if cache_name:
        p = os.path.join(_cache_dir(), cache_name)
        if os.path.exists(p) and (max_age is None or time.time() - os.path.getmtime(p) < max_age):
            with open(p, "rb") as f:
                data = f.read()
            if data and cached_file_ok(cache_name, data):
                if cache_name not in _manifest():
                    _manifest_put(cache_name, url, data)
                return data
    req = urllib.request.Request(url, headers={"User-Agent": "VLF-Analyser/%s (amateur radio astronomy)" % VERSION})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        data = r.read()
    if cache_name:
        p = os.path.join(_cache_dir(), cache_name)
        with open(p + ".part", "wb") as f:
            f.write(data)
        os.replace(p + ".part", p)
        _manifest_put(cache_name, url, data)
    return data


def netcdf_available():
    for m in ("netCDF4", "h5py"):
        try:
            __import__(m)
            return m
        except Exception:
            continue
    return None


def _nc_units_to_epoch(units):
    m = re.search(r"(seconds|minutes|hours|days) since (\d{4}-\d\d-\d\d)[ T]?(\d\d:\d\d:\d\d(\.\d+)?)?", units)
    if not m:
        return 1.0, calendar.timegm((2000, 1, 1, 12, 0, 0))
    mult = {"seconds": 1.0, "minutes": 60.0, "hours": 3600.0, "days": DAY}[m.group(1)]
    t0 = parse_time_string(m.group(2) + " " + (m.group(3) or "00:00:00").split(".")[0])
    return mult, t0


def read_netcdf_vars(data, names):
    """Read named variables (and time units) from netCDF-4 bytes with netCDF4 or h5py."""
    out = {}
    lib = netcdf_available()
    if lib is None:
        raise RuntimeError("reading GOES science files needs h5py (pip install h5py)")
    if lib == "h5py":
        import h5py
        with h5py.File(io.BytesIO(data), "r") as f:
            for n in names:
                if n in f:
                    a = f[n][()]
                    if a.dtype.kind in "SO":
                        a = np.array([x.decode("ascii", "ignore") if isinstance(x, bytes) else str(x)
                                      for x in np.ravel(a)])
                    out[n] = a
                    u = f[n].attrs.get("units")
                    if u is not None:
                        out[n + ".units"] = u.decode() if isinstance(u, bytes) else str(u)
                    fv = f[n].attrs.get("_FillValue")
                    if fv is not None:
                        out[n + ".fill"] = np.ravel(fv)[0]
    else:
        import netCDF4
        ds = netCDF4.Dataset("mem.nc", memory=data)
        try:
            for n in names:
                if n in ds.variables:
                    var = ds.variables[n]
                    var.set_auto_mask(False)
                    a = var[:]
                    if getattr(a, "dtype", None) is not None and a.dtype.kind in "SO":
                        a = np.array([x.decode() if isinstance(x, bytes) else str(x) for x in np.ravel(a)])
                    elif getattr(a, "dtype", None) is not None and a.dtype.kind == "U":
                        pass
                    out[n] = np.asarray(a)
                    if hasattr(var, "units"):
                        out[n + ".units"] = var.units
                    if hasattr(var, "_FillValue"):
                        out[n + ".fill"] = var._FillValue
        finally:
            ds.close()
    return out


def _ncei_file(sat, product, d, log):
    url = NCEI % (sat, product, d.year, d.month)
    key = "list_g%d_%s_%04d%02d.html" % (sat, product, d.year, d.month)
    recent = (_dt.date.today() - d).days < 40
    html = http_get(url, key, max_age=(6 * 3600 if recent else None)).decode("latin-1", "replace")
    m = re.findall(r'href="([^"]*xrsf-l2-%s_g%d_d%s_v[\w.-]+?\.nc)"' %
                   (product.replace("_science", ""), sat, d.strftime("%Y%m%d")), html)
    if not m:
        return None
    fn = sorted(m)[-1]
    data = http_get(url + fn, fn)
    log.append("NOAA NCEI %s" % fn)
    return data


def goes_from_ncei(d, sats, g):
    """GOES-R XRS 1-minute averages and the flare summary from NOAA NCEI."""
    got_flux = got_fl = False
    for sat in sats:
        if not got_flux:
            for prod in ("xrsf-l2-avg1m_science", "xrsf-l2-avg1m"):
                try:
                    data = _ncei_file(sat, prod, d, g.source)
                except Exception as e:
                    g.errors.append("GOES-%d %s: %s" % (sat, prod, e))
                    continue
                if data is None:
                    continue
                v = read_netcdf_vars(data, ["time", "xrsb_flux", "xrsa_flux", "xrsb_flag", "xrsa_flag"])
                mult, t0 = _nc_units_to_epoch(v.get("time.units", ""))
                t = t0 + mult * np.asarray(v["time"], dtype=float)
                lo = np.asarray(v.get("xrsb_flux", np.full(len(t), np.nan)), dtype=float)
                sh = np.asarray(v.get("xrsa_flux", np.full(len(t), np.nan)), dtype=float)
                for arr, fl in ((lo, "xrsb_flag"), (sh, "xrsa_flag")):
                    arr[(arr <= 0) | (arr > 1) | ~np.isfinite(arr)] = np.nan
                    if fl in v:                     # NOAA quality flags: 0 = good; anything else is left out
                        fg = np.asarray(v[fl])
                        if fg.shape == arr.shape:
                            arr[fg != 0] = np.nan
                if not np.isfinite(lo).any():
                    g.errors.append("GOES-%d %s: no valid flux in the file" % (sat, prod))
                    continue
                g.t, g.long, g.short = t, lo, sh
                g.source.append("X-ray flux: GOES-%d XRS 1-minute averages (NOAA NCEI)" % sat)
                got_flux = True
                break
        if not got_fl:
            for prod in ("xrsf-l2-flsum_science", "xrsf-l2-flsum"):
                try:
                    data = _ncei_file(sat, prod, d, g.source)
                except Exception as e:
                    g.errors.append("GOES-%d %s: %s" % (sat, prod, e))
                    continue
                if data is None:
                    continue
                v = read_netcdf_vars(data, ["time", "status", "flare_class", "xrsb_flux", "flare_id"])
                mult, t0 = _nc_units_to_epoch(v.get("time.units", ""))
                t = t0 + mult * np.asarray(v["time"], dtype=float)
                st = [str(s).strip().upper() for s in v.get("status", [""] * len(t))]
                cl = [str(s).strip() for s in v.get("flare_class", [""] * len(t))]
                fx = np.asarray(v.get("xrsb_flux", np.full(len(t), np.nan)), dtype=float)
                fid = v.get("flare_id", np.arange(len(t)))
                fl = {}
                for i in range(len(t)):
                    key = int(fid[i]) if np.ndim(fid) else i
                    f = fl.setdefault(key, {"begin": np.nan, "peak": np.nan, "end": np.nan, "cls": "", "flux": np.nan,
                                            "sat": sat})
                    if "START" in st[i]:
                        f["begin"] = t[i]
                    elif "PEAK" in st[i] or "MAX" in st[i]:
                        f["peak"] = t[i]
                        f["cls"] = cl[i] if cl[i] and cl[i] != "nan" else f["cls"]
                        f["flux"] = fx[i]
                    elif "END" in st[i]:
                        f["end"] = t[i]
                    if cl[i] and cl[i] not in ("nan", "") and not f["cls"]:
                        f["cls"] = cl[i]
                for f in fl.values():
                    if not np.isfinite(f["peak"]):
                        continue
                    if not f["cls"]:
                        f["cls"] = flare_class(f["flux"])
                    if not np.isfinite(f["flux"]):
                        f["flux"] = class_to_flux(f["cls"])
                    g.flares.append(f)
                g.source.append("Flares: GOES-%d XRS flare summary (NOAA NCEI)" % sat)
                got_fl = True
                break
        if got_flux and got_fl:
            break
    return got_flux, got_fl


def goes_from_swpc(d, g, need_flux=True, need_fl=True):
    t0 = day_start(d)
    if need_flux:
        try:
            js = json.loads(http_get(SWPC + "xrays-7-day.json", "swpc_xrays_7day.json", max_age=1800))
            tl, lo, sh = [], [], []
            for r in js:
                tt = parse_time_string(r["time_tag"])
                if tt is None or tt < t0 - 3600 or tt > t0 + DAY + 3600:
                    continue
                if r.get("energy", "").startswith("0.1"):
                    tl.append((tt, float(r["flux"])))
                else:
                    sh.append((tt, float(r["flux"])))
            if tl:
                tl.sort()
                g.t = np.array([a for a, b in tl])
                g.long = np.array([b for a, b in tl])
                shd = dict(sh)
                g.short = np.array([shd.get(a, np.nan) for a in g.t])
                g.long[g.long <= 0] = np.nan
                g.source.append("X-ray flux: NOAA SWPC 7-day GOES primary (real-time, not final)")
                need_flux = False
        except Exception as e:
            g.errors.append("SWPC X-ray flux: %s" % e)
    if need_fl:
        try:
            js = json.loads(http_get(SWPC + "xray-flares-7-day.json", "swpc_flares_7day.json", max_age=1800))
            n = 0
            for r in js:
                pk = parse_time_string(r.get("max_time") or "")
                if pk is None or pk < t0 - 3 * 3600 or pk > t0 + DAY + 3 * 3600:
                    continue
                b = parse_time_string(r.get("begin_time") or "") or np.nan
                e = parse_time_string(r.get("end_time") or "") or np.nan
                fx = float(r.get("max_xrlong") or class_to_flux(r.get("max_class")))
                g.flares.append({"begin": b, "peak": pk, "end": e, "cls": r.get("max_class") or flare_class(fx),
                                 "flux": fx, "sat": r.get("satellite")})
                n += 1
            g.source.append("Flares: NOAA SWPC 7-day list (%d)" % n)
            need_fl = False
        except Exception as e:
            g.errors.append("SWPC flares: %s" % e)
    return not need_flux, not need_fl


def goes_from_hek(d, g):
    a = d.strftime("%Y-%m-%dT00:00:00")
    b = (d + _dt.timedelta(days=1)).strftime("%Y-%m-%dT00:00:00")
    recent = (_dt.date.today() - d).days < 3
    js = json.loads(http_get(HEK % (a, b), "hek_%s.json" % d.strftime("%Y%m%d"),
                             max_age=(3600 if recent else None)))
    seen = set()
    for r in js.get("result", []):
        if str(r.get("frm_name", "")).upper() != "SWPC":
            continue
        pk = parse_time_string(r.get("event_peaktime", "") or "")
        if pk is None:
            continue
        cls = r.get("fl_goescls") or ""
        key = (round(pk / 60), cls)
        if key in seen:
            continue
        seen.add(key)
        g.flares.append({"begin": parse_time_string(r.get("event_starttime", "")) or np.nan, "peak": pk,
                         "end": parse_time_string(r.get("event_endtime", "")) or np.nan, "cls": cls,
                         "flux": class_to_flux(cls), "sat": "SWPC"})
    g.source.append("Flares: Heliophysics Event Knowledgebase (SWPC GOES list)")


def get_goes_day(d, settings, log=None):
    """GOES X-ray flux and flares for one UT date, from the best source that answers."""
    g = GoesDay()
    sats = [int(s) for s in re.findall(r"\d+", str(settings.get("goes_sats", "18,19,16")))] or [18, 19, 16]
    got_flux = got_fl = False
    if netcdf_available():
        try:
            got_flux, got_fl = goes_from_ncei(d, sats, g)
        except Exception as e:
            g.errors.append("NCEI: %s" % e)
    else:
        g.errors.append("h5py is not installed: GOES science files (any past date) cannot be read. "
                        "Install it with: pip install h5py")
    if (not got_flux or not got_fl) and (_dt.date.today() - d).days <= 7:
        f1, f2 = goes_from_swpc(d, g, not got_flux, not got_fl)
        got_flux = got_flux or f1
        # the 7-day list covers today only up to now: a complete flare list only for days already over
        swpc_complete = f2 and d < _dt.datetime.now(_dt.timezone.utc).date()
        got_fl = got_fl or swpc_complete
        if f2 and not swpc_complete:
            g.errors.append("SWPC flare list for today is incomplete (the day is not over)")
    if not got_fl:
        try:
            goes_from_hek(d, g)
            got_fl = True
        except Exception as e:
            g.errors.append("HEK: %s" % e)
    g.catalogue = bool(got_fl)
    t0 = day_start(d)
    g.flares = [f for f in g.flares if t0 - 3600 <= f["peak"] < t0 + DAY + 3600]
    g.flares.sort(key=lambda f: f["peak"])
    # keep one entry per flare (several satellites)
    out = []
    for f in g.flares:
        if out and abs(f["peak"] - out[-1]["peak"]) < 180:
            continue
        out.append(f)
    g.flares = out
    if len(g.t):
        m = (g.t >= t0 - 3600) & (g.t <= t0 + DAY + 3600)
        g.t, g.long = g.t[m], g.long[m]
        g.short = g.short[m] if len(g.short) == len(m) else np.full(m.sum(), np.nan)
    return g


def read_goes_file(path):
    """A GOES file saved by the user: NOAA .nc (avg1m or flsum), SWPC .json, or a CSV
    of 'time, flux' or 'begin, peak, end, class'."""
    g = GoesDay()
    ext = os.path.splitext(path)[1].lower()
    data = open(path, "rb").read()
    if ext == ".nc":
        v = read_netcdf_vars(data, ["time", "xrsb_flux", "xrsa_flux", "status", "flare_class", "flare_id"])
        mult, t0 = _nc_units_to_epoch(v.get("time.units", ""))
        t = t0 + mult * np.asarray(v["time"], dtype=float)
        if "status" in v:
            tmp = GoesDay()
            st = [str(s).upper() for s in v["status"]]
            fid = v.get("flare_id", np.arange(len(t)))
            fl = {}
            for i in range(len(t)):
                f = fl.setdefault(int(fid[i]), {"begin": np.nan, "peak": np.nan, "end": np.nan, "cls": "",
                                                "flux": np.nan, "sat": ""})
                if "START" in st[i]:
                    f["begin"] = t[i]
                elif "PEAK" in st[i]:
                    f["peak"] = t[i]
                    f["cls"] = str(v["flare_class"][i]).strip() if "flare_class" in v else ""
                    f["flux"] = float(v["xrsb_flux"][i]) if "xrsb_flux" in v else np.nan
                elif "END" in st[i]:
                    f["end"] = t[i]
            g.flares = [f for f in fl.values() if np.isfinite(f["peak"])]
            g.catalogue = True                 # the user's own flare file is taken as the full list
            g.source.append("Flares from %s" % os.path.basename(path))
        else:
            g.t = t
            g.long = np.asarray(v.get("xrsb_flux"), dtype=float)
            g.short = np.asarray(v.get("xrsa_flux", np.full(len(t), np.nan)), dtype=float)
            g.long[(g.long <= 0) | (g.long > 1)] = np.nan
            fv = read_netcdf_vars(data, ["xrsb_flag", "xrsa_flag"])       # quality flags: 0 = good (F10)
            for arr, fl_ in ((g.long, "xrsb_flag"), (g.short, "xrsa_flag")):
                if fl_ in fv and np.shape(fv[fl_]) == arr.shape:
                    arr[np.asarray(fv[fl_]) != 0] = np.nan
            g.source.append("X-ray flux from %s" % os.path.basename(path))
        return g
    txt = data.decode("utf-8", "replace")
    if ext == ".json" or txt.lstrip().startswith("["):
        js = json.loads(txt)
        if js and "max_time" in js[0]:
            for r in js:
                pk = parse_time_string(r["max_time"])
                g.flares.append({"begin": parse_time_string(r.get("begin_time") or "") or np.nan, "peak": pk,
                                 "end": parse_time_string(r.get("end_time") or "") or np.nan,
                                 "cls": r.get("max_class", ""), "flux": class_to_flux(r.get("max_class", "")),
                                 "sat": r.get("satellite", "")})
            g.catalogue = True
        else:
            pts = [(parse_time_string(r["time_tag"]), float(r["flux"])) for r in js
                   if str(r.get("energy", "0.1")).startswith("0.1")]
            pts.sort()
            g.t = np.array([a for a, b in pts])
            g.long = np.array([b for a, b in pts])
            g.short = np.full(len(g.t), np.nan)
        g.source.append(os.path.basename(path))
        return g
    T, F = [], []
    for line in txt.splitlines():
        p = [x.strip() for x in re.split(r"[,;\t]", line) if x.strip()]
        if len(p) >= 4 and re.match(r"[ABCMX]\d", p[3].upper()):
            b, pk, e = (parse_time_string(x) for x in p[:3])
            if pk:
                g.flares.append({"begin": b or np.nan, "peak": pk, "end": e or np.nan, "cls": p[3],
                                 "flux": class_to_flux(p[3]), "sat": ""})
                g.catalogue = True
        elif len(p) >= 2:
            tt = parse_time_string(p[0])
            fv = _num(p[1])
            if tt is not None and fv is not None:
                T.append(tt)
                F.append(fv)
    if T:
        g.t = np.array(T)
        g.long = np.array(F)
        g.short = np.full(len(T), np.nan)
    g.source.append(os.path.basename(path))
    return g


GOES_COVER_MIN = 0.8      # share of the minutes in a window that must have GOES X-ray flux for "no flare" to count


def goes_coverage(goes, t0, t1):
    """Share (0-1) of the minutes from t0 to t1 that have a finite GOES long-channel flux value,
    or None when no flux curve is loaded (then only the flare list can be used)."""
    t = getattr(goes, "t", None)
    if t is None or len(t) == 0:
        return None
    nmin = max(1, int(round((t1 - t0) / 60.0)))
    i0, i1 = np.searchsorted(t, [t0, t1])
    if i1 <= i0:
        return 0.0
    tt = t[i0:i1][np.isfinite(goes.long[i0:i1]) & (goes.long[i0:i1] > 0)]
    if len(tt) == 0:
        return 0.0
    mins = np.unique(np.floor((tt - t0) / 60.0).astype(int))
    return float(min(1.0, len(mins) / float(nmin)))


def goes_rise(goes, t0, t1):
    """Largest rise of the GOES long-channel flux between t0 and t1 (ratio of the peak to the level at
    the start, and the peak flux), from the flux curve. None when there is not enough flux data."""
    t = getattr(goes, "t", None)
    if t is None or len(t) < 5:
        return None
    i0, i1 = np.searchsorted(t, [t0 - 300, t1])
    f = goes.long[i0:i1]
    ok = np.isfinite(f) & (f > 0)
    if ok.sum() < 5:
        return None
    f = f[ok]
    base = np.nanmedian(f[:5])
    pk = float(np.nanmax(f))
    return (pk / base if base > 0 else np.nan), pk


def _flare_rank(ev, f):
    """How well a flare fits a SID: brighter and closer in time is better.
    Score = log10(flux) minus 1 for every 30 minutes between the flare peak and the SID peak
    (lag of a SID peak after the flare peak of up to 10 minutes is normal and not penalised)."""
    fl = f.get("flux", np.nan)
    lf = math.log10(fl) if np.isfinite(fl) and fl > 0 else -9.0
    lag = (ev.peak - f["peak"]) / 60.0
    off = max(0.0, abs(lag - 5.0) - 5.0)
    return lf - off / 30.0


def match_goes(dd, goes, settings):
    """Link each SID candidate to a GOES flare, and test the VLF response at every flare.
    Every flare that fits the timing window is kept: the best (brightest, allowing for timing) becomes
    ev.flare and the others are kept in ev.flare_alts so they can be shown. Where a GOES X-ray flux curve is
    loaded, a missing flare only counts against an event when the flux curve covers that time (minute by
    minute); where the curve shows a rise that the flare list lacks, that is noted."""
    before = float(settings.get("match_before_min", 20)) * 60
    after = float(settings.get("match_after_min", 10)) * 60
    for ev in dd.events:
        ev.score = ev.base_score
        ev.notes = [n for n in ev.notes if n not in ("no matching GOES flare", "GOES X-ray rise not in flare list")]
        cands = []
        if ev.daylight >= 0.5 or ev.daylight_peak >= 0.5:
            for f in goes.flares:
                fb = f["begin"] if np.isfinite(f.get("begin", np.nan)) else f["peak"] - 600
                # the SID must start between a little before the flare starts and a little after
                # it peaks (settings), and must not peak before the flare starts
                if fb - before <= ev.start <= f["peak"] + after and ev.peak >= fb:
                    cands.append(f)
        cands.sort(key=lambda f: _flare_rank(ev, f), reverse=True)
        best = cands[0] if cands else None
        ev.flare = best
        ev.flare_alts = cands[1:]
        ev.vlf_score = ev.base_score             # the VLF-only score, kept apart from any GOES evidence
        ev.lag_min = np.nan                      # reset before every (re)match (audit F11)
        ev.goes_cover = goes_coverage(goes, ev.start - before, ev.peak + after)
        if best is not None:
            ev.lag_min = (ev.peak - best["peak"]) / 60.0
            ev.goes_text = "%s flare, peak %s UT (SID peak %+.0f min)" % (best["cls"], fmt_hm(best["peak"]),
                                                                           ev.lag_min)
            if ev.flare_alts:
                ev.goes_text += "; also " + ", ".join("%s %s" % (f["cls"], fmt_hm(f["peak"]))
                                                      for f in ev.flare_alts[:3])
            if not ev.recurring:
                ev.score = min(100, max(ev.score, 45) + 15)
        else:
            known = goes.has_catalogue() if hasattr(goes, "has_catalogue") else bool(goes.flares)
            cov = ev.goes_cover
            if known and cov is not None and cov < GOES_COVER_MIN:
                known = False
                ev.goes_text = "GOES X-ray data gap at this time (%.0f%% of minutes)" % (100 * cov)
            elif known:
                ev.goes_text = "no GOES flare at this time"
            else:
                ev.goes_text = "GOES flare list not available" if goes.ok() else ""
            rise = goes_rise(goes, ev.start - before, ev.peak + after) if (ev.daylight >= 0.5 or
                                                                             ev.daylight_peak >= 0.5) else None
            if rise is not None and np.isfinite(rise[0]) and rise[0] >= 2.0 and rise[1] >= 1e-7:
                ev.goes_text += "; X-ray rise to %s seen in GOES flux" % flare_class(rise[1])
                ev.notes.append("GOES X-ray rise not in flare list")
                known = False                     # the list may be incomplete here: no penalty
            if known and ev.score >= 45:          # only a KNOWN flare list can count against an event (F09)
                ev.score -= 10
                ev.notes.append("no matching GOES flare")
        classify_event(ev)
    dd.flare_response = flare_responses(dd, goes, settings)


def flare_responses(dd, goes, settings):
    """For every GOES flare: was there a VLF change at the time? (z of the change in the
    residual from just before the flare to just after its peak)."""
    out = []
    step = float(settings.get("bin_s", 60))
    if dd.resid is None:
        return out
    t0 = dd.tb[0] - step / 2
    xs = nan_running(dd.resid, max(3, int(180 / step) | 1), "mean")
    L = max(1, int(900 / step))
    lagd = xs[L:] - xs[:-L]
    dmask = dd.daylight[L:] >= 0.5
    noise = robust_sigma(lagd[dmask]) if np.isfinite(lagd[dmask]).sum() > 30 else robust_sigma(lagd)
    for f in goes.flares:
        b = f["begin"] if np.isfinite(f.get("begin", np.nan)) else f["peak"] - 600
        i0 = int((b - 300 - t0) / step)
        i1 = int((f["peak"] + 600 - t0) / step)
        if i0 < 0 or i1 >= len(xs) or i1 <= i0:
            continue
        pre = np.nanmedian(xs[max(0, i0 - 5):i0 + 1])
        seg = xs[i0:i1 + 1]
        if not np.isfinite(pre) or not np.isfinite(seg).any():
            continue
        j = int(np.nanargmax(np.abs(seg - pre)))
        ch = seg[j] - pre
        z = ch / noise if noise and np.isfinite(noise) else np.nan
        dl = float(dd.daylight[min(len(dd.daylight) - 1, max(0, int((f["peak"] - t0) / step)))])
        sid = None
        for ev in dd.events:
            if ev.flare is f:
                sid = ev
        out.append({"flare": f, "change": ch, "z": z, "t_extreme": dd.tb[i0 + j], "daylight": dl,
                    "seen": bool(np.isfinite(z) and abs(z) >= 3 and dl >= 0.5), "sid": sid})
    return out


# ---------------------------------------------------------------------------
# Statistics (numpy only; scipy used if present for exact distributions)
# ---------------------------------------------------------------------------
try:
    from scipy import stats as _sps   # optional
except Exception:
    _sps = None


def norm_sf(z):
    return 0.5 * math.erfc(z / math.sqrt(2))


def _betacf(a, b, x):
    MAXIT, EPS, FPMIN = 300, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c, d = 1.0, 1 - qab * x / qap
    d = 1 / (d if abs(d) > FPMIN else FPMIN)
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > FPMIN else FPMIN)
        c = 1 + aa / c
        c = c if abs(c) > FPMIN else FPMIN
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        d = 1 / (d if abs(d) > FPMIN else FPMIN)
        c = 1 + aa / c
        c = c if abs(c) > FPMIN else FPMIN
        de = d * c
        h *= de
        if abs(de - 1) < EPS:
            break
    return h


def betainc(a, b, x):
    if x <= 0:
        return 0.0
    if x >= 1:
        return 1.0
    lb = math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b) + a * math.log(x) + b * math.log(1 - x)
    if x < (a + 1) / (a + b + 2):
        return math.exp(lb) * _betacf(a, b, x) / a
    return 1 - math.exp(lb) * _betacf(b, a, 1 - x) / b


def t_sf2(t, df):
    """Two-sided p-value of Student's t."""
    if not np.isfinite(t) or df <= 0:
        return np.nan
    return betainc(df / 2.0, 0.5, df / (df + t * t))


def gammainc_q(a, x):
    """Regularised upper incomplete gamma Q(a, x)."""
    if x <= 0:
        return 1.0
    if x < a + 1:
        s = term = 1.0 / a
        ap = a
        for _ in range(500):
            ap += 1
            term *= x / ap
            s += term
            if abs(term) < abs(s) * 1e-15:
                break
        return 1 - s * math.exp(-x + a * math.log(x) - math.lgamma(a))
    b = x + 1 - a
    c = 1 / 1e-300
    d = 1 / b
    h = d
    for i in range(1, 500):
        an = -i * (i - a)
        b += 2
        d = an * d + b
        d = 1 / (d if abs(d) > 1e-300 else 1e-300)
        c = b + an / c
        c = c if abs(c) > 1e-300 else 1e-300
        de = d * c
        h *= de
        if abs(de - 1) < 1e-15:
            break
    return math.exp(-x + a * math.log(x) - math.lgamma(a)) * h


def chi2_sf(x, k):
    return gammainc_q(k / 2.0, x / 2.0)


def welch_t(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan, np.nan
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    t = (a.mean() - b.mean()) / math.sqrt(va + vb) if va + vb > 0 else np.nan
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1)) if va + vb > 0 else np.nan
    return t, df, t_sf2(t, df)


def ranks(x):
    x = np.asarray(x, float)
    o = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    r[o] = np.arange(1, len(x) + 1)
    # ties: average
    xs = x[o]
    i = 0
    while i < len(xs):
        j = i
        while j + 1 < len(xs) and xs[j + 1] == xs[i]:
            j += 1
        if j > i:
            r[o[i:j + 1]] = (i + j + 2) / 2.0
        i = j + 1
    return r


def mann_whitney(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return np.nan, np.nan
    r = ranks(np.concatenate([a, b]))
    U = r[:n1].sum() - n1 * (n1 + 1) / 2.0
    _, cnt = np.unique(np.concatenate([a, b]), return_counts=True)
    N = n1 + n2
    tie = np.sum(cnt ** 3 - cnt) / (N * (N - 1)) if N > 1 else 0
    sd = math.sqrt(n1 * n2 / 12.0 * ((N + 1) - tie))
    z = (U - n1 * n2 / 2.0) / sd if sd > 0 else np.nan
    return U, 2 * norm_sf(abs(z)) if np.isfinite(z) else np.nan


def ks_2samp(a, b):
    a = np.sort(np.asarray(a, float)[np.isfinite(a)])
    b = np.sort(np.asarray(b, float)[np.isfinite(b)])
    if len(a) < 2 or len(b) < 2:
        return np.nan, np.nan
    allv = np.concatenate([a, b])
    cdf1 = np.searchsorted(a, allv, side="right") / len(a)
    cdf2 = np.searchsorted(b, allv, side="right") / len(b)
    D = float(np.max(np.abs(cdf1 - cdf2)))
    en = math.sqrt(len(a) * len(b) / (len(a) + len(b)))
    lam = (en + 0.12 + 0.11 / en) * D
    p = 0.0
    for j in range(1, 101):
        p += 2 * (-1) ** (j - 1) * math.exp(-2 * j * j * lam * lam)
    return D, float(min(1, max(0, p)))


def pearson(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    g = np.isfinite(x) & np.isfinite(y)
    x, y = x[g], y[g]
    n = len(x)
    if n < 3 or x.std() == 0 or y.std() == 0:
        return np.nan, np.nan, n
    r = float(np.corrcoef(x, y)[0, 1])
    r = max(-0.9999999, min(0.9999999, r))
    t = r * math.sqrt((n - 2) / (1 - r * r))
    return r, t_sf2(t, n - 2), n


def spearman(x, y):
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    g = np.isfinite(x) & np.isfinite(y)
    if g.sum() < 3:
        return np.nan, np.nan, int(g.sum())
    return pearson(ranks(x[g]), ranks(y[g]))


def mann_kendall(y):
    """Mann-Kendall trend test with Sen's slope (per sample)."""
    y = np.asarray(y, float)
    idx = np.where(np.isfinite(y))[0]
    y = y[idx]
    n = len(y)
    if n < 4:
        return np.nan, np.nan, np.nan
    s = 0
    slopes = []
    for i in range(n - 1):
        dy = y[i + 1:] - y[i]
        s += np.sum(np.sign(dy))
        dx = idx[i + 1:] - idx[i]
        slopes.extend((dy / dx).tolist())
    _, c = np.unique(y, return_counts=True)
    var = (n * (n - 1) * (2 * n + 5) - np.sum(c * (c - 1) * (2 * c + 5))) / 18.0
    z = (s - np.sign(s)) / math.sqrt(var) if var > 0 else 0
    return float(np.median(slopes)), z, 2 * norm_sf(abs(z))


def jarque_bera(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < 8:
        return np.nan, np.nan, np.nan, np.nan
    m = x.mean()
    s2 = np.mean((x - m) ** 2)
    sk = np.mean((x - m) ** 3) / s2 ** 1.5
    ku = np.mean((x - m) ** 4) / s2 ** 2 - 3
    jb = n / 6.0 * (sk ** 2 + ku ** 2 / 4.0)
    return jb, chi2_sf(jb, 2), sk, ku


def binom_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if p <= 0:
        return 0.0
    s = 0.0
    for i in range(k, n + 1):
        s += math.exp(math.lgamma(n + 1) - math.lgamma(i + 1) - math.lgamma(n - i + 1) +
                      i * math.log(p) + ((n - i) * math.log(1 - p) if p < 1 else 0))
    return min(1.0, s)


def fisher_exact(a, b, c, d):
    """One-sided (greater) and two-sided p for the 2x2 table [[a, b], [c, d]]."""
    n = a + b + c + d
    r1, c1 = a + b, a + c

    def hp(x):
        return math.exp(math.lgamma(r1 + 1) + math.lgamma(n - r1 + 1) + math.lgamma(c1 + 1) + math.lgamma(n - c1 + 1)
                        - math.lgamma(n + 1) - math.lgamma(x + 1) - math.lgamma(r1 - x + 1) - math.lgamma(c1 - x + 1)
                        - math.lgamma(n - r1 - c1 + x + 1))
    lo, hi = max(0, r1 + c1 - n), min(r1, c1)
    p0 = hp(a)
    allp = [hp(x) for x in range(lo, hi + 1)]
    two = sum(p for p in allp if p <= p0 * (1 + 1e-9))
    greater = sum(hp(x) for x in range(a, hi + 1))
    return min(1, greater), min(1, two)


def wilson(k, n, z=1.96):
    if n == 0:
        return np.nan, np.nan, np.nan
    p = k / n
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return p, max(0, c - h), min(1, c + h)


def p_words(p):
    if p is None or not np.isfinite(p):
        return "not available"
    if p < 0.001:
        return "p < 0.001 (very strong evidence)"
    if p < 0.01:
        return "p = %.3f (strong evidence)" % p
    if p < 0.05:
        return "p = %.3f (evidence at the 5%% level)" % p
    if p < 0.1:
        return "p = %.2f (weak evidence)" % p
    return "p = %.2f (no evidence - could easily be chance)" % p


def f_sf(F, d1, d2):
    """P(F > F) for the F distribution."""
    if not np.isfinite(F) or F <= 0 or d1 <= 0 or d2 <= 0:
        return np.nan
    return betainc(d2 / 2.0, d1 / 2.0, d2 / (d2 + d1 * F))


def anova_oneway(groups):
    """Classic one-way ANOVA (equal variances): F, df1, df2, p."""
    gs = [np.asarray(g, float)[np.isfinite(g)] for g in groups]
    gs = [g for g in gs if len(g) > 1]
    k = len(gs)
    N = sum(len(g) for g in gs)
    if k < 2:
        return np.nan, np.nan, np.nan, np.nan
    m = np.concatenate(gs).mean()
    ssb = sum(len(g) * (g.mean() - m) ** 2 for g in gs)
    ssw = sum(((g - g.mean()) ** 2).sum() for g in gs)
    F = (ssb / (k - 1)) / (ssw / (N - k)) if ssw > 0 else np.nan
    return F, k - 1, N - k, f_sf(F, k - 1, N - k)


def welch_anova(groups):
    """Welch's ANOVA (unequal variances): F, df1, df2, p."""
    gs = [np.asarray(g, float)[np.isfinite(g)] for g in groups]
    gs = [g for g in gs if len(g) > 1 and g.var(ddof=1) > 0]
    k = len(gs)
    if k < 2:
        return np.nan, np.nan, np.nan, np.nan
    n = np.array([len(g) for g in gs], float)
    mu = np.array([g.mean() for g in gs])
    w = n / np.array([g.var(ddof=1) for g in gs])
    mw = np.sum(w * mu) / np.sum(w)
    A = np.sum(w * (mu - mw) ** 2) / (k - 1)
    tmp = np.sum((1 - w / np.sum(w)) ** 2 / (n - 1))
    B = 1 + 2 * (k - 2) / (k * k - 1) * tmp
    F = A / B
    df2 = (k * k - 1) / (3 * tmp) if tmp > 0 else np.nan
    return F, k - 1, df2, f_sf(F, k - 1, df2)


def kruskal_wallis(groups):
    """Kruskal-Wallis rank test (medians differ?): H, df, p."""
    gs = [np.asarray(g, float)[np.isfinite(g)] for g in groups]
    gs = [g for g in gs if len(g) > 0]
    k = len(gs)
    if k < 2:
        return np.nan, np.nan, np.nan
    allv = np.concatenate(gs)
    r = ranks(allv)
    N = len(allv)
    H = 0.0
    i = 0
    for g in gs:
        H += r[i:i + len(g)].sum() ** 2 / len(g)
        i += len(g)
    H = 12.0 / (N * (N + 1)) * H - 3 * (N + 1)
    _, c = np.unique(allv, return_counts=True)
    corr = 1 - np.sum(c ** 3 - c) / (N ** 3 - N) if N > 1 else 1
    H = H / corr if corr > 0 else H
    return H, k - 1, chi2_sf(H, k - 1)


def brown_forsythe(groups):
    """Brown-Forsythe (Levene with medians) test of equal spread: F, df1, df2, p."""
    gs = [np.asarray(g, float)[np.isfinite(g)] for g in groups]
    return anova_oneway([np.abs(g - np.median(g)) for g in gs if len(g) > 1])


def holm(pvals):
    """Holm-Bonferroni adjusted p-values (same order)."""
    p = np.asarray(pvals, float)
    o = np.argsort(np.where(np.isfinite(p), p, 2))
    m = np.isfinite(p).sum()
    adj = np.full(len(p), np.nan)
    run = 0.0
    for k, i in enumerate(o):
        if not np.isfinite(p[i]):
            continue
        run = max(run, min(1.0, (m - k) * p[i]))
        adj[i] = run
    return adj


def lag1_autocorr(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if len(x) < 4:
        return 0.0
    x = x - x.mean()
    d = np.dot(x, x)
    return float(np.dot(x[:-1], x[1:]) / d) if d > 0 else 0.0


def n_effective(x):
    """Number of independent values allowing for autocorrelation (AR(1) approximation)."""
    n = np.isfinite(np.asarray(x, float)).sum()
    r = min(0.99, max(0.0, lag1_autocorr(x)))
    return max(2.0, n * (1 - r) / (1 + r))


def welch_t_eff(a, b):
    """Welch t test using effective sample sizes (autocorrelated series)."""
    a = np.asarray(a, float)[np.isfinite(a)]
    b = np.asarray(b, float)[np.isfinite(b)]
    if len(a) < 3 or len(b) < 3:
        return np.nan, np.nan, np.nan
    na, nb = n_effective(a), n_effective(b)
    va, vb = a.var(ddof=1) / na, b.var(ddof=1) / nb
    if va + vb <= 0:
        return np.nan, np.nan, np.nan
    t = (a.mean() - b.mean()) / math.sqrt(va + vb)
    df = (va + vb) ** 2 / (va ** 2 / max(na - 1, 1) + vb ** 2 / max(nb - 1, 1))
    return t, df, t_sf2(t, df)


def best_lag(x, y, max_lag):
    """Lag (samples) of y against x giving the highest correlation, and that correlation."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    best = (0, np.nan)
    for L in range(-max_lag, max_lag + 1):
        if L >= 0:
            a, b = x[:len(x) - L], y[L:]
        else:
            a, b = x[-L:], y[:len(y) + L]
        g = np.isfinite(a) & np.isfinite(b)
        if g.sum() < 30:
            continue
        r = np.corrcoef(a[g], b[g])[0, 1]
        if not np.isfinite(best[1]) or r > best[1]:
            best = (L, r)
    return best


# ---------------------------------------------------------------------------
# Spectra: FFT, Welch, Lomb-Scargle, spectrogram
# ---------------------------------------------------------------------------
WINDOWS = {"Hann": np.hanning, "Hamming": np.hamming, "Blackman": np.blackman, "None (rectangular)": np.ones}

KNOWN_PERIODS = [(DAY, "1 day (daily cycle)"), (DAY / 2, "12 hours"), (DAY / 3, "8 hours"), (DAY / 4, "6 hours"),
                 (3600.0, "1 hour"), (1800.0, "30 minutes"), (900.0, "15 minutes"), (600.0, "10 minutes"),
                 (300.0, "5 minutes (typical solar p-mode / mains-logger artefacts)"), (60.0, "1 minute"),
                 (27.27 * DAY, "27 days (solar rotation)"), (7 * DAY, "1 week")]


MAX_GAP_FILL_S = 600.0        # gaps longer than this (10 min) are never filled in for spectra


def prepare_series(t, v, step=None, detrend="linear", qdc=None):
    """Put (t, v) on an even grid (step s), fill short gaps, remove the trend chosen."""
    t = np.asarray(t, float)
    v = np.asarray(v, float)
    g = np.isfinite(t) & np.isfinite(v)
    t, v = t[g], v[g]
    if len(t) < 16:
        raise ValueError("too few points for a spectrum")
    if step is None:
        step = float(np.median(np.diff(t)))
    n = int((t[-1] - t[0]) / step) + 1
    if n > 4000000:
        raise ValueError("the time span is too long for this step (%d points); choose fewer days or a longer step"
                         % n)
    grid = t[0] + np.arange(n) * step
    y = bin_series(t, v, t[0] - step / 2, step, n)
    gaps = float(np.mean(~np.isfinite(y)))
    # only short gaps (up to MAX_GAP_FILL_S) are joined by straight lines; longer gaps are not invented -
    # they become zero after the trend is removed, which adds no false signal (audit F16)
    y = fill_gaps(y, maxgap=max(1, int(MAX_GAP_FILL_S / step)))
    if qdc is not None:
        y = y - np.interp(grid, qdc[0], qdc[1])
    fin = np.isfinite(y)
    if detrend == "mean":
        y = y - np.nanmean(y)
    elif detrend == "linear":
        ii = np.arange(n)
        c = np.polyfit(ii[fin], y[fin], 1) if fin.sum() >= 2 else np.zeros(2)
        y = y - np.polyval(c, ii)
    elif detrend.startswith("high-pass"):
        w = int(3 * 3600 / step) | 1
        y = y - nan_running(y, w, "mean")
        y = y - np.nanmean(y)
    elif detrend == "none":
        pass
    y = np.where(np.isfinite(y), y, 0.0)
    return grid, y, step, gaps


def fft_spectrum(y, step, window="Hann", segments=1):
    """One-sided power spectral density (units^2/Hz); Welch averaging if segments > 1."""
    n = len(y)
    segments = max(1, int(segments))
    L = n if segments == 1 else int(2 * n / (segments + 1))
    L = max(16, L)
    hop = L // 2 if segments > 1 else L
    w = WINDOWS.get(window, np.hanning)(L)
    U = np.sum(w ** 2)
    P = None
    k = 0
    for s in range(0, n - L + 1, hop):
        seg = y[s:s + L] - np.mean(y[s:s + L])
        F = np.fft.rfft(seg * w)
        p = (np.abs(F) ** 2) * step / U
        if L % 2 == 0:
            p[1:-1] *= 2         # even length: DC and Nyquist bins are not doubled
        else:
            p[1:] *= 2           # odd length: there is no Nyquist bin (audit F15)
        P = p if P is None else P + p
        k += 1
        if segments == 1:
            break
    P = P / max(k, 1)
    f = np.fft.rfftfreq(L, step)
    return f[1:], P[1:], k, L


def lomb_scargle(t, y, freqs):
    t = np.asarray(t, float)
    y = np.asarray(y, float) - np.mean(y)
    var = np.var(y)
    out = np.zeros(len(freqs))
    for i, f in enumerate(freqs):
        w = 2 * np.pi * f
        tau = np.arctan2(np.sum(np.sin(2 * w * t)), np.sum(np.cos(2 * w * t))) / (2 * w)
        c = np.cos(w * (t - tau))
        s = np.sin(w * (t - tau))
        out[i] = 0.5 * ((np.dot(y, c) ** 2) / np.dot(c, c) + (np.dot(y, s) ** 2) / np.dot(s, s))
    return out / var if var > 0 else out


def _peak_ratios(f, P, seg_dur):
    """Ratio of each spectral point to the local background, and which points are peaks that can be
    tested. The background is a straight line in log-log (the noise colour) plus a running median of
    what is left, so steep spectra and the ends of the spectrum are followed properly. Peaks with fewer
    than 3 cycles in a segment are not tested."""
    lf, lp = np.log10(f), np.log10(P)
    c = np.polyfit(lf, lp, 1)
    trend = np.polyval(c, lf)
    w = max(5, (len(lp) // 30) | 1)
    bg = trend + nan_running(lp - trend, w, "median")
    r = 10 ** (lp - bg)
    pk = np.zeros(len(r), bool)
    pk[1:-1] = (r[1:-1] > r[:-2]) & (r[1:-1] >= r[2:])
    return r, pk & (f * seg_dur >= 3), c


_FAP_TABLES = {}
_FAP_LOCK = _threading.RLock()


def fft_null_maxima(n, segments, window="Hann"):
    """Largest peak ratio found in spectra of pure random noise of the same length, made the same way
    (Monte-Carlo calibration of the false-alarm chance - audit item 'FFT significance'). Cached."""
    n = int(n)
    key = (n, int(segments), window)
    with _FAP_LOCK:
        if key in _FAP_TABLES:
            return _FAP_TABLES[key]
    N = 400 if n <= 20000 else (200 if n <= 100000 else 100)
    rng = np.random.default_rng(12345)
    mx = []
    for _ in range(N):
        f, P, k, L = fft_spectrum(rng.normal(size=n), 1.0, window, segments)
        g = (f > 0) & (P > 0)
        r, pk, _c = _peak_ratios(f[g], P[g], L * 1.0)
        mx.append(float(r[pk].max()) if pk.any() else 0.0)
    t = np.sort(np.array(mx))
    with _FAP_LOCK:
        _FAP_TABLES[key] = t
    return t


def spectral_findings(f, P, step, n_avg, n_points, duration, window="Hann", segments=None, method="FFT"):
    """Plain-word findings: peaks with false-alarm chance, known periods, noise colour.
    For FFT spectra the false-alarm chance of a peak is the share of pure-noise spectra (same length,
    window and averaging) whose largest peak is as high: tested to give about 1 % false peaks at the 1 %
    level for white, pink, red and steeper noise. For Lomb-Scargle it is an approximation."""
    lines = []
    g = (f > 0) & np.isfinite(P) & (P > 0)
    f, P = f[g], P[g]
    if len(f) < 8:
        return ["Too few points for findings."], []
    segs = int(segments if segments is not None else n_avg) or 1
    seg_dur = duration if segs <= 1 else (2.0 * n_points / (segs + 1)) * step
    ratio, testable, c = _peak_ratios(f, P, seg_dur)
    beta = -c[0]
    kind = ("white noise (equal at all periods)" if beta < 0.5 else
            "pink / flicker noise (1/f)" if beta < 1.5 else
            "red / Brownian noise (1/f\u00b2: slow wandering dominates)" if beta < 2.5 else
            "very steep spectrum (slow changes dominate strongly)")
    lines.append("Background spectrum falls as 1/f^%.2f: %s." % (beta, kind))
    M = len(f)
    calibrated = method == "FFT" and n_points >= 32
    null = fft_null_maxima(n_points, segs, window) if calibrated else None
    floor = 1.0 / (len(null) + 1) if calibrated else 1e-4
    peaks = []
    for i in range(1, len(f) - 1):
        if ratio[i] > ratio[i - 1] and ratio[i] >= ratio[i + 1] and ratio[i] > 3:
            if calibrated:
                fap = (np.sum(null >= ratio[i]) + 1.0) / (len(null) + 1.0) if testable[i] else 1.0
            else:
                k2 = 2 * max(1, n_avg)
                p1 = chi2_sf(ratio[i] * k2, k2)
                fap = 1 - (1 - p1) ** M if p1 < 1 else 1.0
                if p1 * M < 1e-12:
                    fap = p1 * M
            per = 1.0 / f[i]
            peaks.append((fap, per, ratio[i], f[i], P[i]))
    peaks.sort()
    kept = []
    for pk in peaks:
        if all(abs(pk[3] - q[3]) > 3 * (f[1] - f[0]) and abs(math.log(pk[3] / q[3])) > 0.02 for q in kept):
            kept.append(pk)
    peaks = kept
    shown = 0
    rows = []
    for fap, per, r, fr, pw in peaks[:12]:
        cycles = duration / per
        near = [lab for kp, lab in KNOWN_PERIODS if abs(per - kp) / kp < 0.08]
        txt = "Peak at a period of %s (%.3g mHz), %.1f times the background; false-alarm chance %s." % (
            period_words(per), fr * 1000, r, ("%.2g" % fap) if fap > floor * 1.0001 else "< %.2g" % floor)
        if near:
            txt += " Close to %s." % near[0]
        if cycles < 3:
            txt += " Caution: fewer than 3 cycles in the data."
        rows.append({"period_s": per, "freq_hz": fr, "ratio": r, "fap": fap, "near": near[0] if near else "",
                     "cycles": cycles})
        if fap < 0.01:
            lines.append(txt)
            shown += 1
    if shown == 0:
        lines.append("No peak stands out from random noise at the 1% false-alarm level - the variations are "
                     "not regular cycles.")
    if calibrated:
        lines.append("False-alarm chances come from %d spectra of pure random noise made the same way "
                     "(checked to give about 1 %% false peaks at the 1 %% level)." % len(null))
    else:
        lines.append("False-alarm chances for Lomb-Scargle are approximate (not calibrated by simulation).")
    # harmonics among significant peaks
    sig = [r for r in rows if r["fap"] < 0.01]
    for a in sig:
        for b in sig:
            if b["period_s"] < a["period_s"]:
                q = a["period_s"] / b["period_s"]
                if abs(q - round(q)) < 0.05 and 2 <= round(q) <= 6:
                    lines.append("%s is the %d%s harmonic of %s (a non-sinusoidal repeating shape)." % (
                        period_words(b["period_s"]), round(q), {2: "nd", 3: "rd"}.get(round(q), "th"),
                        period_words(a["period_s"])))
    lines.append("Shortest period resolved %s (twice the step); longest %s (the whole span)." % (
        period_words(2 * step), period_words(duration)))
    return lines, rows


def spectrogram(y, step, seg_s=3600, window="Hann"):
    L = max(16, int(seg_s / step))
    hop = max(1, L // 4)
    w = WINDOWS.get(window, np.hanning)(L)
    U = np.sum(w ** 2)
    cols = []
    centres = []
    for s in range(0, len(y) - L + 1, hop):
        seg = y[s:s + L] - np.mean(y[s:s + L])
        p = np.abs(np.fft.rfft(seg * w)) ** 2 * step / U
        if L % 2 == 0:
            p[1:-1] *= 2         # even length: DC and Nyquist bins are not doubled
        else:
            p[1:] *= 2           # odd length: there is no Nyquist bin (audit F15)
        cols.append(p[1:])
        centres.append((s + L / 2) * step)
    f = np.fft.rfftfreq(L, step)[1:]
    return np.array(centres), f, np.array(cols).T if cols else np.zeros((len(f), 0))


# ---------------------------------------------------------------------------
# Many days
# ---------------------------------------------------------------------------
def day_summary(dd):
    x = dd.vclean
    s = {"date": dd.date, "coverage": dd.quality.get("coverage", 0), "flat": dd.quality.get("flat", False),
         "n_events": len([e for e in dd.events if e.score >= 45]),
         "n_likely": len([e for e in dd.events if e.score >= 70 or e.flare is not None and e.score >= 40]),
         "tx_off_min": sum((b - a) for a, b in dd.tx_off) / 60.0, "clipped": dd.quality.get("clipped", 0),
         "spikes": dd.quality.get("spikes", 0)}
    if x is None or np.isfinite(x).sum() < 30:
        s.update(day_med=np.nan, night_med=np.nan, ratio=np.nan, noise=np.nan, mean=np.nan)
        return s
    day = dd.daylight >= 0.999
    night = dd.dlit <= 0.001
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        s["mean"] = float(np.nanmean(x))
        s["day_med"] = float(np.nanmedian(x[day])) if np.isfinite(x[day]).any() else np.nan
        s["night_med"] = float(np.nanmedian(x[night])) if np.isfinite(x[night]).any() else np.nan
        s["ratio"] = s["day_med"] / s["night_med"] if s["night_med"] and np.isfinite(s["night_med"]) else np.nan
        s["day_noise"] = robust_sigma(np.diff(x[day])) if np.isfinite(x[day]).sum() > 10 else np.nan
        s["night_noise"] = robust_sigma(np.diff(x[night])) if np.isfinite(x[night]).sum() > 10 else np.nan
        s["noise"] = robust_sigma(np.diff(x))
    return s


def heatmap_matrix(lib, dates, step=300):
    n = int(DAY // step)
    M = np.full((len(dates), n), np.nan)
    for i, d in enumerate(dates):
        tb, vb, t, v = day_binned(lib, d, step)
        lo, hi = (np.nanpercentile(vb, [5, 95]) if np.isfinite(vb).any() else (0, 0))
        if is_flat(lo, hi, is_volts(lib, d)):
            continue
        y, _ = clean_binned(tb, vb, step)
        M[i] = y
    return M


def superposed_epoch(series_getter, epochs, before_min=30, after_min=120, step=60, n_random=300,
                     random_pool=None, rng=None):
    """Average residual around each epoch (e.g. flare peaks) and compare with random
    daytime epochs (permutation test of the mean change)."""
    rng = rng or np.random.default_rng(1)
    lags = np.arange(-int(before_min * 60 / step), int(after_min * 60 / step) + 1)
    rows = []
    for e in epochs:
        seg = series_getter(e, lags * step)
        if seg is not None and np.isfinite(seg).sum() > 0.7 * len(lags):
            base = np.nanmedian(seg[lags < 0])
            rows.append(seg - base)
    if not rows:
        return None
    A = np.vstack(rows)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        mean = np.nanmean(A, axis=0)
        se = np.nanstd(A, axis=0, ddof=1) / np.sqrt(np.sum(np.isfinite(A), axis=0))
    post = (lags >= 0) & (lags <= int(30 * 60 / step))
    obs = float(np.nanmean(mean[post]))
    rand = []
    if random_pool:
        R = []
        for e in rng.choice(random_pool, size=min(n_random * 3, len(random_pool) * 3), replace=True):
            seg = series_getter(e, lags * step)
            if seg is not None and np.isfinite(seg).sum() > 0.7 * len(lags):
                R.append(seg - np.nanmedian(seg[lags < 0]))
            if len(R) >= n_random * len(rows) // max(1, len(rows)) + n_random:
                break
        R = np.array(R) if R else np.zeros((0, len(lags)))
        for _ in range(500):
            if len(R) < len(rows):
                break
            pick = R[rng.choice(len(R), size=len(rows), replace=False)]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                rand.append(float(np.nanmean(np.nanmean(pick, axis=0)[post])))
    rand = np.array(rand)
    if len(rand):
        p = (np.sum(np.abs(rand) >= abs(obs)) + 1) / (len(rand) + 1)
    else:
        p = np.nan
    return {"lags_min": lags * step / 60.0, "mean": mean, "se": se, "n": len(rows), "obs": obs,
            "random": rand, "p": p, "rows": A}


# ---------------------------------------------------------------------------
# Synthetic data (for testing and teaching)
# ---------------------------------------------------------------------------
def synthetic_day(d, geom, step=5.0, sids=(), noise=0.004, seed=0, tx_off=None, base=0.55, day_rise=0.12):
    """A made-up day: night level with slow wandering, higher daytime level following
    the sun on the path, sunrise/sunset dips, chosen SIDs (start, amplitude, rise min,
    decay min) and an optional transmitter-off period."""
    rng = np.random.default_rng(seed)
    t0 = day_start(d)
    t = t0 + np.arange(0, DAY, step)
    dl = geom.daylight_fraction(t, GROUND_SZA)
    walk = np.cumsum(rng.normal(0, 1, len(t)))
    walk = (walk - nan_running(walk, int(7200 / step) | 1, "mean")) * noise * 0.6
    night = (1 - geom.daylight_fraction(t, D_REGION_SZA))
    v = base + day_rise * dl + walk * night + rng.normal(0, noise, len(t))
    for tt, lab in terminator_times(geom, d):
        v -= 0.05 * np.exp(-0.5 * ((t - tt) / 900.0) ** 2)
    for s0, A, rise, decay in sids:
        x = t - s0
        r = np.where((x >= 0) & (x < rise * 60), A * (x / (rise * 60)), 0)
        dcy = np.where(x >= rise * 60, A * np.exp(-(x - rise * 60) / (decay * 60)), 0)
        v += r + dcy
    if tx_off:
        a, b = tx_off
        m = (t >= a) & (t < b)
        v[m] = base - 0.08 + rng.normal(0, noise / 3, m.sum())
    return t, v


def write_spd(path, t, v, name="CH 1", note="Synthetic data made by VLF Analyser"):
    """Write a single-channel Radio-SkyPipe .spd file."""
    nt = (note + "\r\n*[[*Logged Using UT\xffCHL0%s\xff*]]*" % name).encode("latin-1", "replace")
    ole = np.asarray(t) / DAY + 25569.0
    hdr = b"0207340000" + struct.pack("<6d", ole[0], ole[-1], 0, 0, 0, 0) + struct.pack("<h", 0)
    hdr += b"VLF Anlysr" + b"VLF Analyser".ljust(20) + b"synthetic".ljust(20) + b"".ljust(40)
    hdr += struct.pack("<h", 1) + struct.pack("<i", len(nt))
    data = np.column_stack([ole, np.asarray(v, float)]).astype("<f8").tobytes()
    with open(path, "wb") as f:
        f.write(hdr + nt + data)


# ---------------------------------------------------------------------------
# V1.8: several receivers at once - every station of every receiver, and SIDs that match GOES flares
# ---------------------------------------------------------------------------
def main_tx(settings):
    tx = TRANSMITTERS[int(settings.get("tx_index", 0)) % len(TRANSMITTERS)]
    if "tx_custom" in settings and settings.get("tx_index") == -1:
        tx = tuple(settings["tx_custom"])
    return tx


def station_geom(lib, name, settings):
    """Signal path of one station: the transmitter from its name (when 'transmitter from the channel
    name' is on) and the position of the receiver it comes from (Receivers window), else the main ones."""
    rx = lib.station_receiver(name) if hasattr(lib, "station_receiver") else ""
    lat, lon = float(settings["rx_lat"]), float(settings["rx_lon"])
    pos = (settings.get("rx_positions") or {}).get(rx)
    if pos:
        lat, lon = float(pos[0]), float(pos[1])
    tx = None
    if settings.get("tx_auto", True):
        tx = tx_for_channel(lib.station_base(name) if hasattr(lib, "station_base") else name)
    return PathGeometry(lat, lon, tx or main_tx(settings))


def analyse_station(lib, d, k, settings, goes=None):
    """One day of one station (index k in the station list) with its own path, on a copy of the library
    so it can run in a background job while other stations are being read."""
    names = lib.channel_names()
    name = names[k] if k < len(names) else "CH %d" % (k + 1)
    snap = lib.snapshot(k)
    geom = station_geom(lib, name, settings)
    dd = analyse_day(snap, d, geom, settings, goes)
    dd.channel_name = name
    dd.station_base = lib.station_base(name) if hasattr(lib, "station_base") else name
    dd.receiver_name = lib.station_receiver(name) if hasattr(lib, "station_receiver") else ""
    dd.tx = geom.tx
    return dd, geom


def stations_on_day(lib, d, wanted=None):
    """Stations (index, name) with real data on a day; wanted: a set of station names to keep."""
    out = []
    names = lib.channel_names()
    for k, n in enumerate(names):
        if wanted is not None and n not in wanted:
            continue
        if not any(n in lib.names.get(p, ()) for p in lib.files.get(d, [])):
            continue
        t, v = lib.day(d, k)
        if len(t) > 100 and np.isfinite(v).any() and np.nanpercentile(v, 95) - np.nanpercentile(v, 5) > 0:
            out.append((k, n))
    return out


def goes_matched_rows(d, dd, geom, include_unmatched=False, min_flux=0.0):
    """Rows for the 'SIDs matching GOES flares' list from one analysed station-day."""
    rows = []
    for e in dd.events:
        fl = e.flare
        if fl is None:
            if not include_unmatched or e.score < 45 or getattr(e, "recurring", False) or \
                    max(e.daylight, e.daylight_peak) < 0.5:
                continue
        elif np.isfinite(fl.get("flux", np.nan)) and fl["flux"] < min_flux:
            continue
        rows.append({"date": d, "receiver": getattr(dd, "receiver_name", "") or getattr(dd, "receiver", ""),
                     "station": getattr(dd, "station_base", "") or getattr(dd, "channel_name", ""),
                     "channel": getattr(dd, "channel_name", ""), "tx": geom.tx, "path_km": geom.length_km,
                     "start": e.start, "peak": e.peak, "end": e.end, "score": e.score,
                     "vlf_score": getattr(e, "vlf_score", e.base_score), "amp": e.amp, "units": dd.units,
                     "snr": e.snr, "rise": e.rise_min, "decay": e.decay_min, "verdict": e.verdict,
                     "flare": fl, "alts": list(getattr(e, "flare_alts", []) or []),
                     "lag": getattr(e, "lag_min", np.nan), "goes_text": e.goes_text,
                     "artefact": getattr(e, "artefact", ""),
                     "data_warn": "; ".join(w[1] for w in getattr(dd, "warnings", []) if w[0] == "high")})
    return rows


def flare_key(row):
    f = row["flare"]
    return None if f is None else (row["date"], f["cls"], int(round(f["peak"] / 60.0)))


def mark_shared_flares(rows):
    """For each row, how many other stations (on any receiver) saw the same flare, and which."""
    by = {}
    for r in rows:
        k = flare_key(r)
        if k is not None:
            by.setdefault(k, []).append(r)
    for r in rows:
        grp = by.get(flare_key(r), []) if flare_key(r) is not None else []
        others = [x for x in grp if x is not r]
        r["others"] = ["%s on %s" % (x["station"], x["receiver"]) if x["receiver"] else x["station"]
                       for x in others]
        r["n_receivers"] = len({x["receiver"] for x in grp}) if grp else 1
    return by


def detection_rates(per_station):
    """Per station: flares in path daylight while it recorded, and how many it detected.
    per_station: {(receiver, station): [flare_response rows of every day]}."""
    out = []
    for (rx, st), frs in per_station.items():
        seen = [x for x in frs if x["daylight"] >= 0.5 and np.isfinite(x["z"])]
        byc = {}
        for x in seen:
            c = x["flare"]["cls"][:1].upper()
            c = "M/X" if c in "MX" else c if c in "C" else "B or less"
            a = byc.setdefault(c, [0, 0])
            a[0] += 1
            a[1] += x["sid"] is not None
        out.append((rx, st, len(seen), sum(1 for x in seen if x["sid"] is not None), byc))
    return out


# ---------------------------------------------------------------------------
# V1.9: logbook notes, provenance of saved files, session log, feedback (as in 1420MHz Drift Scan Studio)
# ---------------------------------------------------------------------------
def _notes_path():
    return os.path.join(app_folder(), "logbook.json")


def load_notes():
    try:
        with open(_notes_path(), encoding="utf-8") as f:
            d = json.load(f)
        return d if isinstance(d, dict) else {}
    except Exception:
        return {}


def note_key(receiver, d):
    return "%s|%s" % (receiver or "receiver", d.isoformat() if hasattr(d, "isoformat") else d)


def get_note(receiver, d):
    return str(load_notes().get(note_key(receiver, d), ""))


def set_note(receiver, d, text):
    """Logbook: a note for one receiver and day (e.g. 'aerial moved', 'DHO38 maintenance'), kept in
    logbook.json in the program folder; shown in the interpretation, the trace windows and reports."""
    n = load_notes()
    k = note_key(receiver, d)
    text = (text or "").strip()
    if text:
        n[k] = text
    else:
        n.pop(k, None)
    p = _notes_path()
    with open(p + ".tmp", "w", encoding="utf-8") as f:
        json.dump(n, f, indent=1, sort_keys=True)
    os.replace(p + ".tmp", p)


def provenance(out_path, inputs=(), settings=None, extra=None):
    """Write <saved file>.provenance.json beside a saved file: program and version, when, the input files
    (name, size, SHA-256), the settings and anything else that made it - so a result can always be traced
    back and repeated (V1.9, as in 1420MHz Drift Scan Studio). Returns the path written, or None."""
    try:
        import platform
        ins = []
        for p in list(inputs)[:500]:
            try:
                ins.append({"file": os.path.basename(p), "folder": os.path.basename(os.path.dirname(p)),
                            "bytes": os.path.getsize(p), "sha256": sha256_file(p)})
            except OSError:
                ins.append({"file": os.path.basename(p), "missing": True})
        rec = {"program": PROGRAM, "version": VERSION, "version_date": VERSION_DATE, "status": STATUS,
               "saved_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "file": os.path.basename(out_path),
               "python": platform.python_version(),
               "packages": {k: v for k, v, sp, st in package_report()},
               "inputs": ins}
        if settings:
            rec["settings"] = {k: v for k, v in settings.items() if not k.startswith("_") and
                               k not in ("data_folder", "last_day", "show_stations")}
        if extra:
            rec.update(extra)
        q = out_path + ".provenance.json"
        with open(q, "w", encoding="utf-8") as f:
            json.dump(rec, f, indent=1, default=str)
        return q
    except Exception:
        return None


SESSION = {"path": "", "prev_abnormal": ""}


def session_start():
    """Start the session log (session_log.txt in the program folder) and notice whether the last run
    ended normally (a 'running' marker is left behind by a crash)."""
    d = app_folder()
    SESSION["path"] = os.path.join(d, "session_log.txt")
    flag = os.path.join(d, "running.flag")
    if os.path.exists(flag):
        try:
            with open(flag, encoding="utf-8") as f:
                SESSION["prev_abnormal"] = f.read().strip() or "the last run did not end normally"
        except Exception:
            SESSION["prev_abnormal"] = "the last run did not end normally"
    try:
        if os.path.exists(SESSION["path"]) and os.path.getsize(SESSION["path"]) > 2000000:
            os.replace(SESSION["path"], SESSION["path"] + ".old")
        with open(flag, "w", encoding="utf-8") as f:
            f.write("started %s" % time.strftime("%Y-%m-%d %H:%M:%S"))
    except Exception:
        pass
    session_log("---- %s %s %s started ----" % (PROGRAM, VERSION, STATUS))


def session_log(msg):
    try:
        with open(SESSION["path"] or os.path.join(app_folder(), "session_log.txt"), "a", encoding="utf-8") as f:
            f.write("%s  %s\n" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg))
    except Exception:
        pass


def session_end():
    session_log("---- ended normally ----")
    try:
        os.remove(os.path.join(app_folder(), "running.flag"))
    except OSError:
        pass


def session_log_tail(n=200):
    """The last n lines of the session log, with the home folder written as ~ (no user name)."""
    p = SESSION["path"] or os.path.join(app_folder(), "session_log.txt")
    try:
        with open(p, "rb") as f:
            f.seek(max(0, os.path.getsize(p) - 60000))
            t = f.read().decode("utf-8", "replace")
    except Exception:
        return ""
    t = "\n".join(t.splitlines()[-n:])
    home = os.path.expanduser("~")
    if home and len(home) > 3:
        for h in sorted({home, home.replace("\\", "/"), home.replace("/", "\\")}, key=len, reverse=True):
            t = t.replace(h, "~")
    return t


FEEDBACK_URL = ""            # web address of the feedback script on astronomy.me.uk, once Reece has set it up
FEEDBACK_TYPES = [("problem", "Problem - something does not work"), ("suggestion", "Suggestion or idea"),
                  ("question", "Question"), ("praise", "Praise - something works well")]
FEEDBACK_SLIDERS = [("overall", "Overall", "Poor", "Excellent"), ("ease", "Ease of use", "Confusing", "Easy"),
                    ("reliability", "Reliability", "Crashes often", "No problems")]
MAILTO_MAX = 1800


def _feedback_settings():
    try:
        with open(os.path.join(app_folder(), "feedback.json"), encoding="utf-8") as f:
            d = json.load(f)
        return d if isinstance(d, dict) else {}
    except Exception:
        return {}


def _valid_address(a):
    a = (a or "").strip()
    if not a or len(a) > 200 or any(c in a for c in " \t\r\n<>,;\"'?&%"):
        return ""
    user, at, dom = a.rpartition("@")
    return a if (at and user and "." in dom and not dom.startswith(".") and not dom.endswith(".")) else ""


def feedback_address():
    """(address, where it came from). Not written into the program: read from 'to' in feedback.json in the
    program folder, the variable VLF_FEEDBACK_TO, or a file feedback_address.txt beside the program, in the
    folder it was started from, or up to three folders above either ('', '') if none."""
    a = _valid_address(_feedback_settings().get("to"))
    if a:
        return a, "feedback.json"
    a = _valid_address(os.environ.get("VLF_FEEDBACK_TO"))
    if a:
        return a, "VLF_FEEDBACK_TO"
    starts = [app_folder(), os.getcwd()] + ([os.environ["VLF_ANALYSER_HOME"]] if os.environ.get("VLF_ANALYSER_HOME")
                                            else [])
    try:
        if sys.argv and sys.argv[0]:
            starts.append(os.path.dirname(os.path.abspath(sys.argv[0])))
    except Exception:
        pass
    try:
        starts.append(os.path.dirname(os.path.abspath(__file__)))
    except Exception:
        pass
    seen = []
    for st in starts:
        d = st
        for _ in range(4):
            if d and d not in seen:
                seen.append(d)
                q = os.path.join(d, "feedback_address.txt")
                try:
                    if os.path.isfile(q):
                        with open(q, encoding="utf-8-sig") as f:
                            for ln in f:
                                a = _valid_address(ln.split("#")[0])
                                if a:
                                    return a, q
                except Exception:
                    pass
            nd = os.path.dirname(d)
            if nd == d:
                break
            d = nd
    return FEEDBACK_EMAIL, "built in"


def feedback_send_url():
    u = (_feedback_settings().get("send_url") or os.environ.get("VLF_FEEDBACK_URL") or FEEDBACK_URL or "").strip()
    low = u.lower()
    return u if (low.startswith("https://") or low.startswith("http://127.0.0.1") or
                 low.startswith("http://localhost")) else ""


def feedback_details(edition="", extra=()):
    import platform
    d = [("Program", PROGRAM), ("Version", "%s %s (%s)" % (VERSION, STATUS, VERSION_DATE)),
         ("Edition", edition or ("GNU Radio Companion" if os.environ.get("VLF_ANALYSER_HOME") else "Standalone")),
         ("Date", time.strftime("%Y-%m-%d %H:%M:%S") + " local, " + time.strftime("%Y-%m-%d %H:%M",
                                                                                   time.gmtime()) + " UTC"),
         ("Operating system", platform.platform()), ("Python", platform.python_version()),
         ("Packages", ", ".join("%s %s" % (k, v or "-") for k, v, sp, st in package_report()))]
    try:
        from gnuradio import gr
        d.append(("GNU Radio", gr.version()))
    except Exception:
        pass
    return d + list(extra)


def feedback_report(data):
    tl = dict(FEEDBACK_TYPES).get(data.get("type"), data.get("type") or "")
    L = ["%s - feedback" % PROGRAM, "=" * 40, "%-13s %s" % ("Type:", tl)]
    for k, title, lo, hi in FEEDBACK_SLIDERS:
        v = (data.get("ratings") or {}).get(k)
        L.append("%-13s %s" % (title + ":", ("%d / 10   (0 = %s, 10 = %s)" % (v, lo, hi)) if v is not None
                               else "not rated"))
    L += ["", "Feedback:", (data.get("text") or "").strip() or "(none written)", ""]
    who = (data.get("name") or "").strip()
    em = (data.get("email") or "").strip()
    L.append("%-13s %s" % ("From:", (who + (" <%s>" % em if em else "")).strip() or "not given"))
    L += ["", "Details (filled in by the program):"]
    for k, v in data.get("details") or []:
        L.append("  %-17s %s" % (k + ":", v))
    if data.get("log"):
        L += ["", "Session log (last lines):", data["log"]]
    return "\n".join(L) + "\n"


def feedback_subject(data):
    tl = dict(FEEDBACK_TYPES).get(data.get("type"), "").split(" - ")[0]
    return "%s %s feedback - %s" % (PROGRAM, VERSION, tl or "feedback")


def feedback_mailto(to, data, full_text):
    """mailto: link; if too long for an email program, the text is cut and says the rest is on the clipboard."""
    from urllib.parse import quote

    def url(body):
        return "mailto:%s?subject=%s&body=%s" % (quote(to, safe="@"), quote(feedback_subject(data), safe=""),
                                                 quote(body.replace("\r\n", "\n").replace("\n", "\r\n"), safe=""))
    u = url(full_text)
    if len(u) <= MAILTO_MAX:
        return u, False
    note = "\n\n[The full feedback is on the clipboard - please paste it here (Ctrl+V) before pressing Send.]\n"
    short = dict(data, log="", details=(data.get("details") or [])[:3])
    text = (data.get("text") or "").strip()
    lo, hi = 0, len(text)
    best = url(feedback_report(dict(short, text="")) + note)
    while lo <= hi:
        mid = (lo + hi) // 2
        cand = url(feedback_report(dict(short, text=text[:mid] + (" ..." if mid < len(text) else ""))) + note)
        if len(cand) <= MAILTO_MAX:
            best, lo = cand, mid + 1
        else:
            hi = mid - 1
    return best, True


def feedback_post(url, payload, timeout=20):
    """Send directly: JSON to the feedback script. (ok, message)."""
    import urllib.error
    req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), method="POST",
                                 headers={"Content-Type": "application/json; charset=utf-8",
                                          "User-Agent": "VLF-Analyser/%s" % VERSION})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            txt = r.read(4000).decode("utf-8", "replace")
            try:
                ok = bool(json.loads(txt).get("ok"))
            except Exception:
                ok = txt.strip().upper().startswith("OK")
            return ok, ("sent" if ok else "the server answered: %s" % txt[:200])
    except urllib.error.HTTPError as ex:
        return False, "the server refused it (%s %s)" % (ex.code, ex.reason)
    except Exception as ex:
        return False, "it could not reach the server (%s)" % ex


# ---------------------------------------------------------------------------
# Self-test: the checks from the 8 December 2026 software audit (Tools > Self-test, or --selftest)
# ---------------------------------------------------------------------------
def self_test():
    """Run the regression checks on made-up files; returns [(name, passed, detail)]."""
    import tempfile
    import shutil
    out = []
    td = tempfile.mkdtemp(prefix="vlf_selftest_")
    saved_bst = SPD_BST.get("on")

    def check(name, fn):
        try:
            ok, detail = fn()
        except Exception as e:
            ok, detail = False, "error: %s" % e
        out.append((name, bool(ok), detail))
    try:
        d = _dt.date(2026, 6, 15)

        def f01():
            with open(os.path.join(td, "a_2026-06-15.csv"), "w") as f:
                f.write("time,NAA,DHO38\n2026-06-15 00:00:00,10,20\n2026-06-15 01:00:00,11,21\n")
            with open(os.path.join(td, "b_2026-06-15.csv"), "w") as f:
                f.write("time,DHO38,NAA\n2026-06-15 00:30:00,21,11\n")
            L = Library()
            L.scan(td)
            L.channel = L.all_names.index("DHO38")
            a = [float(x) for x in L.day(d)[1]]
            b = [float(x) for x in L.snapshot().day(d)[1]]
            return a == b == [20, 21, 21], "main %s, copy for a survey %s" % (a, b)
        check("F01 a survey reads the same station by name", f01)

        def f02():
            p = os.path.join(td, "blank.csv")
            with open(p, "w") as f:
                f.write("time,A,B,C\n2026-06-15 00:00:00,1,,3\n2026-06-15 00:00:10,4,5,6\n")
            r = read_any(p)
            return np.isnan(r.v[0, 1]) and r.v[0, 2] == 3, "first row read as %s" % r.v[0].tolist()
        check("F02 a blank CSV cell stays missing", f02)

        def f03():
            p = os.path.join(td, "frac.csv")
            with open(p, "w") as f:
                f.write("2026-06-15 00:00:00.100, 1\n2026-06-15 00:00:00.900, 2\n2026-06-15 00:00:01.100, 3\n")
            r = read_any(p)
            dt = float(r.t[1] - r.t[0])
            return abs(dt - 0.8) < 1e-3, "0.1 s and 0.9 s are %.3f s apart" % dt
        check("F03 fractions of a second are kept", f03)

        def f04():
            SPD_BST["on"] = True
            sub = os.path.join(td, "bst")
            os.makedirs(sub)
            t = day_start(_dt.date(2026, 6, 16)) + np.arange(0, 1800, 10.0)
            write_spd(os.path.join(sub, "UT260616.spd"), t, np.ones(len(t)))
            L = Library()
            L.scan(sub)
            n = len(L.day(d)[0])
            SPD_BST["on"] = saved_bst
            return n > 0, "%d samples found on 15 June UT from a file named 16 June (BST)" % n
        check("F04 summer-time files keep their first hour", f04)

        def f06():
            names = ["GQD 22.1 kHz", "HWU 21.75 kHz", "ROSNAY2 21.75 kHz", "ANTHORN 19.6 kHz", "23k4", "NAA"]
            got = [tx_for_channel(n) for n in names]
            want = [22.1, 21.75, 21.75, 19.6, 23.4, 24.0]
            ok = all(g is not None and abs(g[1] - w) < 0.01 for g, w in zip(got, want))
            return ok, "; ".join("%s -> %s %.2f" % (n, g[0], g[1]) if g else "%s -> ?" % n for n, g in zip(names, got))
        check("F06 the frequency picks the right transmitter", f06)

        def f09():
            t0 = day_start(d)

            def ev():
                return SIDEvent(start=t0 + 43200, peak=t0 + 43800, end=t0 + 46000, base_score=72, score=72,
                                notes=[], daylight=1.0, daylight_peak=1.0, recurring=False, near_term_min=300,
                                rise_min=5, decay_min=20, amp=1, amp_db=1, snr=10, verdict="", importance="",
                                definiteness=0, goes_text="", flare=None, lag_min=np.nan)

            class DD:
                pass
            dd = DD()
            dd.events = [ev()]
            dd.daylight = None
            g = GoesDay()
            g.t = t0 + np.arange(0, DAY, 60.0)
            g.long = np.full(len(g.t), 1e-6)
            g.short = g.long / 10
            fr = globals()["flare_responses"]
            globals()["flare_responses"] = lambda *a, **k: []      # only the matching is tested here
            try:
                match_goes(dd, g, {})
                s1 = dd.events[0].score
                g2 = GoesDay()
                g2.catalogue = True
                g2.flares = [{"begin": t0 + 43000, "peak": t0 + 43500, "end": t0 + 44000, "cls": "C2.0",
                              "flux": 2e-6, "sat": 18}]
                match_goes(dd, g2, {})
                match_goes(dd, GoesDay(), {})
            finally:
                globals()["flare_responses"] = fr
            lag = dd.events[0].lag_min
            return s1 == 72 and not np.isfinite(lag), "score with flux but no flare list %s (unchanged); " \
                "lag after re-matching to nothing: %s" % (s1, lag)
        check("F09/F11 GOES: no penalty without a flare list; re-matching resets", f09)

        def g01():
            t0 = day_start(d)

            class DD:
                pass
            dd = DD()
            dd.events = [SIDEvent(start=t0 + 43200, peak=t0 + 43800, end=t0 + 46000, base_score=72, score=72,
                                  notes=[], daylight=1.0, daylight_peak=1.0, recurring=False, near_term_min=300,
                                  rise_min=5, decay_min=20, amp=1, amp_db=1, snr=10, verdict="", importance="",
                                  definiteness=0, goes_text="", flare=None, lag_min=np.nan)]
            g = GoesDay()
            g.catalogue = True
            g.flares = [{"begin": t0 + 42900, "peak": t0 + 43300, "end": t0 + 44000, "cls": "C3.0", "flux": 3e-6},
                        {"begin": t0 + 43100, "peak": t0 + 43500, "end": t0 + 44000, "cls": "C1.0", "flux": 1e-6}]
            g.t = t0 + np.arange(0, DAY, 60.0)
            g.long = np.full(len(g.t), 1e-6)
            fr = globals()["flare_responses"]
            globals()["flare_responses"] = lambda *a, **k: []
            try:
                match_goes(dd, g, {})
                e = dd.events[0]
                alts_ok = e.flare["cls"] == "C3.0" and [f["cls"] for f in e.flare_alts] == ["C1.0"]
                got = (e.flare["cls"], [f["cls"] for f in e.flare_alts])
                g.flares = []                                   # list known, but a data gap at the event
                g.long[(g.t > t0 + 41000) & (g.t < t0 + 45000)] = np.nan
                match_goes(dd, g, {})
                gap_ok = e.score == 72 and "gap" in e.goes_text
                g.long[:] = 1e-6                                 # full cover, no flare: penalty applies
                match_goes(dd, g, {})
                pen_ok = e.score == 62
            finally:
                globals()["flare_responses"] = fr
            return alts_ok and gap_ok and pen_ok, "best %s, others %s; score in a GOES gap %s; with full cover %s (no flare: -10)" % (
                got[0], got[1], 72 if gap_ok else "wrong", e.score)
        check("G01 other flare matches kept; GOES data gaps minute by minute", g01)

        def p01():
            rep = package_report()
            bad = [r for r in rep if r[3] == "missing"]
            txt = "; ".join("%s %s (tested %s)%s" % (k, v or "not installed", sp,
                                                     " - OUTSIDE the tested range" if st == "outside" else "")
                            for k, v, sp, st in rep)
            return not bad, txt
        check("P01 packages present and within the tested versions", p01)

        def p02():
            fb = Library()
            fb.files, fb.names = {}, {}
            old = MEM_CAP["bytes"]
            MEM_CAP["bytes"] = 3 * 8 * 1000 + 100          # room for three of the made-up files below
            ps = []
            try:
                for i in range(6):
                    p = os.path.join(td, "m%d_2026-06-15.csv" % i)
                    with open(p, "w") as f:
                        f.write("time,X\n" + "".join("2026-06-15 00:%02d:%02d,%d\n" % (j // 60, j % 60, j)
                                                      for j in range(1000)))
                    ps.append(p)
                    fb.read_file(p)
                held, cap = fb.memory_used()
            finally:
                MEM_CAP["bytes"] = old
            ok_mem = held <= 3 * 8 * 1000 + 100 + 30000 and len(fb.fcache) < 6
            data = b"VLF test download"
            _manifest_put("selftest_check.bin", "https://example.noaa.gov/x", data)
            ok_sum = cached_file_ok("selftest_check.bin", data) and not cached_file_ok("selftest_check.bin",
                                                                                       data + b"!")
            with _MANIFEST_LOCK:
                m = _manifest()
                m.pop("selftest_check.bin", None)
                with open(_manifest_path(), "w", encoding="utf-8") as f:
                    json.dump(m, f, indent=0)
            refused = False
            try:
                http_get("http://example.com/evil", None)
            except RuntimeError:
                refused = True
            return ok_mem and ok_sum and refused, ("%d of 6 files kept in memory (limit test); damaged cached "
                                                   "download detected: %s; non-NOAA address refused: %s"
                                                   % (len(fb.fcache), ok_sum, refused))
        check("P02 memory limit, download checksums and allowed addresses", p02)

        def s01():
            sh = globals().get("shot_accuracy")
            if sh is None:
                return True, "screenshot module not loaded (engine tested on its own)"
            r = sh(size="710x351", trials=1)
            shifts = [c["shift_px"] for c in r["colours"].values()]
            ok = r["median_err_pct"] < 1.0 and r["p95_err_pct"] < 3.0 and r["cover"] > 0.6 and \
                all(abs(x) <= 1 for x in shifts)
            return ok, "known traces read back: median error %.2f %% of full scale, 95 %% within %.2f %%, %.0f %% " \
                "of columns read, time shift %s px" % (r["median_err_pct"], r["p95_err_pct"], 100 * r["cover"],
                                                     max(shifts, key=abs) if shifts else "?")
        check("S01 screenshot reading accuracy (made-up 710x351 chart)", s01)

        def c01():
            rng = np.random.default_rng(7)
            n, hits, runs = 720, 0, 200
            fr = np.fft.rfftfreq(n)
            amp = np.zeros(len(fr))
            amp[1:] = fr[1:] ** -0.5                     # pink noise: no real cycles in it
            for _ in range(runs):
                y = np.fft.irfft(amp * (rng.normal(size=len(fr)) + 1j * rng.normal(size=len(fr))), n)
                f, P, k, L = fft_spectrum(y, 60.0, "Hann", 1)
                rows = spectral_findings(f, P, 60.0, k, n, n * 60.0)[1]
                hits += any(r["fap"] < 0.01 for r in rows)
            y = rng.normal(size=n) + 0.5 * np.sin(2 * np.pi * np.arange(n) / 48.0)
            f, P, k, L = fft_spectrum(y, 60.0, "Hann", 1)
            rows = spectral_findings(f, P, 60.0, k, n, n * 60.0)[1]
            found = any(r["fap"] < 0.01 and abs(r["period_s"] / 60.0 - 48) < 2 for r in rows)
            return hits <= 8 and found, "%d of %d pure-noise spectra had a 'significant' peak at the 1 %% level " \
                "(about 2 expected; before V1.7 more than half did); a real 48-minute cycle found: %s" % (hits, runs, found)
        check("C01 FFT false-alarm chance is calibrated", c01)

        def m01():
            r1, r2 = os.path.join(td, "rxA"), os.path.join(td, "rxB")
            os.makedirs(r1)
            os.makedirs(r2)
            for root, base in ((r1, 10.0), (r2, 50.0)):
                with open(os.path.join(root, "s_2026-06-20.csv"), "w") as f:
                    f.write("time,NAA\n" + "".join("2026-06-20 %02d:%02d:00,%g\n" % (j // 60, j % 60, base + j % 7)
                                                    for j in range(0, 1440, 5)))
            L = Library()
            L.scan(r1)
            n0 = list(L.channel_names())
            L2 = L.copy_for_adding()
            L2.add_folder(r2)
            names = L2.channel_names()
            rx = sorted(r["name"] for r in L2.receivers())
            dd = _dt.date(2026, 6, 20)
            vals = [float(np.nanmean(L2.day(dd, k)[1])) for k in range(len(names))]
            sep = len(names) == 2 and abs(vals[0] - vals[1]) > 30
            ok_old = L.channel_names() == n0 == ["NAA"]          # the loaded library is not changed by adding
            base_ok = all(L2.station_base(n) == "NAA" for n in names) and \
                sorted(L2.station_receiver(n) for n in names) == rx
            return sep and ok_old and base_ok, "stations %s from receivers %s kept apart (means %s); first " \
                "library unchanged: %s" % (names, rx, ["%.0f" % v for v in vals], ok_old)
        check("M01 two receivers loaded at once stay apart, station by station", m01)

        def d01():
            step = 60.0
            n = 1440
            tb = day_start(_dt.date(2026, 6, 21)) + (np.arange(n) + 0.5) * step
            rng = np.random.default_rng(3)
            v = 50 + rng.normal(0, 0.5, n)
            v[600:640] = 0.2                               # square dropout 10:00-10:40
            v[900:960] = 50 + np.concatenate([np.linspace(0, -15, 10), np.linspace(-15, 0, 50)])   # a SID-like dip
            dr = find_dropouts(tb, v, step)
            ok_drop = len(dr) == 1 and abs(dr[0][0] - tb[600]) <= 90 and abs(dr[0][1] - tb[639]) <= 90
            ok_sid = not any(a <= tb[905] <= b for a, b in dr)

            class DD:
                pass
            dd = DD()
            dd.dropouts, dd.tx_off, dd.steps = dr, [], []
            dd.events = [SIDEvent(start=tb[598], peak=tb[602], end=tb[650], notes=[]),
                         SIDEvent(start=tb[900], peak=tb[910], end=tb[960], notes=[])]
            flag_artefacts(dd, step)
            ok_flag = bool(dd.events[0].artefact) and not dd.events[1].artefact
            return ok_drop and ok_sid and ok_flag, "dropout found %s; SID-like dip left alone: %s; candidate at the " \
                "dropout marked Doubtful: %s, the real one not: %s" % (
                    [(fmt_hm(a), fmt_hm(b)) for a, b in dr], ok_sid, bool(dd.events[0].artefact),
                    not dd.events[1].artefact)
        check("D01 square dropouts found; SIDs next to them marked Doubtful", d01)

        def d02():
            # a change that is still returning, or never does, must not hide a flare after it (V2.3)
            n = 1440
            h = (np.arange(n) + 0.5) / 60.0
            t0 = day_start(_dt.date(2026, 2, 4))
            noise = np.random.default_rng(5).normal(0, 0.0012, n)
            # a SID: a fall over 18 minutes, then a slow return
            sid = lambda at, size: -size * np.where(h < at, 0, np.where(h < at + 0.3, (h - at) / 0.3,
                                                                        np.exp(-(h - at - 0.3) / 0.9)))

            def found(v):
                class DD:
                    pass
                dd = DD()
                dd.date, dd.tb, dd.resid, dd.units = _dt.date(2026, 2, 4), t0 + h * 3600, v + noise, "V"
                dd.daylight = dd.dlit = np.ones(n)
                dd.terminators, dd.qdc, dd.qdc_rows = [], None, None
                return [(e.start - t0) / 3600 for e in detect_sids(dd, dict(DEFAULT_SETTINGS), None)
                        if e.sign < 0 and e.score >= 45]
            near = lambda f, at: any(abs(x - at) < 0.1 for x in f)
            # as on 4 February 2026 (recorder clock put right): a bump, a level that then stays low, the flare
            bump = 0.055 * np.clip(np.minimum((h - 7.5) / 0.15, (8.0 - h) / 0.15), 0, 1) - 0.03 * np.clip(h - 8.3, 0, 1)
            a = found(bump + sid(12.13, 0.10))
            b = found(sid(10.0, 0.10) + sid(11.5, 0.12))         # two flares, the second while the first returns
            c = found(sid(12.13, 0.10))                          # one flare: one SID, as before
            return near(a, 12.13) and near(b, 10.0) and near(b, 11.5) and len(c) == 1 and near(c, 12.13), \
                "flare after a false change that never returned found: %s; two flares 90 minutes apart both found: " \
                "%s; one flare gives one SID: %s" % (near(a, 12.13), near(b, 10.0) and near(b, 11.5), len(c) == 1)
        check("D02 a flare is found behind an earlier change that has not returned", d02)

        def i01():
            to = "someone@example.org"
            data = {"type": "problem", "ratings": {"overall": 7, "ease": None, "reliability": 3},
                    "text": "x" * 5000, "name": "A", "email": "", "details": feedback_details(), "log": ""}
            full = feedback_report(data)
            url, cut = feedback_mailto(to, data, full)
            ok_fb = url.startswith("mailto:someone@example.org?subject=") and len(url) <= MAILTO_MAX and cut and \
                "not rated" in full and "7 / 10" in full
            bad_addr = _valid_address("a@b.c?cc=x@y.z") == "" and _valid_address("me@example.org") == "me@example.org"
            p = os.path.join(td, "out.csv")
            with open(p, "w") as f:
                f.write("a\n")
            q = provenance(p, [p], {"rx_lat": 52})
            with open(q) as f:
                pr = json.load(f)
            ok_prov = pr["version"] == VERSION and pr["inputs"][0]["sha256"] == sha256_file(p)
            return ok_fb and bad_addr and ok_prov, "long feedback cut to %d characters for the email program: %s; " \
                "unsafe address refused: %s; provenance file with SHA-256: %s" % (len(url), cut, bad_addr, ok_prov)
        check("I01 feedback form text, email link and provenance files", i01)

        def f15():
            worst = 0.0
            for n in (100, 101):
                y = np.random.default_rng(1).normal(size=n)
                f, p = fft_spectrum(y, 1.0, "Hann", 1)[:2]
                w = np.hanning(n)
                ref = np.abs(np.fft.rfft((y - y.mean()) * w)) ** 2 / np.sum(w ** 2)
                ref[1:] *= 2
                if n % 2 == 0:
                    ref[-1] /= 2
                ref = ref[-len(p):]
                worst = max(worst, float(np.max(np.abs(p / ref - 1))))
            return worst < 1e-9, "largest difference from the reference spectrum %.1e (odd and even lengths)" % worst
        check("F15 FFT power correct for odd lengths", f15)

        def f17():
            L = Library()
            L.scan(td)

            def stop(p):
                raise Cancelled()
            L.on_read = stop
            L.fcache.clear()
            try:
                L.day(d)
            except Cancelled:
                return True, "Cancel stopped the reading and nothing was kept"
            return False, "Cancel was ignored"
        check("F17 Cancel really stops a job", f17)

        def f18():
            # the real loader, reading a damaged settings file from a temporary folder
            p = os.path.join(td, "settings.json")
            with open(p, "w") as f:
                json.dump({"bin_s": "60", "qdc_days": "7.5", "tx_index": "bad", "adc_max": -1,
                           "det_threshold": "inf"}, f)
            af = globals()["app_folder"]
            globals()["app_folder"] = lambda: td
            try:
                s = load_settings()
            finally:
                globals()["app_folder"] = af
            ok = (s["bin_s"] == 60.0 and isinstance(s["qdc_days"], int) and s["qdc_days"] == DEFAULT_SETTINGS["qdc_days"]
                  and s["tx_index"] == DEFAULT_SETTINGS["tx_index"] and s["adc_max"] == DEFAULT_SETTINGS["adc_max"]
                  and s["det_threshold"] == DEFAULT_SETTINGS["det_threshold"])
            return ok, "bin_s '60' -> %r, qdc_days '7.5' -> %r, tx_index 'bad' -> %r, adc_max -1 -> %r, " \
                "threshold inf -> %r" % (s["bin_s"], s["qdc_days"], s["tx_index"], s["adc_max"], s["det_threshold"])
        check("F18 impossible settings in the settings file are refused", f18)

        def n01():
            p = os.path.join(td, "raw.csv")
            with open(p, "w") as f:
                f.write("# UTC_StartTime = 2026-06-15 00:00:00\n# LogInterval = 5\n# Stations = NAA,DHO38\n"
                        "1,\n2,3\n4,5\n")
            r = read_any(p)
            ok = list(r.names) == ["NAA", "DHO38"] and r.v[0, 0] == 1 and np.isnan(r.v[0, 1]) and \
                to_date(r.t[0]) == _dt.date(2026, 6, 15) and abs(r.t[1] - r.t[0] - 5) < 1e-6
            return ok, "names %s, first rows %s, first time %s" % (list(r.names), r.v[:2].tolist(), fmt_dt(r.t[0]))
        check("N01 raw SuperSID with a blank in the first row", n01)

        def q02():
            p = os.path.join(td, "quoted.csv")
            with open(p, "w") as f:
                f.write('time,"A, east",B\n2026-06-15 00:00:00,1,2\n2026-06-15 00:00:10,3,4\n')
            r = read_any(p)
            p2 = os.path.join(td, "tabs.tsv")
            with open(p2, "w") as f:
                f.write("time\tA\tB\tC\n2026-06-15 00:00:00\t1\t2\t\n2026-06-15 00:00:10\t4\t5\t\n")
            r2 = read_any(p2)
            ok = list(r.names) == ["A, east", "B"] and r.v.shape[1] == 2 and r2.v.shape[1] == 3 and \
                list(r2.names) == ["A", "B", "C"] and np.isnan(r2.v[0, 2])
            return ok, "quoted header %s with %d columns; tab file %s with %d columns" % (
                list(r.names), r.v.shape[1], list(r2.names), r2.v.shape[1])
        check("F02 quoted CSV headings and empty last TSV cells", q02)

        def f05():
            sub = os.path.join(td, "mixed")
            os.makedirs(sub)
            t = day_start(d) + np.arange(3) * 60.0
            write_spd(os.path.join(sub, "UT260615.spd"), t, np.array([1.0, 1.1, 1.2]))
            with open(os.path.join(sub, "x_2026-06-15.csv"), "w") as f:
                f.write("time,CH 1\n2026-06-15 01:00:00,80\n2026-06-15 01:01:00,90\n")
            L = Library()
            L.scan(sub)
            series = {}
            for k, nm in enumerate(L.all_names):
                L.channel = k
                series[nm] = [float(x) for x in L.day(d)[1]]
            ok = len(series) == 2 and all(len(v) in (2, 3) for v in series.values())
            return ok, "; ".join("%s: %s" % kv for kv in series.items())
        check("F01/F05 the same station name from two receivers stays separate", f05)

        def f04b():
            SPD_BST["on"] = True
            sub = os.path.join(td, "bst2")
            os.makedirs(sub)
            t = day_start(_dt.date(2026, 6, 16)) + np.array([3590.0, 3595.0])     # 00:59:50 and 00:59:55 BST
            write_spd(os.path.join(sub, "UT260616.spd"), t, np.ones(2))
            L = Library()
            L.scan(sub)
            ds = L.dates()
            SPD_BST["on"] = saved_bst
            return d in ds, "days listed: %s" % ", ".join(str(x) for x in ds)
        check("F04 a short summer-time spill-over day is listed", f04b)

        def f06b():
            a = tx_for_channel("GQD 22.1")
            b = tx_for_channel("NAA 23.4 kHz")
            c = tx_for_channel("GQD")
            ok = a is not None and abs(a[1] - 22.1) < 0.01 and b is None and c is None
            return ok, "'GQD 22.1' -> %s; 'NAA 23.4 kHz' -> %s (contradiction: asks); 'GQD' -> %s (ambiguous: asks)" % (
                a[:2] if a else None, b[:2] if b else None, c[:2] if c else None)
        check("F06 bare frequencies, contradictions and ambiguity", f06b)

        def f16():
            t = np.concatenate([np.arange(0, 10, 1.0), np.arange(1000, 1010, 1.0)])
            grid, y, step, gaps = prepare_series(t, np.sin(t), 1.0, "none")
            fake = int(np.sum(y[15:995] != 0))
            return fake == 0, "%d of 980 points inside a 16-minute gap were invented (should be 0; gaps up to " \
                "10 minutes are still joined)" % fake
        check("F16 long gaps are not filled in for spectra", f16)
    finally:
        SPD_BST["on"] = saved_bst
        shutil.rmtree(td, ignore_errors=True)
    return out


def self_test_text(r=None):
    r = self_test() if r is None else r
    lines = ["## Self-test (%s %s)" % (PROGRAM, VERSION), ""]
    for name, ok, det in r:
        lines.append("%s  %s\n      %s" % ("PASS" if ok else "FAIL", name, det))
    lines.append("")
    lines.append("%d of %d checks passed." % (sum(1 for x in r if x[1]), len(r)))
    return "\n".join(lines)

# ---------------------------------------------------------------------------
# Screenshots of strip charts (e.g. the LRO 134 cm loop antenna with a sound card): the traces are
# read back from the picture, colour by colour, and turned into time-stamped data.
# ---------------------------------------------------------------------------
SHOT_EXT = (".jpg", ".jpeg", ".png", ".bmp", ".gif")

DEFAULT_SHOT = {
    "pattern": r"plot(\d{2})(\d{2})(\d{2})-(\d{2})(\d{2})",   # plotDDMMYY-HHMM = time of the right-hand edge
    "order": "DMYHN",
    "x0": 67, "x1": 622, "y_top": 13, "y_bottom": 272,        # plot area in pixels (auto-detected when possible)
    "v_top": 100.0, "v_bottom": 0.0,                           # values at the top and bottom of the plot area
    "sec_per_px": 10.0,                                        # 60 pixels between grid lines = 10 minutes
    "time_offset_h": 0.0,                                      # add to the file-name time to get UT
    "colour_tol": 45,
    "auto_area": False,                                        # find the frame in every picture (off: use x0..y_bottom)
    # plot areas of the picture sizes the LRO 134 cm loop antenna software is known to save ("width x height": x0, x1,
    # y_top, y_bottom); a picture of any other size has its plot frame found from its grid lines
    "layouts": {"710x351": [67, 622, 13, 272], "999x569": [67, 911, 13, 490], "999x592": [67, 911, 13, 488],
                "1432x931": [67, 1344, 13, 852], "1895x504": [57, 1816, 13, 425], "1895x644": [57, 1816, 13, 565]},
    "cache": True,                                             # keep what was read from each picture on disk
    "colours": [["18k3", [[255, 255, 0]]], ["19k6", [[0, 128, 0], [0, 80, 40]]], ["20k27", [[0, 255, 255]]],
                ["20k9", [[128, 0, 0], [55, 15, 15]]], ["23k4", [[255, 0, 255], [125, 80, 125]]],
                ["22k12", [[0, 0, 128], [12, 14, 60]]], ["15k99", [[255, 128, 64]]], ["bright green", [[0, 255, 0]]]],
}


def shot_settings(settings=None):
    s = dict(DEFAULT_SHOT)
    if settings and isinstance(settings.get("shot"), dict):
        s.update(settings["shot"])
    return s


_SHOT_CFG = {"cfg": dict(DEFAULT_SHOT)}


def set_shot_config(settings):
    _SHOT_CFG["cfg"] = shot_settings(settings)
    _SHOT_CFG["cfg"]["bst"] = bool(settings.get("shot_bst", False))
    SPD_BST["on"] = bool(settings.get("spd_bst", False))


def is_shot(path):
    return path.lower().endswith(SHOT_EXT)


def shot_end_time(path, cfg=None):
    """UNIX time (UT) of the right-hand edge of a screenshot, from its file name. The groups of the
    pattern are read in the order given by cfg['order']: D day, M month, Y year, H hour, N minute."""
    cfg = cfg or _SHOT_CFG["cfg"]
    m = re.search(cfg["pattern"], os.path.basename(path))
    if not m:
        return None
    vals = dict(zip(cfg["order"], [int(x) for x in m.groups()]))
    y = vals.get("Y", 2000)
    y = y + 2000 if y < 100 else y
    try:
        t = calendar.timegm((y, vals["M"], vals["D"], vals.get("H", 0), vals.get("N", 0), 0))
    except (KeyError, ValueError):
        return None
    t = t - float(cfg.get("time_offset_h", 0)) * 3600
    if cfg.get("bst"):
        t -= 3600.0 * float(bst_mask([t])[0])
    return t


def load_image(path):
    """RGB array of a picture (Pillow, which matplotlib needs anyway)."""
    try:
        from PIL import Image
        return np.asarray(Image.open(path).convert("RGB")).astype(np.int16)
    except ImportError:
        import matplotlib.image as mpimg
        a = mpimg.imread(path)
        if a.dtype != np.uint8:
            a = (a * 255).astype(np.uint8)
        return a[:, :, :3].astype(np.int16)


_SIZE_CACHE = {}
_BAD_SIZES = set()


def image_size(path):
    """(width, height) of a picture from its header (fast)."""
    k = path
    if k in _SIZE_CACHE:
        return _SIZE_CACHE[k]
    try:
        from PIL import Image
        with Image.open(path) as im:
            sz = im.size
    except Exception:
        sz = None
    _SIZE_CACHE[k] = sz
    return sz


def frame_from_grid(a):
    """Plot frame of a strip chart of unknown size from its light grid lines: the left and right frame
    lines, and the top (100) and bottom (0) grid lines. None if it cannot be found."""
    light = a.min(axis=2) > 215
    h, w = light.shape
    cols = np.where(light.sum(axis=0) > 0.6 * h)[0]
    rows = [r for r in np.where(light.sum(axis=1) > 0.3 * w)[0] if r > 2]
    if len(cols) < 2 or len(rows) < 3:
        return None
    x0, x1 = int(cols[0]) + 1, int(cols[-1])
    yb = int(rows[-1])
    sp = np.median(np.diff(rows))
    yt = int(rows[0])
    if sp > 0 and (yb - yt) / sp < 9.5 and yb - 10 * sp > 2:     # top grid line hidden by a trace
        yt = int(round(yb - 10 * sp))
    if x1 - x0 < 0.4 * w or yb - yt < 0.4 * h:
        return None
    return x0, x1, yt, yb


def shot_layout(path, cfg=None, a=None):
    """Plot area (x0, x1, y_top, y_bottom) for this picture: by its size from the known layouts, the
    settings if the size matches them, otherwise found from the grid lines."""
    cfg = cfg or _SHOT_CFG["cfg"]
    sz = image_size(path) if a is None else (a.shape[1], a.shape[0])
    lay = cfg.get("layouts") or {}
    if sz is not None:
        key = "%dx%d" % sz
        if key in lay:
            return tuple(int(v) for v in lay[key])
        if cfg["x1"] <= sz[0] and cfg["y_bottom"] < sz[1] and sz[0] - cfg["x1"] < 140 and \
                sz[1] - cfg["y_bottom"] < 140:
            return cfg["x0"], cfg["x1"], cfg["y_top"], cfg["y_bottom"]
        if key in _BAD_SIZES:
            return None
        if a is None:
            a = load_image(path)
        f = frame_from_grid(a)
        if f is not None and f[0] < 0.2 * sz[0] and f[1] > 0.8 * sz[0]:
            lay[key] = list(f)
            cfg["layouts"] = lay
            return f
        _BAD_SIZES.add(key)
        return None                       # a picture whose chart could not be found
    return cfg["x0"], cfg["x1"], cfg["y_top"], cfg["y_bottom"]


def _shot_cache_file(path, cfg):
    import hashlib
    try:
        st = os.stat(path)
    except OSError:
        return None
    key = json.dumps([os.path.abspath(path), st.st_size, int(st.st_mtime), cfg.get("colours"), cfg.get("layouts"),
                      cfg.get("x0"), cfg.get("x1"), cfg.get("y_top"), cfg.get("y_bottom"), cfg.get("colour_tol"),
                      cfg.get("v_top"), cfg.get("v_bottom"), cfg.get("auto_area"), 3], sort_keys=True, default=str)
    h = hashlib.sha1(key.encode("utf-8")).hexdigest()[:20]
    d = os.path.join(os.path.expanduser("~"), ".vlf_analyser", "shot_cache", h[:2])
    return os.path.join(d, h + ".npz")


def detect_plot_area(a, cfg):
    """Find the plot frame (long white vertical and horizontal lines) - falls back to the settings."""
    white = a.min(axis=2) > 225
    h, w = white.shape
    cols = np.where(white.sum(axis=0) > 0.6 * h * 0.7)[0]
    rows = np.where(white.sum(axis=1) > 0.4 * w)[0]
    x0, x1, yt, yb = cfg["x0"], cfg["x1"], cfg["y_top"], cfg["y_bottom"]
    if len(cols) >= 2 and cols[-1] - cols[0] > 0.5 * w:
        x0, x1 = int(cols[0]) + 1, int(cols[-1])
    rr = [r for r in rows if r > 2]
    if len(rr) >= 2 and rr[-1] - rr[0] > 0.5 * h:
        yt, yb = int(rr[0]), int(rr[-1])
    return x0, x1, yt, yb


def longest_run(mask):
    """Length of the longest run of True in a 1-D boolean array."""
    m = np.concatenate([[0], np.asarray(mask, int), [0]])
    d = np.diff(m)
    st, en = np.where(d == 1)[0], np.where(d == -1)[0]
    return int((en - st).max()) if len(st) else 0


def read_screenshot(path, cfg=None):
    """Read every coloured trace of a strip-chart screenshot into a Recording (one channel per colour)."""
    cfg = cfg or _SHOT_CFG["cfg"]
    t_end = shot_end_time(path, cfg)
    if t_end is None:
        raise ValueError("the time could not be read from the file name (Tools > Screenshot settings)")
    cf = _shot_cache_file(path, cfg) if cfg.get("cache", True) else None
    if cf and os.path.exists(cf):
        try:
            z = np.load(cf, allow_pickle=False)
            meta = {"format": "screenshot", "t_end": t_end, "cached": True,
                    "plot_area": tuple(int(x) for x in z["area"])}
            tz = z["t"] + (t_end - float(z["t_end"]))       # the clock settings may have changed
            return Recording(tz, z["v"], [str(x) for x in z["names"]], meta, path)
        except Exception:
            pass
    a = load_image(path)
    lay = detect_plot_area(a, cfg) if cfg.get("auto_area") else shot_layout(path, cfg, a)
    if lay is None:
        raise ValueError("the chart could not be found in this %dx%d picture (Tools > Screenshot settings)" % (
            a.shape[1], a.shape[0]))
    x0, x1, yt, yb = lay
    if a.shape[0] <= yb or a.shape[1] < x1:
        raise ValueError("picture smaller than the plot area in Screenshot settings")
    sub = a[yt:yb + 1, x0:x1].astype(float)
    tol = float(cfg.get("colour_tol", 70))
    # background = most common colour of the plot area
    q = (sub.reshape(-1, 3) // 8).astype(int)
    keys, cnt = np.unique(q[:, 0] * 1024 + q[:, 1] * 32 + q[:, 2], return_counts=True)
    k = keys[np.argmax(cnt)]
    bg = np.array([k // 1024, (k // 32) % 32, k % 32], float) * 8 + 4
    P = sub - bg
    # each pixel = background + alpha x (trace colour - background); thin lines are faded by JPEG
    best_r = np.full(P.shape[:2], np.inf)
    best_k = np.full(P.shape[:2], -1)
    best_a = np.zeros(P.shape[:2])
    refs = []
    for kk, (name, rgbs) in enumerate(cfg["colours"]):
        if rgbs and not isinstance(rgbs[0], (list, tuple)):
            rgbs = [rgbs]                 # one colour given as [r, g, b]
        for rgb in rgbs:
            refs.append((kk, rgb))
    for kk, rgb in refs:
        D = np.array(rgb, float) - bg
        dd = float(np.dot(D, D))
        if dd < 1:
            continue
        al = (P @ D) / dd
        res = np.sqrt(((P - al[:, :, None] * D) ** 2).sum(axis=2))
        ok = (al >= 0.15) & (al <= 1.5) & (res < tol) & (res < best_r)
        best_r[ok] = res[ok]
        best_k[ok] = kk
        best_a[ok] = np.clip(al[ok], 0, 1)
    names = []
    chans = []
    h, w = best_k.shape
    rows = np.arange(h)
    cols = np.arange(w)
    for kk, (name, rgbs) in enumerate(cfg["colours"]):
        W = np.where(best_k == kk, best_a, 0.0)
        r0 = np.argmax(W, axis=0)
        peak = W[r0, cols]
        num = np.zeros(w)
        den = np.zeros(w)
        for dr in range(-2, 3):
            rr = np.clip(r0 + dr, 0, h - 1)
            ww = W[rr, cols]
            num += ww * rr
            den += ww
        with np.errstate(invalid="ignore", divide="ignore"):
            yrow = np.where(peak >= 0.25, num / np.maximum(den, 1e-9), np.nan)
        frac = 1.0 - yrow / max(1, (yb - yt))
        names.append(name)
        chans.append(cfg["v_bottom"] + frac * (cfg["v_top"] - cfg["v_bottom"]))
    V = np.column_stack(chans)
    for k in range(V.shape[1]):          # a few stray pixels are not a trace; a short real trace is kept
        fin = np.isfinite(V[:, k])
        if fin.mean() < 0.15 and longest_run(fin) < max(30, int(0.02 * V.shape[0])):
            V[:, k] = np.nan
    n = V.shape[0]
    t = t_end - (x1 - (x0 + np.arange(n))) * float(cfg["sec_per_px"])
    meta = {"format": "screenshot", "plot_area": (x0, x1, yt, yb), "t_end": t_end,
            "coverage": [float(np.isfinite(V[:, k]).mean()) for k in range(V.shape[1])]}
    if cf:
        try:
            os.makedirs(os.path.dirname(cf), exist_ok=True)
            tmp = cf + ".tmp.npz"
            np.savez_compressed(tmp, t=t, v=V.astype(np.float32), names=np.array(names), t_end=t_end,
                                area=np.array([x0, x1, yt, yb]))
            os.replace(tmp, cf)
        except Exception:
            pass
    return Recording(t, V, names, meta, path)


def shot_span(path, cfg=None):
    cfg = cfg or _SHOT_CFG["cfg"]
    te = shot_end_time(path, cfg)
    if te is None:
        return None
    lay = shot_layout(path, cfg)
    if lay is None:
        return None
    return te - (lay[1] - lay[0]) * float(cfg["sec_per_px"]), te


def check_time_scale(paths, cfg=None):
    """Line up consecutive screenshots to measure seconds per pixel; returns (sec_per_px, agreement, n)."""
    cfg = cfg or _SHOT_CFG["cfg"]
    items = sorted((shot_end_time(p, cfg), p) for p in paths if shot_end_time(p, cfg) is not None)
    res = []
    for (ta, pa), (tb, pb) in zip(items, items[1:]):
        dt = tb - ta
        if not 600 <= dt <= 4 * 3600:
            continue
        A = read_screenshot(pa, cfg)
        B = read_screenshot(pb, cfg)
        ks = [k for k in range(A.v.shape[1]) if np.isfinite(A.v[:, k]).mean() > 0.5 and
              np.isfinite(B.v[:, k]).mean() > 0.5 and np.nanstd(A.v[:, k]) > 0.3]
        best = None
        n = A.v.shape[0]
        for s in range(10, n - 40):
            errs = []
            for k in ks:
                x, y = A.v[s:, k], B.v[:n - s, k]
                g = np.isfinite(x) & np.isfinite(y)
                if g.sum() >= 30:
                    errs.append(float(np.mean(np.abs(x[g] - y[g]))))
            if len(errs) >= max(1, len(ks) // 2):
                e = float(np.mean(errs))
                if best is None or e < best[0]:
                    best = (e, s, dt)
        if best:
            res.append((best[2] / best[1], best[0]))
        if len(res) >= 6:
            break
    if not res:
        return None
    sp = float(np.median([r[0] for r in res]))
    return sp, float(np.median([r[1] for r in res])), len(res)


def day_mosaic(paths, d, cfg=None):
    """One picture of the whole UT day made from the hourly screenshots: for each screenshot the part
    not covered by the next one, placed at its time. Returns an RGB array (rows x 24 h) and px per hour."""
    cfg = cfg or _SHOT_CFG["cfg"]
    spp = float(cfg["sec_per_px"])
    pxh = int(round(3600 / spp))
    t0 = day_start(d)
    W = 24 * pxh
    out = None
    items = sorted((shot_end_time(p, cfg), p) for p in paths if shot_end_time(p, cfg) is not None)
    for te, p in items:
        a = load_image(p)
        lay = shot_layout(p, cfg, a)
        if lay is None:
            continue
        x0, x1, yt, yb = lay
        if a.shape[0] <= yb or a.shape[1] < x1:
            continue
        if out is None:
            out = np.full((yb - yt + 1, W, 3), 235, np.uint8)
        strip = a[yt:yb + 1, x0:x1]
        if strip.shape[0] != out.shape[0]:      # a picture of another size: scale it to the same height
            ri = np.round(np.linspace(0, strip.shape[0] - 1, out.shape[0])).astype(int)
            strip = strip[ri]
        n = strip.shape[1]
        for k in range(n):
            tt = te - (n - k) * spp
            col = int(round((tt - t0) / spp))
            if 0 <= col < W:
                out[:, col] = strip[:, k]     # later screenshots overwrite the overlap
    return out, pxh


# ---------------------------------------------------------------------------
# Accuracy of reading screenshots: charts with known traces are drawn into a real (or made-up) picture,
# saved as JPEG like the receiver software does, read back and compared with what was drawn.
# ---------------------------------------------------------------------------
def _blank_chart(w, h, lay):
    """A made-up strip-chart picture like the LRO software's: grey background, white dashed grid."""
    x0, x1, yt, yb = lay
    a = np.full((h, w, 3), (190, 196, 189), np.uint8)
    for k in range(11):
        y = int(round(yb - k * (yb - yt) / 10.0))
        a[y, x0:x1:2] = 255
    for x in range(x0, x1 + 1, 60):
        a[yt:yb + 1:2, x] = 255
    a[yt:yb + 1, x0 - 1] = 255
    a[yt:yb + 1, x1] = 255
    return a


def _clean_template(a, lay):
    """Remove the traces from a real screenshot's plot area, keeping background and grid."""
    x0, x1, yt, yb = lay
    sub = a[yt:yb + 1, x0:x1].astype(int)
    q = (sub.reshape(-1, 3) // 8)
    keys, cnt = np.unique(q[:, 0] * 1024 + q[:, 1] * 32 + q[:, 2], return_counts=True)
    k = keys[np.argmax(cnt)]
    bg = np.array([k // 1024, (k // 32) % 32, k % 32]) * 8 + 4
    far = np.sqrt(((sub - bg) ** 2).sum(axis=2)) > 30
    white = sub.min(axis=2) > 215
    sub[far & ~white] = bg
    out = a.copy()
    out[yt:yb + 1, x0:x1] = np.clip(sub, 0, 255).astype(np.uint8)
    return out


def synth_shot(base, lay, cfg, seed=0, n_traces=None):
    """Draw known traces into the plot area of picture base (RGB uint8). Returns (picture, truth) where
    truth[name] is the value (v_bottom..v_top) drawn in each pixel column, NaN where the trace is hidden
    under a later-drawn trace."""
    from PIL import Image, ImageDraw
    x0, x1, yt, yb = lay
    rng = np.random.default_rng(seed)
    cols = cfg["colours"]
    names = [c[0] for c in cols][:n_traces or len(cols)]
    w = x1 - x0
    im = Image.fromarray(base.copy())
    dr = ImageDraw.Draw(im)
    truth = {}
    owner = np.full((yb - yt + 1, w), -1)
    vt, vb = float(cfg["v_top"]), float(cfg["v_bottom"])
    for k, name in enumerate(names):
        rgb = cols[k][1][0] if isinstance(cols[k][1][0], (list, tuple)) else cols[k][1]
        lvl = 8 + 84 * (k + 0.5) / len(names)                       # each trace in its own band, some overlap
        walk = np.cumsum(rng.normal(0, 0.35, w))
        walk = walk - np.linspace(walk[0], walk[-1], w)
        y = lvl + 4 * np.sin(np.arange(w) / (25 + 9 * k)) + walk
        for s in rng.integers(20, w - 70, 2):                        # SID-like rises and returns
            y[s:s + 25] += np.linspace(0, rng.uniform(4, 12), 25)
            y[s + 25:s + 60] += np.linspace(rng.uniform(4, 12), 0, 35)
        y = np.clip(y, 2, 98)
        rows = yb - (y / 100.0) * (yb - yt)
        pts = [(x0 + i, float(rows[i])) for i in range(w)]
        dr.line(pts, fill=tuple(int(c) for c in rgb), width=1)
        rr = np.clip(np.round(rows - yt).astype(int), 0, yb - yt)
        owner[rr, np.arange(w)] = k
        truth[name] = vb + y / 100.0 * (vt - vb)
    for k, name in enumerate(names):                               # hidden where a later trace overdrew it
        rows = np.round((1 - (truth[name] - vb) / (vt - vb)) * (yb - yt)).astype(int)
        hid = owner[np.clip(rows, 0, yb - yt), np.arange(w)] != k
        truth[name] = np.where(hid, np.nan, truth[name])
    return np.asarray(im), truth


def shot_accuracy(template=None, cfg=None, size=None, quality=85, trials=3, n_traces=None):
    """Measure how well traces are read back from a screenshot. template: a real screenshot whose
    background and grid are used (its own traces are removed), or None for a made-up chart of `size`
    (one of the known layouts). Returns a dict with, for every colour, the error in % of full scale
    (median and 95th percentile), the share of columns read, and the time offset found (pixels)."""
    import tempfile
    from PIL import Image
    cfg = dict(cfg or _SHOT_CFG["cfg"])
    cfg["cache"] = False
    if template is not None:
        a = load_image(template).astype(np.uint8)
        lay = shot_layout(template, cfg, a)
        if lay is None:
            raise ValueError("the chart could not be found in this picture")
        base = _clean_template(a, lay)
    else:
        size = size or "710x351"
        lay = tuple(cfg["layouts"][size])
        w, h = (int(v) for v in size.split("x"))
        base = _blank_chart(w, h, lay)
    span = float(cfg["v_top"]) - float(cfg["v_bottom"])
    per = {}
    td = tempfile.mkdtemp(prefix="vlf_shotacc_")
    try:
        for tr in range(trials):
            img, truth = synth_shot(base, lay, cfg, seed=tr, n_traces=n_traces)
            p = os.path.join(td, "plot150626-1200.jpg")
            Image.fromarray(img).save(p, quality=quality)
            _SIZE_CACHE.pop(p, None)
            r = read_screenshot(p, cfg)
            for k, name in enumerate(r.names):
                if name not in truth:
                    continue
                got = r.v[:, k]
                tru = truth[name]
                n = min(len(got), len(tru))
                got, tru = got[:n], tru[:n]
                ok = np.isfinite(tru)
                err = np.abs(got - tru)[ok & np.isfinite(got)] / span * 100
                # time: shift (pixels) that best lines the read trace up with the drawn one
                best = (np.inf, 0)
                for sft in range(-3, 4):
                    a1 = got[max(0, sft):n + min(0, sft)]
                    b1 = tru[max(0, -sft):n - max(0, sft)]
                    g = np.isfinite(a1) & np.isfinite(b1)
                    if g.sum() > 20:
                        e = float(np.mean(np.abs(a1[g] - b1[g])))
                        if e < best[0]:
                            best = (e, sft)
                d = per.setdefault(name, {"err": [], "cover": [], "shift": []})
                d["err"].extend(err.tolist())
                d["cover"].append(float((np.isfinite(got) & ok).sum()) / max(1, ok.sum()))
                d["shift"].append(best[1])
    finally:
        import shutil
        shutil.rmtree(td, ignore_errors=True)
    out = {"layout": lay, "size": "%dx%d" % (base.shape[1], base.shape[0]), "quality": quality,
           "template": os.path.basename(template) if template else "made-up chart", "colours": {}}
    for name, d in per.items():
        e = np.array(d["err"])
        out["colours"][name] = {
            "median_err_pct": float(np.median(e)) if len(e) else np.nan,
            "p95_err_pct": float(np.percentile(e, 95)) if len(e) else np.nan,
            "cover": float(np.mean(d["cover"])), "shift_px": float(np.median(d["shift"]))}
    allerr = np.concatenate([np.array(d["err"]) for d in per.values()]) if per else np.zeros(0)
    out["median_err_pct"] = float(np.median(allerr)) if len(allerr) else np.nan
    out["p95_err_pct"] = float(np.percentile(allerr, 95)) if len(allerr) else np.nan
    out["cover"] = float(np.mean([d["cover"] for d in out["colours"].values()])) if per else 0.0
    out["sec_per_px"] = float(cfg["sec_per_px"])
    return out


def shot_accuracy_text(res):
    lines = ["Screenshot reading accuracy (%s, %s, JPEG quality %d)" % (res["template"], res["size"], res["quality"]),
             "", "Known traces were drawn into the chart, saved as JPEG, read back and compared.",
             "Error is in % of full scale (100 % = the whole height of the chart).", "",
             "%-14s %10s %10s %9s %10s" % ("Colour", "median", "95 %", "read", "time")]
    for name, c in res["colours"].items():
        lines.append("%-14s %9.2f%% %9.2f%% %8.0f%% %+7.0f px" % (name, c["median_err_pct"], c["p95_err_pct"],
                                                                 100 * c["cover"], c["shift_px"]))
    lines += ["", "All colours: median error %.2f %% of full scale, 95 %% of points within %.2f %%; %.0f %% of the "
              "visible trace columns read." % (res["median_err_pct"], res["p95_err_pct"], 100 * res["cover"]),
              "One pixel column = %.0f s. A time shift of 0 px means times are right to within one column."
              % res["sec_per_px"],
              "Where traces cross, the one drawn last hides the others: those columns are missing, not wrong."]
    return "\n".join(lines)

# ---------------------------------------------------------------------------
# Office files written directly (no extra packages): Word and PowerPoint.
# Adapted from Tweako Pico (c) 2026 Andrew Thornett, GNU AGPL-3.0.
# ---------------------------------------------------------------------------
def _x(s):
    return (str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;"))


def render_docx(doc, fn):
    """Write a Word .docx file directly (no extra packages needed).
    Calibri 11 pt body, 10 pt captions, 0.75 in margins, A4."""
    import zipfile
    W = 'xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"'
    body = []
    media = []

    def run(text, b=False, i=False, sz=None, hl=False, sup=False):
        rp = ""
        if b:
            rp += "<w:b/>"
        if i:
            rp += "<w:i/>"
        if sz:
            rp += '<w:sz w:val="%d"/><w:szCs w:val="%d"/>' % (sz, sz)
        if hl:
            rp += '<w:highlight w:val="yellow"/>'
        if sup:
            rp += '<w:vertAlign w:val="superscript"/>'
        parts = str(text).split("\n")
        out = []
        for k, ptxt in enumerate(parts):
            if k:
                out.append("<w:r><w:br/></w:r>")
            out.append('<w:r>%s<w:t xml:space="preserve">%s</w:t></w:r>' % ("<w:rPr>%s</w:rPr>" % rp if rp else "",
                                                                        _x(ptxt)))
        return "".join(out)

    def para(runs, style=None, jc=None, after=None, before=None, ind=None, keep=False):
        pp = ""
        if style:
            pp += '<w:pStyle w:val="%s"/>' % style
        if keep:
            pp += "<w:keepNext/>"
        if after is not None or before is not None:
            pp += '<w:spacing%s%s/>' % (' w:before="%d"' % before if before is not None else "",
                                       ' w:after="%d"' % after if after is not None else "")
        if ind:
            pp += '<w:ind w:left="%d" w:hanging="%d"/>' % ind
        if jc:
            pp += '<w:jc w:val="%s"/>' % jc
        return "<w:p>%s%s</w:p>" % ("<w:pPr>%s</w:pPr>" % pp if pp else "", runs)

    textw = 11906 - 2 * 1080
    for it in doc:
        k = it[0]
        if k == "title":
            body.append(para(run(it[1], b=True, sz=32), jc="center", after=120))
        elif k == "sub":
            body.append(para(run(it[1]), jc="center", after=80))
        elif k == "authors":
            names, affils, corr = it[1], it[2], it[3]
            rs = []
            for n, (nm, nums) in enumerate(names):
                if n:
                    rs.append(run(", " if n < len(names) - 1 else " and "))
                rs.append(run(nm, sz=24))
                if nums and len(affils) > 1:
                    rs.append(run(",".join(str(x) for x in nums), sup=True))
            body.append(para("".join(rs), jc="center", after=60))
            for n, a in enumerate(affils, 1):
                body.append(para((run(str(n), sup=True) if len(affils) > 1 else "") + run(a, i=True, sz=20),
                                 jc="center", after=0))
            if corr:
                body.append(para(run(corr, sz=20), jc="center", before=60, after=120))
        elif k == "h1":
            body.append(para(run(it[1]), style="Heading1"))
        elif k == "h2":
            body.append(para(run(it[1]), style="Heading2"))
        elif k == "p":
            body.append(para(run(it[1]), jc="both", after=120))
        elif k == "note":
            body.append(para(run(it[1], hl=True), after=120))
        elif k == "bullets":
            for b in it[1]:
                body.append(para(run("•\t" + b), ind=(560, 280), after=60))
        elif k == "refs":
            for n, r in enumerate(it[1], 1):
                body.append(para(run("[%d]\t%s" % (n, r)), ind=(480, 480), after=60))
        elif k == "table":
            cap, hdr, rows = it[1], it[2], it[3]
            body.append(para(run(cap, b=True, sz=20), jc="center", before=120, after=60, keep=True))
            ncol = len(hdr)
            first = int(textw * 0.30) if ncol > 2 else textw // 2
            other = (textw - first) // max(ncol - 1, 1)
            widths = [first] + [other] * (ncol - 1)
            brd = "".join('<w:%s w:val="single" w:sz="4" w:space="0" w:color="000000"/>' % s
                          for s in ("top", "left", "bottom", "right", "insideH", "insideV"))
            t = ['<w:tbl><w:tblPr><w:jc w:val="center"/><w:tblW w:w="%d" w:type="dxa"/><w:tblBorders>%s'
                 '</w:tblBorders><w:tblCellMar><w:left w:w="80" w:type="dxa"/><w:right w:w="80" w:type="dxa"/>'
                 '</w:tblCellMar></w:tblPr><w:tblGrid>%s</w:tblGrid>'
                 % (sum(widths), brd, "".join('<w:gridCol w:w="%d"/>' % w for w in widths))]
            for ri, row in enumerate([hdr] + rows):
                t.append("<w:tr>%s" % ("<w:trPr><w:tblHeader/></w:trPr>" if ri == 0 else ""))
                for j, cell in enumerate(row):
                    shade = '<w:shd w:val="clear" w:color="auto" w:fill="E7E6E6"/>' if ri == 0 else ""
                    t.append('<w:tc><w:tcPr><w:tcW w:w="%d" w:type="dxa"/>%s</w:tcPr>%s</w:tc>'
                             % (widths[j], shade, para(run(cell, b=(ri == 0), sz=18),
                                                       jc="left" if j == 0 else "right", after=0)))
                t.append("</w:tr>")
            t.append("</w:tbl>")
            body.append("".join(t))
            body.append(para("", after=60))
        elif k == "fig":
            png, (wpx, hpx), cap = it[1], it[2], it[3]
            n = len(media) + 1
            media.append(png)
            cx = int(textw * 0.95 * 635)            # twips -> EMU
            cy = int(cx * hpx / float(wpx))
            rid = "rIdImg%d" % n
            drawing = (
                '<w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0">'
                '<wp:extent cx="%d" cy="%d"/><wp:docPr id="%d" name="Figure %d"/>'
                '<wp:cNvGraphicFramePr><a:graphicFrameLocks noChangeAspect="1"/></wp:cNvGraphicFramePr>'
                '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
                '<pic:pic><pic:nvPicPr><pic:cNvPr id="%d" name="image%d.png"/><pic:cNvPicPr/></pic:nvPicPr>'
                '<pic:blipFill><a:blip r:embed="%s"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
                '<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="%d" cy="%d"/></a:xfrm>'
                '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr></pic:pic></a:graphicData>'
                '</a:graphic></wp:inline></w:drawing></w:r>' % (cx, cy, n, n, n, n, rid, cx, cy))
            body.append(para(drawing, jc="center", keep=True, after=60))
            body.append(para(run(cap, sz=20), jc="center", after=200))
    sect = ('<w:sectPr><w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1080" w:right="1080" '
            'w:bottom="1080" w:left="1080" w:header="708" w:footer="708" w:gutter="0"/></w:sectPr>')
    document = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
                '<w:document %s xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
                'xmlns:wp="http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing" '
                'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
                'xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture">'
                '<w:body>%s%s</w:body></w:document>' % (W, "".join(body), sect))
    styles = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:styles %s>'
              '<w:docDefaults><w:rPrDefault><w:rPr><w:rFonts w:ascii="Calibri" w:hAnsi="Calibri" w:cs="Calibri" '
              'w:eastAsia="Calibri"/><w:sz w:val="22"/><w:szCs w:val="22"/><w:lang w:val="en-GB"/></w:rPr>'
              '</w:rPrDefault><w:pPrDefault><w:pPr><w:spacing w:after="120" w:line="259" w:lineRule="auto"/>'
              '</w:pPr></w:pPrDefault></w:docDefaults>'
              '<w:style w:type="paragraph" w:default="1" w:styleId="Normal"><w:name w:val="Normal"/><w:qFormat/></w:style>'
              '<w:style w:type="paragraph" w:styleId="Heading1"><w:name w:val="heading 1"/><w:basedOn w:val="Normal"/>'
              '<w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="240" w:after="120"/>'
              '<w:outlineLvl w:val="0"/></w:pPr><w:rPr><w:b/><w:sz w:val="26"/><w:szCs w:val="26"/></w:rPr></w:style>'
              '<w:style w:type="paragraph" w:styleId="Heading2"><w:name w:val="heading 2"/><w:basedOn w:val="Normal"/>'
              '<w:next w:val="Normal"/><w:qFormat/><w:pPr><w:keepNext/><w:spacing w:before="180" w:after="80"/>'
              '<w:outlineLvl w:val="1"/></w:pPr><w:rPr><w:b/><w:i/><w:sz w:val="22"/></w:rPr></w:style>'
              '</w:styles>' % W)
    ctypes_ = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
               '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'
               '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
               '<Default Extension="xml" ContentType="application/xml"/>'
               '<Default Extension="png" ContentType="image/png"/>'
               '<Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-'
               'officedocument.wordprocessingml.document.main+xml"/>'
               '<Override PartName="/word/styles.xml" ContentType="application/vnd.openxmlformats-'
               'officedocument.wordprocessingml.styles+xml"/>'
               '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.'
               'core-properties+xml"/></Types>')
    rels = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/'
            'officeDocument" Target="word/document.xml"/>'
            '<Relationship Id="rId2" Type="http://schemas.openxmlformats.org/package/2006/relationships/metadata/'
            'core-properties" Target="docProps/core.xml"/></Relationships>')
    drels = ['<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
             '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
             '<Relationship Id="rIdStyles" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
             'relationships/styles" Target="styles.xml"/>']
    for n in range(1, len(media) + 1):
        drels.append('<Relationship Id="rIdImg%d" Type="http://schemas.openxmlformats.org/officeDocument/2006/'
                     'relationships/image" Target="media/image%d.png"/>' % (n, n))
    drels.append("</Relationships>")
    title = next((it[1] for it in doc if it[0] == "title"), "Report")
    author = next((", ".join(n for n, _ in it[1]) for it in doc if it[0] == "authors"), AUTHOR)
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    core = ('<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
            'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
            'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><dc:title>%s</dc:title>'
            '<dc:creator>%s</dc:creator><dcterms:created xsi:type="dcterms:W3CDTF">%s</dcterms:created>'
            '</cp:coreProperties>' % (_x(title), _x(author), now))
    with zipfile.ZipFile(fn, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("[Content_Types].xml", ctypes_)
        z.writestr("_rels/.rels", rels)
        z.writestr("word/document.xml", document)
        z.writestr("word/styles.xml", styles)
        z.writestr("word/_rels/document.xml.rels", "".join(drels))
        z.writestr("docProps/core.xml", core)
        for n, png in enumerate(media, 1):
            z.writestr("word/media/image%d.png" % n, png)
    return True


# ===========================================================================
# REPORT AND PAPER BUILDERS
# ===========================================================================


SLIDE_W_IN, SLIDE_H_IN = 13.333, 7.5          # 16:9
EMU = 914400
SLIDE_NAVY, SLIDE_TEAL, SLIDE_GREY = "1F3A5F", "C0392B", "6B7285"


def _short(s, n=60):
    s = str(s)
    return s if len(s) <= n else s[:n - 1] + "…"


# ---- V2.2 presentation presets ----------------------------------------------
# A preset says which slides to make and in what order, the wording of the title slide and footers, the colours,
# fixed conclusions and acknowledgements, extra slides of your own, and the formats to save. Presets are built in,
# saved by the user (kept in the settings file), exported / imported as .tppreset files (JSON), or made from an
# existing PowerPoint (.pptx / .ppsx) or Impress (.odp) presentation.


def _slide_boxes(sl):
    """Positions of the parts of a slide, in inches: dict name -> (x, y, w, h)."""
    W, H = SLIDE_W_IN, SLIDE_H_IN
    b = {"title": (0.5, 0.18, W - 1.0, 0.9)}
    lay = sl.get("layout")
    if lay == "split":
        b["bullets"] = (0.5, 1.45, 4.9, H - 2.1)
        b["img"] = (5.55, 1.4, W - 5.55 - 0.35, H - 2.05)
    elif lay == "wide":
        b["img"] = (0.4, 1.3, W - 0.8, 3.95)
        b["bullets"] = (0.6, 5.3, W - 1.2, H - 5.3 - 0.45)
    elif lay == "picture":
        b["img"] = (0.5, 1.4, W - 1.0, H - 2.0)
    elif lay == "table":
        nb = 0.75 if sl.get("bullets") else 0.0
        b["table"] = (0.45, 1.4, W - 0.9, H - 1.4 - 0.55 - nb)
        b["bullets"] = (0.5, H - 0.5 - nb - 0.05, W - 1.0, nb)
    else:
        b["bullets"] = (0.7, 1.5, W - 1.4, H - 2.1)
    return b


def _img_fit(box, size):
    """Fit an image of pixel size into a box keeping its shape; returns (x, y, w, h)."""
    x, y, w, h = box
    iw, ih = size
    s = min(w / iw, h / ih)
    return x + (w - iw * s) / 2, y + (h - ih * s) / 2, iw * s, ih * s


def _bullet_size(sl):
    """Font size (pt) for the bullets so that they fit their box."""
    box = _slide_boxes(sl).get("bullets")
    items = sl.get("bullets") or []
    if not box or not items:
        return 18
    for pt in (24, 22, 20, 18, 16, 14, 13, 12, 11):
        cpl = max(10, int(box[2] * 72 / (pt * 0.52)))      # characters per line
        lines = sum(1 + len(str(t if isinstance(t, str) else t[0])) // cpl for t in items)
        if lines * pt * 1.45 / 72 <= box[3] or pt == 11:
            return pt
    return 11


def _btext(t):
    return (t, 0) if isinstance(t, str) else (t[0], t[1])


# ---- PowerPoint ------------------------------------------------------------


def _e(v):
    return int(round(v * EMU))


def render_pptx(pres, fn, show=False):
    """Write a PowerPoint file (16:9) directly, with editable text, tables, pictures and speaker notes."""
    import zipfile
    NS = ('xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" '
          'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships" '
          'xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main"')
    RT = "http://schemas.openxmlformats.org/officeDocument/2006/relationships/"
    hdr = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
    slides = pres["slides"]
    N = len(slides)

    def rels(items):
        return hdr + ('<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">' +
                      "".join('<Relationship Id="%s" Type="%s%s" Target="%s"/>' % (i, RT, t, g) for i, t, g in items) +
                      "</Relationships>")

    def xfrm(x, y, w, h, tag="a:xfrm"):
        return '<%s><a:off x="%d" y="%d"/><a:ext cx="%d" cy="%d"/></%s>' % (tag, _e(x), _e(y), _e(w), _e(h), tag)

    def run(t, sz, bold=False, col=None, ital=False):
        return ('<a:r><a:rPr lang="en-GB" sz="%d"%s%s dirty="0">%s<a:latin typeface="Calibri"/></a:rPr>'
                '<a:t>%s</a:t></a:r>' % (sz * 100, ' b="1"' if bold else "", ' i="1"' if ital else "",
                                         '<a:solidFill><a:srgbClr val="%s"/></a:solidFill>' % col if col else "",
                                         _x(t)))

    def para(t, sz, bold=False, col=None, algn=None, bullet=False, lvl=0, ital=False, after=6):
        pp = ""
        if bullet:
            pp = ('<a:pPr marL="%d" lvl="%d" indent="-285750"><a:spcBef><a:spcPts val="0"/></a:spcBef>'
                  '<a:spcAft><a:spcPts val="%d"/></a:spcAft><a:buClr><a:srgbClr val="%s"/></a:buClr>'
                  '<a:buFont typeface="Arial"/><a:buChar char="%s"/></a:pPr>' % (
                      342900 + lvl * 400000, lvl, after * 100, SLIDE_TEAL, "•" if lvl == 0 else "–"))
        elif algn:
            pp = '<a:pPr algn="%s"><a:buNone/></a:pPr>' % algn
        else:
            pp = '<a:pPr><a:buNone/></a:pPr>'
        return "<a:p>%s%s</a:p>" % (pp, run(t, sz, bold, col, ital))

    def textbox(sid, name, box, paras, anchor="t", ph=None, fill=None):
        nv = '<p:nvPr><p:ph type="%s"/></p:nvPr>' % ph if ph else "<p:nvPr/>"
        return ('<p:sp><p:nvSpPr><p:cNvPr id="%d" name="%s"/><p:cNvSpPr%s/>%s</p:nvSpPr><p:spPr>%s'
                '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom>%s</p:spPr><p:txBody><a:bodyPr wrap="square" '
                'lIns="91440" tIns="45720" rIns="91440" bIns="45720" anchor="%s"><a:normAutofit/></a:bodyPr>'
                '<a:lstStyle/>%s</p:txBody></p:sp>' % (
                    sid, name, "" if ph else ' txBox="1"', nv, xfrm(*box),
                    '<a:solidFill><a:srgbClr val="%s"/></a:solidFill>' % fill if fill else "<a:noFill/>",
                    anchor, "".join(paras) or "<a:p><a:endParaRPr lang=\"en-GB\"/></a:p>"))

    def rect(sid, name, box, col):
        return ('<p:sp><p:nvSpPr><p:cNvPr id="%d" name="%s"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr>%s'
                '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:solidFill><a:srgbClr val="%s"/></a:solidFill>'
                '<a:ln><a:noFill/></a:ln></p:spPr><p:txBody><a:bodyPr/><a:lstStyle/><a:p><a:endParaRPr '
                'lang="en-GB"/></a:p></p:txBody></p:sp>' % (sid, name, xfrm(*box), col))

    def tree(inner):
        return ('<p:cSld><p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr>'
                '<p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/>'
                '<a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>%s</p:spTree></p:cSld>' % inner)

    def table(sid, box, header, rows):
        x, y, w, h = box
        ncol = len(header)
        lens = [max([len(str(header[c]))] + [len(str(r[c])) for r in rows]) for c in range(ncol)]
        tot = float(sum(min(max(L, 8), 48) for L in lens))
        cw = [_e(w * min(max(L, 8), 48) / tot) for L in lens]
        rh = min(0.5, h / (len(rows) + 1))
        sz = 14 if rh >= 0.42 else 12

        def cell(t, head, band):
            fill = SLIDE_NAVY if head else ("EEF1F6" if band else "FFFFFF")
            return ('<a:tc><a:txBody><a:bodyPr/><a:lstStyle/><a:p>%s</a:p></a:txBody><a:tcPr marL="68580" '
                    'marR="68580" marT="34290" marB="34290" anchor="ctr"><a:solidFill><a:srgbClr val="%s"/>'
                    '</a:solidFill></a:tcPr></a:tc>' % (run(t, sz, head, "FFFFFF" if head else "222222"), fill))
        trs = ['<a:tr h="%d">%s</a:tr>' % (_e(rh), "".join(cell(t, True, False) for t in header))]
        for k, r in enumerate(rows):
            trs.append('<a:tr h="%d">%s</a:tr>' % (_e(rh), "".join(cell(t, False, k % 2) for t in r)))
        return ('<p:graphicFrame><p:nvGraphicFramePr><p:cNvPr id="%d" name="Table"/><p:cNvGraphicFramePr>'
                '<a:graphicFrameLocks noGrp="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>%s'
                '<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/table"><a:tbl>'
                '<a:tblPr firstRow="1" bandRow="1"/><a:tblGrid>%s</a:tblGrid>%s</a:tbl></a:graphicData></a:graphic>'
                '</p:graphicFrame>' % (sid, xfrm(x, y, sum(cw) / EMU, rh * (len(rows) + 1), "p:xfrm"),
                                       "".join('<a:gridCol w="%d"/>' % c for c in cw), "".join(trs)))

    files = {}
    ct = ['<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>',
          '<Default Extension="xml" ContentType="application/xml"/>',
          '<Default Extension="png" ContentType="image/png"/>',
          '<Override PartName="/ppt/presentation.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'presentationml.%s.main+xml"/>' % ("slideshow" if show else "presentation"),
          '<Override PartName="/ppt/slideMasters/slideMaster1.xml" ContentType="application/vnd.openxmlformats-'
          'officedocument.presentationml.slideMaster+xml"/>',
          '<Override PartName="/ppt/slideLayouts/slideLayout1.xml" ContentType="application/vnd.openxmlformats-'
          'officedocument.presentationml.slideLayout+xml"/>',
          '<Override PartName="/ppt/notesMasters/notesMaster1.xml" ContentType="application/vnd.openxmlformats-'
          'officedocument.presentationml.notesMaster+xml"/>',
          '<Override PartName="/ppt/theme/theme1.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'theme+xml"/>',
          '<Override PartName="/ppt/theme/theme2.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'theme+xml"/>',
          '<Override PartName="/ppt/presProps.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'presentationml.presProps+xml"/>',
          '<Override PartName="/ppt/viewProps.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'presentationml.viewProps+xml"/>',
          '<Override PartName="/ppt/tableStyles.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'presentationml.tableStyles+xml"/>',
          '<Override PartName="/docProps/core.xml" ContentType="application/vnd.openxmlformats-package.core-'
          'properties+xml"/>',
          '<Override PartName="/docProps/app.xml" ContentType="application/vnd.openxmlformats-officedocument.'
          'extended-properties+xml"/>']
    theme = (hdr + '<a:theme xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" name="VLF">'
             '<a:themeElements><a:clrScheme name="VLF"><a:dk1><a:srgbClr val="000000"/></a:dk1><a:lt1>'
             '<a:srgbClr val="FFFFFF"/></a:lt1><a:dk2><a:srgbClr val="%s"/></a:dk2><a:lt2><a:srgbClr val="EEF1F6"/>'
             '</a:lt2><a:accent1><a:srgbClr val="%s"/></a:accent1><a:accent2><a:srgbClr val="C0504D"/></a:accent2>'
             '<a:accent3><a:srgbClr val="9BBB59"/></a:accent3><a:accent4><a:srgbClr val="8064A2"/></a:accent4>'
             '<a:accent5><a:srgbClr val="4BACC6"/></a:accent5><a:accent6><a:srgbClr val="F79646"/></a:accent6>'
             '<a:hlink><a:srgbClr val="0563C1"/></a:hlink><a:folHlink><a:srgbClr val="954F72"/></a:folHlink>'
             '</a:clrScheme><a:fontScheme name="VLF"><a:majorFont><a:latin typeface="Calibri"/><a:ea typeface=""/>'
             '<a:cs typeface=""/></a:majorFont><a:minorFont><a:latin typeface="Calibri"/><a:ea typeface=""/>'
             '<a:cs typeface=""/></a:minorFont></a:fontScheme><a:fmtScheme name="VLF"><a:fillStyleLst>'
             '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/>'
             '</a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:fillStyleLst><a:lnStyleLst>'
             '<a:ln w="9525"><a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="25400">'
             '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill></a:ln><a:ln w="38100"><a:solidFill>'
             '<a:schemeClr val="phClr"/></a:solidFill></a:ln></a:lnStyleLst><a:effectStyleLst><a:effectStyle>'
             '<a:effectLst/></a:effectStyle><a:effectStyle><a:effectLst/></a:effectStyle><a:effectStyle>'
             '<a:effectLst/></a:effectStyle></a:effectStyleLst><a:bgFillStyleLst><a:solidFill><a:schemeClr '
             'val="phClr"/></a:solidFill><a:solidFill><a:schemeClr val="phClr"/></a:solidFill><a:solidFill>'
             '<a:schemeClr val="phClr"/></a:solidFill></a:bgFillStyleLst></a:fmtScheme></a:themeElements>'
             '<a:objectDefaults/><a:extraClrSchemeLst/></a:theme>' % (SLIDE_NAVY, SLIDE_TEAL))
    files["ppt/theme/theme1.xml"] = theme
    files["ppt/theme/theme2.xml"] = theme
    clrmap = ('bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" '
              'accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"')
    W, H = SLIDE_W_IN, SLIDE_H_IN
    master_tree = (rect(2, "Title band", (0, 0, W, 1.2), SLIDE_NAVY) + rect(3, "Accent", (0, 1.2, W, 0.06), SLIDE_TEAL) +
                   textbox(4, "Title Placeholder", (0.5, 0.18, W - 1.0, 0.9),
                           [para("Title", 30, True, "FFFFFF")], "ctr", ph="title"))
    files["ppt/slideMasters/slideMaster1.xml"] = (
        hdr + '<p:sldMaster %s><p:cSld><p:bg><p:bgPr><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill>'
        '<a:effectLst/></p:bgPr></p:bg>%s<p:clrMap %s/><p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/>'
        '</p:sldLayoutIdLst><p:txStyles><p:titleStyle><a:lvl1pPr><a:defRPr sz="3000" b="1"><a:solidFill><a:srgbClr '
        'val="FFFFFF"/></a:solidFill><a:latin typeface="Calibri"/></a:defRPr></a:lvl1pPr></p:titleStyle><p:bodyStyle>'
        '<a:lvl1pPr><a:defRPr sz="2000"/></a:lvl1pPr></p:bodyStyle><p:otherStyle><a:lvl1pPr><a:defRPr sz="1800"/>'
        '</a:lvl1pPr></p:otherStyle></p:txStyles></p:sldMaster>' % (
            NS, tree(master_tree)[len("<p:cSld>"):], clrmap))
    files["ppt/slideMasters/_rels/slideMaster1.xml.rels"] = rels([
        ("rId1", "slideLayout", "../slideLayouts/slideLayout1.xml"), ("rId2", "theme", "../theme/theme1.xml")])
    files["ppt/slideLayouts/slideLayout1.xml"] = (
        hdr + '<p:sldLayout %s preserve="1" type="titleOnly"><p:cSld name="Title Only"><p:spTree><p:nvGrpSpPr>'
        '<p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr/>%s</p:spTree></p:cSld>'
        '<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sldLayout>' % (
            NS, textbox(2, "Title 1", (0.5, 0.18, W - 1.0, 0.9), [], "ctr", ph="title")))
    files["ppt/slideLayouts/_rels/slideLayout1.xml.rels"] = rels([
        ("rId1", "slideMaster", "../slideMasters/slideMaster1.xml")])
    nm_tree = (textbox(2, "Slide Image", (1.0, 0.75, 5.5, 3.1), [], ph="sldImg") +
               '<p:sp><p:nvSpPr><p:cNvPr id="3" name="Notes"/><p:cNvSpPr/><p:nvPr><p:ph type="body" idx="1"/>'
               '</p:nvPr></p:nvSpPr><p:spPr>%s<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr><p:txBody>'
               '<a:bodyPr/><a:lstStyle/><a:p><a:endParaRPr lang="en-GB"/></a:p></p:txBody></p:sp>' %
               xfrm(0.75, 4.2, 6.0, 5.0))
    files["ppt/notesMasters/notesMaster1.xml"] = (
        hdr + '<p:notesMaster %s>%s<p:clrMap %s/></p:notesMaster>' % (NS, tree(nm_tree), clrmap))
    files["ppt/notesMasters/_rels/notesMaster1.xml.rels"] = rels([("rId1", "theme", "../theme/theme2.xml")])
    pres_rels = [("rId1", "slideMaster", "slideMasters/slideMaster1.xml"),
                 ("rId2", "notesMaster", "notesMasters/notesMaster1.xml"),
                 ("rId3", "presProps", "presProps.xml"), ("rId4", "viewProps", "viewProps.xml"),
                 ("rId5", "theme", "theme/theme1.xml"), ("rId6", "tableStyles", "tableStyles.xml")]
    sld_ids = []
    img_n = 0
    for k, sl in enumerate(slides, 1):
        ct.append('<Override PartName="/ppt/slides/slide%d.xml" ContentType="application/vnd.openxmlformats-'
                  'officedocument.presentationml.slide+xml"/>' % k)
        ct.append('<Override PartName="/ppt/notesSlides/notesSlide%d.xml" ContentType="application/vnd.'
                  'openxmlformats-officedocument.presentationml.notesSlide+xml"/>' % k)
        srels = [("rId1", "slideLayout", "../slideLayouts/slideLayout1.xml"),
                 ("rId2", "notesSlide", "../notesSlides/notesSlide%d.xml" % k)]
        sid = 2
        inner = []
        bx = _slide_boxes(sl)
        if sl["layout"] == "title":
            inner.append(rect(sid, "Background", (0, 0, W, H), SLIDE_NAVY)); sid += 1
            inner.append(rect(sid, "Accent", (0.8, 3.55, 3.0, 0.07), SLIDE_TEAL)); sid += 1
            inner.append(textbox(sid, "Title", (0.8, 1.2, W - 1.6, 2.3), [para(sl["title"], 40, True, "FFFFFF")],
                                 "b", ph="title")); sid += 1
            sub = [para(sl["subtitle"], 22, False, "D9DEE8")] if sl.get("subtitle") else []
            sub += [para(t, 20, False, "FFFFFF") for t in sl.get("bullets", [])]
            inner.append(textbox(sid, "Subtitle", (0.8, 3.8, W - 1.6, 2.2), sub)); sid += 1
            inner.append(textbox(sid, "Footer", (0.8, H - 0.7, W - 1.6, 0.4),
                                 [para(pres.get("credit", "Made with %s %s" % (PROGRAM, VERSION)), 12, False, "9AA3B5")]))
            sid += 1
        else:
            inner.append(textbox(sid, "Title", bx["title"], [para(sl["title"], 30, True, "FFFFFF")], "ctr",
                                 ph="title")); sid += 1
            if sl.get("img"):
                img_n += 1
                name = "image%d.png" % img_n
                files["ppt/media/" + name] = sl["img"][0]
                srels.append(("rId3", "image", "../media/" + name))
                x, y, w, h = _img_fit(bx["img"], sl["img"][1])
                inner.append('<p:pic><p:nvPicPr><p:cNvPr id="%d" name="Chart"/><p:cNvPicPr><a:picLocks '
                             'noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr><p:blipFill><a:blip r:embed='
                             '"rId3"/><a:stretch><a:fillRect/></a:stretch></p:blipFill><p:spPr>%s<a:prstGeom '
                             'prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>' % (sid, xfrm(x, y, w, h)))
                sid += 1
            if sl.get("table"):
                inner.append(table(sid, bx["table"], *sl["table"])); sid += 1
            if sl.get("bullets"):
                pt = _bullet_size(sl)
                inner.append(textbox(sid, "Text", bx["bullets"], [
                    para(_btext(t)[0], pt - 2 * _btext(t)[1], bullet=True, lvl=_btext(t)[1], col="222222",
                         after=int(pt * 0.5)) for t in sl["bullets"]])); sid += 1
            inner.append(textbox(sid, "Slide number", (W - 1.6, H - 0.45, 1.3, 0.35),
                                 [para("%d / %d" % (k, N), 11, False, SLIDE_GREY, "r")])); sid += 1
            inner.append(textbox(sid, "Footer", (0.5, H - 0.45, W - 2.5, 0.35),
                                 [para(_short(pres.get("footer") or pres["title"], 90), 11, False, SLIDE_GREY)])); sid += 1
        files["ppt/slides/slide%d.xml" % k] = (
            hdr + '<p:sld %s%s>%s<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:sld>' % (
                NS, ' showMasterSp="0"' if sl["layout"] == "title" else "", tree("".join(inner))))
        files["ppt/slides/_rels/slide%d.xml.rels" % k] = rels(srels)
        notes_p = [para(t, 12) for t in (sl.get("notes") or "").split("\n")] or []
        nt = (textbox(2, "Slide Image", (1.0, 0.75, 5.5, 3.1), [], ph="sldImg") +
              '<p:sp><p:nvSpPr><p:cNvPr id="3" name="Notes"/><p:cNvSpPr/><p:nvPr><p:ph type="body" idx="1"/>'
              '</p:nvPr></p:nvSpPr><p:spPr/><p:txBody><a:bodyPr/><a:lstStyle/>%s</p:txBody></p:sp>' % (
                  "".join(notes_p) or '<a:p><a:endParaRPr lang="en-GB"/></a:p>'))
        files["ppt/notesSlides/notesSlide%d.xml" % k] = (
            hdr + '<p:notes %s>%s<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr></p:notes>' % (NS, tree(nt)))
        files["ppt/notesSlides/_rels/notesSlide%d.xml.rels" % k] = rels([
            ("rId1", "notesMaster", "../notesMasters/notesMaster1.xml"), ("rId2", "slide", "../slides/slide%d.xml" % k)])
        pres_rels.append(("rId%d" % (100 + k), "slide", "slides/slide%d.xml" % k))
        sld_ids.append('<p:sldId id="%d" r:id="rId%d"/>' % (255 + k, 100 + k))
    files["ppt/presentation.xml"] = (
        hdr + '<p:presentation %s saveSubsetFonts="1"><p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/>'
        '</p:sldMasterIdLst><p:notesMasterIdLst><p:notesMasterId r:id="rId2"/></p:notesMasterIdLst><p:sldIdLst>%s'
        '</p:sldIdLst><p:sldSz cx="%d" cy="%d"/><p:notesSz cx="6858000" cy="9144000"/></p:presentation>' % (
            NS, "".join(sld_ids), _e(W), _e(H)))
    files["ppt/_rels/presentation.xml.rels"] = rels(pres_rels)
    files["ppt/presProps.xml"] = hdr + '<p:presentationPr %s/>' % NS
    files["ppt/viewProps.xml"] = (hdr + '<p:viewPr %s><p:normalViewPr><p:restoredLeft sz="15620"/><p:restoredTop '
                                  'sz="94660"/></p:normalViewPr><p:gridSpacing cx="76200" cy="76200"/></p:viewPr>' % NS)
    files["ppt/tableStyles.xml"] = (hdr + '<a:tblStyleLst xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/'
                                    'main" def="{5C22544A-7EE6-4342-B048-85BDC9FD1C3A}"/>')
    now = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    files["docProps/core.xml"] = (
        hdr + '<cp:coreProperties xmlns:cp="http://schemas.openxmlformats.org/package/2006/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/" xmlns:dcterms="http://purl.org/dc/terms/" '
        'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance"><dc:title>%s</dc:title><dc:creator>%s</dc:creator>'
        '<dcterms:created xsi:type="dcterms:W3CDTF">%s</dcterms:created><dcterms:modified xsi:type="dcterms:W3CDTF">'
        '%s</dcterms:modified></cp:coreProperties>' % (_x(pres["title"]), _x(", ".join(pres["authors"])), now, now))
    files["docProps/app.xml"] = (
        hdr + '<Properties xmlns="http://schemas.openxmlformats.org/officeDocument/2006/extended-properties">'
        '<Application>%s %s</Application><Slides>%d</Slides><Notes>%d</Notes></Properties>' % (
            PROGRAM, VERSION, N, N))
    files["[Content_Types].xml"] = (hdr + '<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-'
                                    'types">' + "".join(ct) + "</Types>")
    files["_rels/.rels"] = rels([("rId1", "officeDocument", "ppt/presentation.xml"),
                                 ("rId2", "../package/2006/relationships/metadata/core-properties", "docProps/core.xml"),
                                 ("rId3", "extended-properties", "docProps/app.xml")])
    files["_rels/.rels"] = files["_rels/.rels"].replace(
        RT + "../package/2006/relationships/metadata/core-properties",
        "http://schemas.openxmlformats.org/package/2006/relationships/metadata/core-properties")
    order = ["[Content_Types].xml", "_rels/.rels"] + sorted(k for k in files if k not in ("[Content_Types].xml",
                                                                                          "_rels/.rels"))
    with zipfile.ZipFile(fn, "w", zipfile.ZIP_DEFLATED) as z:
        for k in order:
            v = files[k]
            z.writestr(k, v if isinstance(v, bytes) else v.encode("utf-8"))


# ---- OpenDocument Impress (LibreOffice, Apache OpenOffice) ---------------------

# ===========================================================================
# GUI (tkinter + matplotlib)
# ===========================================================================
# headless self-test: runs before any window library is loaded, so it works without a display, and sets
# the exit code (0 = all passed) for automatic checking (audit N03)
if __name__ == "__main__" and "--selftest" in sys.argv:
    _st = self_test()
    print(self_test_text(_st))
    raise SystemExit(0 if all(x[1] for x in _st) else 1)

import threading
import queue
import traceback
import webbrowser
import tkinter as tk
from tkinter import ttk, filedialog, messagebox, simpledialog

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.ticker import FuncFormatter, MaxNLocator
import matplotlib.dates as mdates

COL = {"raw": "#b8bec8", "sig": "#1f4e9c", "qdc": "#2e8b57", "res": "#7a3e9d", "xray": "#c0392b",
       "xray_s": "#e59866", "day": "#fff3cd", "txoff": "#999999", "likely": "#1a9850", "possible": "#f39c12",
       "unlikely": "#bdc3c7", "confirmed": "#c0392b", "term": "#8e44ad", "bg": "#f4f6f9"}


def verdict_colour(ev):
    v = ev.verdict
    if v.startswith("SID - confirmed") or v.startswith("SID - GOES"):
        return COL["confirmed"]
    if v.startswith("Likely"):
        return COL["likely"]
    if v.startswith("Possible"):
        return COL["possible"]
    return COL["unlikely"]


def hm_formatter(x, pos=None):
    h = int(np.floor(x))
    m = int(round((x - h) * 60))
    if m == 60:
        h, m = h + 1, 0
    return "%02d:%02d" % (h % 24 if h != 24 else 24, m)


def program_home():
    for p in (os.environ.get("VLF_ANALYSER_HOME", ""), os.path.dirname(os.path.abspath(sys.argv[0])),
              os.path.dirname(os.path.abspath(__file__))):
        if p and os.path.isdir(p):
            yield p
            yield os.path.dirname(p)


def open_path(p):
    try:
        if sys.platform.startswith("win"):
            os.startfile(p)
        elif sys.platform == "darwin":
            os.system('open "%s"' % p)
        else:
            os.system('xdg-open "%s" >/dev/null 2>&1 &' % p)
    except Exception as e:
        messagebox.showerror(PROGRAM, "Could not open %s\n\n%s" % (p, e))


def open_manual(kind="pdf", parent=None):
    names = ["VLF_Analyser_%s_Manual.%s" % (VERSION, kind)]
    for h in program_home():
        for n in names:
            for p in (os.path.join(h, n), os.path.join(h, "..", n)):
                if os.path.exists(p):
                    open_path(os.path.abspath(p))
                    return
        try:
            for f in os.listdir(h):
                if f.lower().startswith("vlf_analyser") and f.lower().endswith("manual." + kind):
                    open_path(os.path.join(h, f))
                    return
        except OSError:
            pass
    messagebox.showinfo(PROGRAM, "The user manual (%s) was not found next to the program.\n\nIt is in the "
                        "download ZIP: VLF_Analyser_%s_Manual.%s" % (kind.upper(), VERSION, kind), parent=parent)


class ScrolledText(ttk.Frame):
    def __init__(self, master, height=10, **kw):
        ttk.Frame.__init__(self, master)
        self.text = tk.Text(self, height=height, wrap="word", font=("Segoe UI", 9), relief="flat",
                            background="white", **kw)
        sb = ttk.Scrollbar(self, command=self.text.yview)
        self.text.configure(yscrollcommand=sb.set)
        self.text.pack(side="left", fill="both", expand=True)
        sb.pack(side="right", fill="y")
        self.text.tag_configure("h", font=("Segoe UI", 10, "bold"))
        self.text.tag_configure("b", font=("Segoe UI", 9, "bold"))
        self.text.tag_configure("grey", foreground="#666")

    def set(self, parts):
        """parts: list of (text, tag) or strings."""
        self.text.configure(state="normal")
        self.text.delete("1.0", "end")
        for p in parts:
            if isinstance(p, tuple):
                self.text.insert("end", p[0], p[1])
            else:
                self.text.insert("end", p)
        self.text.configure(state="disabled")

    def get(self):
        return self.text.get("1.0", "end")


def make_table(master, cols, widths=None, height=8):
    fr = ttk.Frame(master)
    tv = ttk.Treeview(fr, columns=cols, show="headings", height=height)
    for i, c in enumerate(cols):
        tv.heading(c, text=c, command=lambda c=c: sort_tree(tv, c, False))
        tv.column(c, width=(widths[i] if widths else 90), anchor="w", stretch=True)
    sy = ttk.Scrollbar(fr, orient="vertical", command=tv.yview)
    sx = ttk.Scrollbar(fr, orient="horizontal", command=tv.xview)
    tv.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
    tv.grid(row=0, column=0, sticky="nsew")
    sy.grid(row=0, column=1, sticky="ns")
    sx.grid(row=1, column=0, sticky="ew")
    fr.rowconfigure(0, weight=1)
    fr.columnconfigure(0, weight=1)
    return fr, tv


def sort_tree(tv, col, rev):
    rows = [(tv.set(k, col), k) for k in tv.get_children("")]

    def key(x):
        try:
            return (0, float(re.sub(r"[^\d.+-eE]", "", x[0]) or "nan"))
        except ValueError:
            return (1, x[0])
    rows.sort(key=key, reverse=rev)
    for i, (_, k) in enumerate(rows):
        tv.move(k, "", i)
    tv.heading(col, command=lambda: sort_tree(tv, col, not rev))


def save_rows_csv(parent, title, header, rows, default):
    p = filedialog.asksaveasfilename(parent=parent, title=title, defaultextension=".csv", initialfile=default,
                                     filetypes=[("CSV", "*.csv"), ("All files", "*.*")])
    if not p:
        return None
    import csv
    with open(p, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(header)
        for r in rows:
            w.writerow(r)
    write_provenance_for(parent, p, title)
    return p


_APP_REF = {}


def write_provenance_for(parent, p, what=""):
    """Provenance file beside a saved file (V1.9): program, version, settings, receivers and the input files
    of the day shown (with SHA-256)."""
    app = getattr(parent, "app", None) or _APP_REF.get("app")
    if app is None:
        return None
    ins = []
    try:
        if getattr(app, "cur", None) in app.lib.files:
            ins = list(app.lib.files[app.cur])
    except Exception:
        pass
    try:
        rxs = [{k: r[k] for k in ("name", "kind", "folder", "files", "first", "last")} for r in app.lib.receivers()]
    except Exception:
        rxs = []
    return provenance(p, ins, getattr(app, "settings", None),
                      {"what": what, "day_shown": str(getattr(app, "cur", "") or ""),
                       "station_shown": getattr(app, "channel_name", ""), "receivers": rxs})


def date_tag(d=None):
    d = d or _dt.date.today()
    return d.strftime("%d%m%y")


class ScanProgress(tk.Toplevel):
    """'Opening folder' window: files found, then a green bar with the percentage read."""

    def __init__(self, master, folder):
        tk.Toplevel.__init__(self, master)
        self.title("Opening folder \u2013 %s" % PROGRAM)
        self.transient(master)
        self.resizable(False, False)
        self.cancelled = False
        self.protocol("WM_DELETE_WINDOW", self.cancel)
        f = ttk.Frame(self, padding=14)
        f.pack(fill="both", expand=True)
        self.frame = f
        self.head_lbl = ttk.Label(f, text="Opening folder", font=("Segoe UI", 11, "bold"))
        self.head_lbl.pack(anchor="w")
        self.sub_lbl = ttk.Label(f, text=folder, foreground="#444", wraplength=520)
        self.sub_lbl.pack(anchor="w", pady=(0, 8))
        self.W, self.H = 520, 26
        self.bar = tk.Canvas(f, width=self.W, height=self.H, background="#e6e6e6", highlightthickness=1,
                             highlightbackground="#9a9a9a")
        self.bar.pack(anchor="w")
        self.fill = self.bar.create_rectangle(0, 0, 0, self.H, fill="#2e9e44", width=0)
        self.pct = self.bar.create_text(self.W / 2, self.H / 2, text="", font=("Segoe UI", 10, "bold"))
        self.msg = ttk.Label(f, text="Looking for recordings \u2026", width=80)
        self.msg.pack(anchor="w", pady=(8, 0))
        self.cur = ttk.Label(f, text="", foreground="#666", width=80)
        self.cur.pack(anchor="w")
        ttk.Button(f, text="Cancel", command=self.cancel).pack(anchor="e", pady=(10, 0))
        self.t0 = time.time()
        self.pos = 0
        try:
            self.update_idletasks()
            x = master.winfo_rootx() + (master.winfo_width() - self.winfo_width()) // 2
            y = master.winfo_rooty() + (master.winfo_height() - self.winfo_height()) // 3
            self.geometry("+%d+%d" % (max(0, x), max(0, y)))
        except Exception:
            pass

    def set_progress(self, stage, done, total, name=""):
        try:
            if stage == "find":
                # moving green block while the folders are listed
                self.pos = (self.pos + 12) % (self.W + 120)
                self.bar.coords(self.fill, self.pos - 120, 0, self.pos, self.H)
                self.bar.itemconfigure(self.pct, text="")
                self.msg.configure(text="Looking for recordings \u2026 %d found so far" % done)
                self.cur.configure(text=self._short(name))
            else:
                frac = done / float(max(1, total))
                self.bar.coords(self.fill, 0, 0, self.W * frac, self.H)
                self.bar.itemconfigure(self.pct, text="%.0f %%" % (100 * frac))
                el = time.time() - self.t0
                left = el / frac - el if frac > 0.02 else None
                self.msg.configure(text="Read %d of %d files (%.0f %%)%s" % (
                    done, total, 100 * frac, ("  \u2013 about %s left" % period_words(left)) if left and
                    left > 3 else ""))
                self.cur.configure(text=self._short(os.path.basename(name)))
        except tk.TclError:
            pass

    @staticmethod
    def _short(s, n=80):
        s = str(s)
        return s if len(s) <= n else "\u2026" + s[-n:]

    def cancel(self):
        self.cancelled = True
        try:
            self.msg.configure(text="Cancelling \u2026")
        except tk.TclError:
            pass

    def close(self):
        try:
            self.destroy()
        except tk.TclError:
            pass


class BusyWindow(ScanProgress):
    """'Please wait' window for long jobs (reading many screenshots, analysing many days): a green bar
    with the percentage when the amount of work is known, otherwise a moving block, the time it has
    been working and a warning that it can take a while."""

    def __init__(self, master, title, heading, note=""):
        ScanProgress.__init__(self, master, heading)
        self.title("%s \u2013 %s" % (title, PROGRAM))
        self.head_lbl.configure(text=title)
        self.sub_lbl.configure(text=heading)
        ttk.Label(self.frame, text=note or (
            "This can take a while (a minute or more the first time screenshots or many days are read). "
            "The program is still working even if the main window does not respond to clicks; please wait. "
            "Days already read are kept in memory and open much faster next time."),
            foreground="#9c4a00", wraplength=520, justify="left").pack(anchor="w", pady=(8, 0))
        self.msg.configure(text="Working \u2026")

    def show(self, done, total, name="", text=""):
        try:
            el = time.time() - self.t0
            if total > 0:
                frac = min(0.99, done / float(total))
                self.bar.coords(self.fill, 0, 0, self.W * frac, self.H)
                self.bar.itemconfigure(self.pct, text="%.0f %%" % (100 * frac))
                left = el / frac - el if frac > 0.03 else None
                self.msg.configure(text="%sRead %d of about %d files \u2013 working for %s%s" % (
                    (text + "  ") if text else "", done, total, period_words(el),
                    ("; about %s left" % period_words(left)) if left and left > 3 else ""))
            else:
                self.pos = (self.pos + 14) % (self.W + 120)
                self.bar.coords(self.fill, self.pos - 120, 0, self.pos, self.H)
                self.bar.itemconfigure(self.pct, text="")
                self.msg.configure(text="%sWorking for %s%s" % ((text + "  ") if text else "", period_words(el),
                                                                 (", %d files read" % done) if done else ""))
            self.cur.configure(text=self._short(os.path.basename(name)) if name else "")
        except tk.TclError:
            pass


def draw_day(fig, dd, geom, settings, opts=None):
    """Draw the day chart (signal, middle panel, GOES) into a matplotlib figure; returns the axes."""
    opts = opts or {}
    t0 = day_start(dd.date)
    small = opts.get('small', False)
    g = dd.goes
    has_goes = g is not None and (len(g.t) > 0 or len(g.flares) > 0)
    hr = [3.2, 1.5, 1.5] if has_goes else [3.2, 1.6]
    gs = fig.add_gridspec(len(hr), 1, height_ratios=hr, hspace=0.06, left=0.06, right=0.985, top=0.94,
                               bottom=0.07)
    ax = fig.add_subplot(gs[0])
    ax2 = fig.add_subplot(gs[1], sharex=ax)
    ax3 = fig.add_subplot(gs[2], sharex=ax) if has_goes else None
    h = (dd.tb - t0) / 3600.0
    # daylight shading
    for a in [ax, ax2] + ([ax3] if ax3 else []):
        a.fill_between(h, 0, 1, where=dd.daylight >= 0.999, transform=a.get_xaxis_transform(), color=COL["day"],
                       alpha=0.9, lw=0, zorder=0)
        a.fill_between(h, 0, 1, where=(dd.daylight > 0) & (dd.daylight < 0.999),
                       transform=a.get_xaxis_transform(), color=COL["day"], alpha=0.45, lw=0, zorder=0)
        for a0, b0 in dd.tx_off:
            a.axvspan((a0 - t0) / 3600, (b0 - t0) / 3600, color=COL["txoff"], alpha=0.18, hatch="//", lw=0)
        for a0, b0 in getattr(dd, "dropouts", []):
            a.axvspan((a0 - t0) / 3600, (b0 - t0) / 3600, color="#7f8c8d", alpha=0.30, hatch="xx", lw=0)
        a.grid(True, color="#e3e3e3", lw=0.6)
    for ts in getattr(dd, "steps", []):
        ax.axvline((ts - t0) / 3600, color="#7f8c8d", lw=0.8, ls=(0, (2, 2)), alpha=0.8)
    if opts.get('raw', True) and len(dd.t):
        ax.plot((dd.t - t0) / 3600.0, dd.v, color=COL["raw"], lw=0.5, zorder=1, label="every sample")
    sl = smooth_label(settings)
    step = float(settings.get("bin_s", 60))
    vb_show = smooth_display(dd.vb, step, settings)
    ax.plot(h, vb_show, color=COL["sig"], lw=1.1, zorder=3,
            label=("%d-s average, %s" % (int(step), sl)) if sl else "%d-s average" % int(step))
    if opts.get('qdc', True) and dd.qdc is not None:
        ax.plot(h, dd.qdc, color=COL["qdc"], lw=1.2, ls="--", zorder=2, label="quiet-day curve")
    fin = vb_show[np.isfinite(vb_show)]
    if len(fin):
        lo, hi = np.percentile(fin, [0.2, 99.8])
        pad = 0.08 * (hi - lo + 1e-6)
        ax.set_ylim(lo - pad, hi + pad * 2.5)
    else:
        st = getattr(dd, "station", "") or "the chosen station"
        ax.text(0.5, 0.5, "No data for %s on this day.\nThis day's files are from: %s.\nChoose another station "
                "(Station box) or another day; File > List of loaded files shows what is loaded." % (
                    st, getattr(dd, "receiver", "") or "-"), transform=ax.transAxes, ha="center", va="center",
                fontsize=11, color="#9c4a00", bbox=dict(facecolor="white", edgecolor="#e0a060"), zorder=10)
    ax.set_ylabel("Signal (%s)" % getattr(dd, "units", "V"), fontsize=9)
    tx = geom.tx
    rk = getattr(dd, "receiver", "") or ""
    ax.set_title("%s   %s  %.2f kHz (%s) \u2192 %s   path %.0f km" % (
        dd.date.strftime("%A %d %B %Y"), tx[0], tx[1], tx[2], settings.get("rx_name", "receiver"),
        geom.length_km), fontsize=11, loc="left")
    if rk:
        ax.set_title("Receiver: " + rk, fontsize=10, loc="right", color="#1F3A5F", fontweight="bold")
    hiw = [w for w in getattr(dd, "warnings", []) if w[0] == "high"]
    if hiw and not small:
        ax.text(0.5, 0.995, "\u26a0 %s \u2013 see the Interpretation tab" % "; ".join(w[1] for w in hiw[:2]),
                transform=ax.transAxes, ha="center", va="top", fontsize=8.5, color="#8e1b0e", fontweight="bold",
                bbox=dict(facecolor="#fdecea", edgecolor="#c0392b", alpha=0.95), zorder=12)
    # terminators
    if opts.get('terms', True):
        for tt, lab in dd.terminators:
            x = (tt - t0) / 3600
            for a in (ax, ax2):
                a.axvline(x, color=COL["term"], lw=0.7, ls=":", alpha=0.8)
            ax.text(x, 1.0, " " + lab.replace("sunrise", "\u2191").replace("sunset", "\u2193"), rotation=90,
                    fontsize=7, color=COL["term"], va="top", ha="right", transform=ax.get_xaxis_transform())
    # events
    for ev in opts.get('events', dd.events):
        c = verdict_colour(ev)
        xs, xe = (ev.start - t0) / 3600, (ev.end - t0) / 3600
        for a in (ax, ax2):
            a.axvspan(xs, xe, color=c, alpha=0.22 if ev is opts.get('selected') else 0.12, lw=0, zorder=0.5)
        ax.axvline((ev.peak - t0) / 3600, color=c, lw=1.2, alpha=0.9)
        ax.annotate("%s\n%.0f" % ("SID" if ev.score >= 45 or ev.flare else "?", ev.score),
                    xy=((ev.peak - t0) / 3600, 0.98), xycoords=ax.get_xaxis_transform(), fontsize=7.5, color=c,
                    ha="center", va="top", fontweight="bold")
    ax.legend(loc="upper left", fontsize=7.5, ncol=3, framealpha=0.7)
    # middle panel
    mode = opts.get('mode', 'Residual (')
    if mode.startswith("Residual (") and dd.resid is not None:
        ax2.plot(h, smooth_display(dd.resid, step, settings), color=COL["res"], lw=0.9)
        ax2.axhline(0, color="#777", lw=0.6)
        if dd.qsig is not None:
            ax2.fill_between(h, -2 * dd.qsig, 2 * dd.qsig, color=COL["qdc"], alpha=0.10, lw=0)
        ax2.set_ylabel("Residual (%s)" % getattr(dd, "units", "V"), fontsize=9)
        fin = dd.resid[np.isfinite(dd.resid)]
        if len(fin):
            lo, hi = np.percentile(fin, [0.5, 99.5])
            ax2.set_ylim(lo - 0.2 * (hi - lo + 1e-6), hi + 0.2 * (hi - lo + 1e-6))
    elif mode.startswith("z-score") and dd.z is not None:
        ax2.plot(h, smooth_display(dd.z, step, settings), color=COL["res"], lw=0.9)
        for k in (-3, 3):
            ax2.axhline(k, color="#c0392b", lw=0.6, ls="--")
        ax2.axhline(0, color="#777", lw=0.6)
        ax2.set_ylabel("z (\u03c3)", fontsize=9)
        fin = dd.z[np.isfinite(dd.z)]
        if len(fin):
            lo, hi = np.percentile(fin, [0.5, 99.5])
            ax2.set_ylim(min(lo, -4), max(hi, 4))
    elif mode.startswith("Residual in dB") and dd.qdc is not None and getattr(dd, "units", "V") != "V":
        ax2.text(0.5, 0.5, "dB is shown only for the UKRAA receiver's output in volts - these values have no "
                 "stated physical scale.\nChoose Residual or z-score in View > Middle panel.",
                 transform=ax2.transAxes, ha="center", va="center", fontsize=9, color="#9c4a00")
        ax2.set_ylabel("dB re quiet day", fontsize=9)
    elif mode.startswith("Residual in dB") and dd.qdc is not None:
        with np.errstate(invalid="ignore", divide="ignore"):
            db = 20 * np.log10(dd.vclean / dd.qdc)
        ax2.plot(h, smooth_display(db, step, settings), color=COL["res"], lw=0.9)
        ax2.axhline(0, color="#777", lw=0.6)
        ax2.set_ylabel("dB re quiet day", fontsize=9)
    elif mode.startswith("Rate") and dd.resid is not None:
        st = float(settings["bin_s"])
        L = max(1, int(round(180 / st)))
        xs = nan_running(dd.vclean, max(3, L | 1), "mean")
        r = np.full(len(xs), np.nan)
        r[L:] = (xs[L:] - xs[:-L]) / 3.0
        ax2.plot(h, r * (1000 if getattr(dd, "units", "V") == "V" else 1), color=COL["res"], lw=0.9)
        ax2.axhline(0, color="#777", lw=0.6)
        ax2.set_ylabel("mV per min" if getattr(dd, "units", "V") == "V" else "change per min", fontsize=9)
    else:
        ax2.plot(h, dd.daylight, color="#e67e22", lw=1.2, label="path lit at ground")
        ax2.plot(h, dd.dlit, color="#8e44ad", lw=1.0, ls="--", label="path lit at 80 km (D region)")
        ax2.set_ylim(-0.05, 1.05)
        ax2.set_ylabel("Fraction lit", fontsize=9)
        ax2.legend(loc="upper left", fontsize=7)
    # GOES panel
    if ax3 is not None:
        if len(g.t):
            ax3.semilogy((g.t - t0) / 3600, g.long, color=COL["xray"], lw=1.0, label="GOES 0.1\u20130.8 nm")
            if len(g.short) == len(g.t) and np.isfinite(g.short).any():
                ax3.semilogy((g.t - t0) / 3600, g.short, color=COL["xray_s"], lw=0.8, label="0.05\u20130.4 nm")
            ax3.legend(loc="upper left", fontsize=7)
        ax3.set_yscale("log")
        ax3.set_ylim(1e-9, 1e-3)
        for lev, lab in ((1e-8, "A"), (1e-7, "B"), (1e-6, "C"), (1e-5, "M"), (1e-4, "X")):
            ax3.axhline(lev, color="#ccc", lw=0.6)
            ax3.text(1.002, lev * 2.2, lab, transform=ax3.get_yaxis_transform(), fontsize=7, color="#888")
        for f in g.flares:
            x = (f["peak"] - t0) / 3600
            b = (f["begin"] - t0) / 3600 if np.isfinite(f.get("begin", np.nan)) else x - 0.1
            e = (f["end"] - t0) / 3600 if np.isfinite(f.get("end", np.nan)) else x + 0.1
            big = f["cls"][:1] in ("M", "X")
            ax3.axvspan(b, e, color=COL["xray"], alpha=0.25 if big else 0.10, lw=0)
            fx = f["flux"] if np.isfinite(f.get("flux", np.nan)) else 1e-6
            ax3.plot([x], [fx], marker="v", color=COL["xray"], ms=5 if not big else 8)
            if f["cls"][:1] in ("C", "M", "X"):
                ax3.text(x, fx * 1.8, f["cls"], fontsize=7, color=COL["xray"], ha="center",
                         fontweight="bold" if big else "normal")
            ax.axvline(x, color=COL["xray"], lw=0.8 if big else 0.5, alpha=0.6 if big else 0.35)
        ax3.set_ylabel("X-rays (W/m\u00b2)", fontsize=9)
        src = "; ".join(g.source[-2:]) if g.source else ""
        ax3.text(0.995, 0.03, src, transform=ax3.transAxes, fontsize=6.5, ha="right", color="#666")
    last = ax3 if ax3 is not None else ax2
    for a in [ax, ax2] + ([ax3] if ax3 else []):
        a.tick_params(labelsize=8)
        if a is not last:
            a.tick_params(labelbottom=False)
    last.xaxis.set_major_formatter(FuncFormatter(hm_formatter))
    last.xaxis.set_major_locator(MaxNLocator(nbins=13, steps=[1, 2, 3, 4, 6, 10]))
    last.set_xlabel("Time (UT)  \u2013  scroll the mouse wheel to zoom, drag with the pan tool, double-click "
                    "for the whole day", fontsize=8)
    return ax, ax2, ax3


# ---------------------------------------------------------------------------
class App:
    def __init__(self, root, args=()):
        self.root = root
        self.settings = load_settings()
        set_shot_config(self.settings)
        self.channel_name = self.settings.get("channel_name", "") or ""   # V2.0: the station is remembered by name
        self.lib = Library()
        self.lib_gen = 0
        self.lib.channel = int(self.settings.get("channel", 0))
        self.dates = []
        self.cur = None
        self.dd = None
        self.goes_cache = {}           # date -> GoesDay
        self.goes_manual = None        # GoesDay loaded from a file
        self.q = queue.Queue()
        self.busy = False
        self.live = False
        self.survey = None             # results of the last many-day survey
        self.selected_event = None
        self.show_raw = tk.BooleanVar(value=True)
        self.show_qdc = tk.BooleanVar(value=True)
        self.show_unlikely = tk.BooleanVar(value=False)
        self.show_terms = tk.BooleanVar(value=True)
        self.lower_panel = tk.StringVar(value="Residual (signal - quiet-day curve)")
        self.status = tk.StringVar(value="Open a folder of VLF recordings (File > Open data folder).")
        root.title("%s %s %s \u2013 VLF and SID analysis (Andrew Thornett)" % (PROGRAM, VERSION, STATUS))
        root.geometry("1400x900")
        root.configure(background=COL["bg"])
        if os.environ.get("VLF_GEOMETRY"):          # e.g. 1360x980+0+0: window size and place instead of full screen
            try:
                root.geometry(os.environ["VLF_GEOMETRY"])
            except Exception:
                pass
        else:
            try:
                root.state("zoomed")
            except tk.TclError:
                pass
        st = ttk.Style()
        try:
            st.theme_use("vista" if sys.platform.startswith("win") else "clam")
        except tk.TclError:
            pass
        st.configure("Treeview", rowheight=20, font=("Segoe UI", 9))
        st.configure("Big.TButton", font=("Segoe UI", 10, "bold"))
        self.geom = None
        self.update_geom()
        self.build_menu()
        self.build_toolbar()
        self.build_body()
        root.protocol("WM_DELETE_WINDOW", self.quit)
        root.after(200, self.poll)
        self._warned = set()
        _APP_REF["app"] = self
        session_start()

        def tk_error(exc, val, tb_):
            txt = "".join(traceback.format_exception(exc, val, tb_))
            session_log("ERROR " + txt)
            self.log("Error: %s (details in the session log; Help > Send feedback can send it)" % val)
            traceback.print_exception(exc, val, tb_)
        root.report_callback_exception = tk_error
        if SESSION.get("prev_abnormal") and self.settings.get("feedback_after_crash", True):
            root.after(2500, self.offer_feedback_after_crash)
        folders = []
        files = []
        for a in args:
            if os.path.isdir(a):
                folders.append(a)            # several folders: the first, then the others as more receivers
            elif os.path.isfile(a):
                files.append(a)
        if folders:
            root.after(300, lambda: self.open_folder(folders[0], more=folders[1:]))
        elif files:
            root.after(300, lambda: self.open_files(files))
        elif "--no-open" in args:
            pass
        elif self.settings.get("data_folder") and os.path.isdir(self.settings["data_folder"]):
            root.after(300, lambda: self.open_folder(self.settings["data_folder"]))
        if not self.settings.get("rx_set"):
            root.after(900, self.first_run)

    # ---------------------------------------------------------------- layout
    def build_menu(self):
        m = tk.Menu(self.root)
        fm = tk.Menu(m, tearoff=0)
        fm.add_command(label="Open data folder (searched with all sub-folders)\u2026", command=self.ask_folder,
                       accelerator="Ctrl+O")
        fm.add_command(label="Add another receiver's folder (keep what is loaded)\u2026",
                       command=lambda: self.ask_folder(add=True))
        fm.add_command(label="Open data files\u2026", command=self.ask_files)
        fm.add_command(label="Receivers loaded: names and positions\u2026", command=lambda: ReceiversWindow(self))
        fm.add_command(label="Reload folder", command=self.reload_folders)
        fm.add_command(label="List of loaded files (and which receiver)\u2026", command=lambda: LoadedFilesWindow(self))
        fm.add_command(label="Clear all loaded files\u2026", command=self.clear_all)
        fm.add_separator()
        sv = tk.Menu(fm, tearoff=0)
        sv.add_command(label="This day's samples (CSV)\u2026", command=self.save_day_csv)
        sv.add_command(label="This day's 1-minute analysis (signal, quiet-day curve, residual, z) (CSV)\u2026",
                       command=self.save_day_analysis_csv)
        sv.add_command(label="This day's SID candidates (CSV)\u2026", command=self.save_events_csv)
        sv.add_command(label="This day's GOES flares with VLF response (CSV)\u2026", command=self.save_flares_csv)
        sv.add_command(label="Chart as picture (PNG, PDF, SVG)\u2026", command=self.save_chart)
        fm.add_cascade(label="Save", menu=sv)
        fm.add_separator()
        fm.add_command(label="Exit", command=self.quit)
        m.add_cascade(label="File", menu=fm)

        vm = tk.Menu(m, tearoff=0)
        vm.add_command(label="Previous day", command=lambda: self.step_day(-1), accelerator="PgUp")
        vm.add_command(label="Next day", command=lambda: self.step_day(1), accelerator="PgDn")
        vm.add_command(label="Go to date\u2026", command=self.ask_date)
        vm.add_separator()
        vm.add_command(label="Whole day", command=self.full_day, accelerator="Home")
        vm.add_command(label="Zoom in", command=lambda: self.zoom(0.5), accelerator="+")
        vm.add_command(label="Zoom out", command=lambda: self.zoom(2.0), accelerator="-")
        vm.add_command(label="Daylight on the path only", command=self.zoom_daylight)
        vm.add_command(label="Zoom to selected SID candidate", command=self.zoom_event)
        vm.add_separator()
        vm.add_checkbutton(label="Show every sample (grey)", variable=self.show_raw, command=self.draw)
        vm.add_checkbutton(label="Show quiet-day curve", variable=self.show_qdc, command=self.draw)
        vm.add_checkbutton(label="Show sunrise / sunset lines", variable=self.show_terms, command=self.draw)
        vm.add_checkbutton(label="Show unlikely candidates too", variable=self.show_unlikely, command=self.redraw_all)
        lp = tk.Menu(vm, tearoff=0)
        for t in ("Residual (signal - quiet-day curve)", "z-score (residual / day-to-day scatter)",
                  "Residual in dB", "Rate of change (3-minute)", "Path daylight (fraction lit)"):
            lp.add_radiobutton(label=t, variable=self.lower_panel, value=t, command=self.draw)
        vm.add_cascade(label="Middle panel shows", menu=lp)
        m.add_cascade(label="View", menu=vm)

        gm = tk.Menu(m, tearoff=0)
        gm.add_command(label="Get GOES X-ray data for this day", command=self.fetch_goes)
        self.goes_auto = tk.BooleanVar(value=bool(self.settings.get("goes_auto", True)))
        gm.add_checkbutton(label="Get GOES data automatically for each day", variable=self.goes_auto,
                           command=lambda: self.set_setting("goes_auto", self.goes_auto.get()))
        gm.add_command(label="Open a GOES file (NOAA .nc, SWPC .json, or CSV)\u2026", command=self.load_goes_file)
        gm.add_command(label="Forget GOES data loaded from a file", command=self.clear_goes_file)
        gm.add_separator()
        gm.add_command(label="Where GOES data comes from\u2026", command=self.goes_about)
        gm.add_command(label="Install h5py (to read NOAA science files for any date)\u2026", command=self.install_h5py)
        gm.add_command(label="Show GOES download folder", command=lambda: open_path(os.path.join(app_folder(),
                                                                                             "goes_cache")))
        m.add_cascade(label="GOES", menu=gm)

        am = tk.Menu(m, tearoff=0)
        am.add_command(label="Time series and FFT (spectrum of any part of the data)\u2026",
                       command=lambda: FFTWindow(self))
        am.add_command(label="Spectrogram (how the spectrum changes through the day)\u2026",
                       command=lambda: SpectrogramWindow(self))
        am.add_command(label="Signal statistics and distribution of this day\u2026", command=lambda: DistWindow(self))
        am.add_separator()
        am.add_command(label="Many days: SID survey with GOES comparison\u2026", command=lambda: SurveyWindow(self))
        am.add_command(label="Flare and SID statistics (needs a survey)\u2026", command=self.open_flarestats)
        am.add_command(label="SIDs over time compared with GOES flares (needs a survey)\u2026",
                       command=lambda: SidTimelineWindow(self))
        am.add_command(label="Superposed epoch analysis (average response to flares)\u2026",
                       command=lambda: self.open_flarestats(tab=2))
        am.add_separator()
        am.add_command(label="Many days: overview picture (day against time of day)\u2026",
                       command=lambda: OverviewWindow(self))
        am.add_command(label="Daily levels, trends and seasons\u2026", command=lambda: TrendsWindow(self))
        am.add_command(label="Sunrise and sunset effects (terminator times)\u2026", command=lambda: TerminatorWindow(self))
        am.add_command(label="Compare days: statistics of 2 or more days\u2026", command=lambda: CompareWindow(self))
        am.add_command(label="Multi-day chart (several days on one time axis)\u2026",
                       command=lambda: MultiDayWindow(self))
        am.add_command(label="Thumbnails of many days\u2026", command=lambda: ThumbnailWindow(self))
        am.add_command(label="List of loaded files (and which receiver)\u2026", command=lambda: LoadedFilesWindow(self))
        am.add_separator()
        am.add_command(label="SIDs matching GOES flares - every receiver and station, with traces\u2026",
                       command=lambda: GoesMatchWindow(self))
        am.add_command(label="All stations of this day; SIDs seen on several stations (all receivers)\u2026",
                       command=lambda: AllChannelsWindow(self))
        am.add_command(label="Choose stations to show together on one plot (loop, SuperSID)\u2026",
                       command=lambda: AllChannelsWindow(self, layout="One plot"))
        am.add_command(label="Day mosaic of screenshots (the hourly pictures joined)\u2026",
                       command=lambda: MosaicWindow(self))
        am.add_command(label="Data quality of every day\u2026", command=lambda: QualityWindow(self))
        m.add_cascade(label="Analyse", menu=am)

        rm = tk.Menu(m, tearoff=0)
        rm.add_command(label="Report on this day (HTML / Word)\u2026", command=lambda: make_day_report(self))
        rm.add_command(label="Report on the last survey (HTML / Word)\u2026", command=lambda: make_survey_report(self))
        rm.add_command(label="Draft paper for the SARA journal 'Radio Astronomy' (from the last survey)\u2026",
                       command=lambda: make_survey_report(self, paper=True))
        rm.add_command(label="Draft presentation (PowerPoint, PDF) from the last survey\u2026",
                       command=lambda: PresentationDialog(self))
        rm.add_command(label="Draft poster (PDF, PNG) from the last survey\u2026", command=lambda: PosterDialog(self))
        rm.add_command(label="SID event list for observers' reports (CSV)\u2026", command=self.save_sid_report)
        m.add_cascade(label="Report", menu=rm)

        tm = tk.Menu(m, tearoff=0)
        tm.add_command(label="Settings (receiver, transmitter, detection)\u2026", command=lambda: SettingsDialog(self))
        tm.add_command(label="Screenshot settings (LRO 134 cm loop antenna pictures)\u2026", command=lambda: ShotSettingsDialog(self))
        tm.add_command(label="Self-test (checks from the software audit)",
                       command=lambda: TextWindow(self, "Self-test", self_test_text()))
        tm.add_command(label="Screenshot reading accuracy test\u2026", command=self.shot_accuracy_test)
        tm.add_command(label="Save a picture of this window (F12)", command=lambda: self.window_picture(self.root))
        self.root.bind_all("<F12>", lambda e: self.window_picture(e.widget.winfo_toplevel() if hasattr(e.widget,
                                                                                             "winfo_toplevel") else self.root))
        tm.add_command(label="Diagnostics (versions, folders, memory, receivers, log)\u2026",
                       command=lambda: DiagnosticsWindow(self))
        self.warn_popup = tk.BooleanVar(value=bool(self.settings.get("warn_popup", True)))
        tm.add_checkbutton(label="Pop up data warnings (dropouts, steps) when a day is shown",
                           variable=self.warn_popup,
                           command=lambda: self.set_setting("warn_popup", self.warn_popup.get()))
        self.live_var = tk.BooleanVar(value=False)
        tm.add_checkbutton(label="Live view (follow today's recording, refresh every minute)", variable=self.live_var,
                           command=self.toggle_live)
        tm.add_command(label="Synthetic data maker (practice files with known SIDs)\u2026",
                       command=lambda: SyntheticDialog(self))
        tm.add_command(label="Make offline install archive (Python and all packages)\u2026",
                       command=lambda: OfflineDialog(self))
        tm.add_command(label="Show program folder (settings, GOES downloads, log)",
                       command=lambda: open_path(app_folder()))
        m.add_cascade(label="Tools", menu=tm)

        hm = tk.Menu(m, tearoff=0)
        hm.add_command(label="User manual (PDF)", command=lambda: open_manual("pdf", self.root))
        hm.add_command(label="User manual in Word (.docx)", command=lambda: open_manual("docx", self.root))
        hm.add_command(label="Getting started", command=self.quick_guide)
        hm.add_command(label="About VLF and SIDs", command=lambda: TextWindow(self, "About VLF and SIDs", ABOUT_SID))
        hm.add_command(label="How SIDs are recognised", command=lambda: TextWindow(self, "How SIDs are recognised",
                                                                                    ABOUT_DETECT))
        hm.add_command(label="How LRO 134 cm loop screenshots are combined into a day",
                       command=lambda: TextWindow(self, "How screenshots are combined", SCREENSHOT_HOWTO))
        hm.add_command(label="Disclaimer and beta status", command=lambda: TextWindow(
            self, "Disclaimer", "## Disclaimer and beta status\n" + "\n\n".join("### %s\n%s" % x
                                                                                for x in DISCLAIMER_PARTS)))
        hm.add_command(label="Send feedback (problems, ideas, questions)\u2026", command=lambda: FeedbackDialog(self))
        hm.add_command(label="About %s" % PROGRAM, command=self.about)
        m.add_cascade(label="Help", menu=hm)
        self.root.config(menu=m)
        self.root.bind("<Control-o>", lambda e: self.ask_folder())
        self.root.bind("<Prior>", lambda e: self.step_day(-1))
        self.root.bind("<Next>", lambda e: self.step_day(1))
        self.root.bind("<Home>", lambda e: self.full_day())
        self.root.bind("<plus>", lambda e: self.zoom(0.5))
        self.root.bind("<KP_Add>", lambda e: self.zoom(0.5))
        self.root.bind("<minus>", lambda e: self.zoom(2.0))
        self.root.bind("<KP_Subtract>", lambda e: self.zoom(2.0))

    def build_toolbar(self):
        tb = ttk.Frame(self.root, padding=(6, 4))
        tb.pack(side="top", fill="x")
        ttk.Button(tb, text="Open folder\u2026", command=self.ask_folder).pack(side="left")
        ttk.Separator(tb, orient="vertical").pack(side="left", fill="y", padx=6)
        ttk.Button(tb, text="\u25c0 Day", width=7, command=lambda: self.step_day(-1)).pack(side="left")
        self.date_var = tk.StringVar()
        self.date_box = ttk.Combobox(tb, textvariable=self.date_var, width=12, state="readonly")
        self.date_box.pack(side="left", padx=2)
        self.date_box.bind("<<ComboboxSelected>>", lambda e: self.show_date(self.date_var.get()))
        ttk.Button(tb, text="Day \u25b6", width=7, command=lambda: self.step_day(1)).pack(side="left")
        ttk.Separator(tb, orient="vertical").pack(side="left", fill="y", padx=6)
        ttk.Button(tb, text="Whole day", command=self.full_day).pack(side="left")
        ttk.Button(tb, text="Zoom +", width=7, command=lambda: self.zoom(0.5)).pack(side="left")
        ttk.Button(tb, text="Zoom \u2212", width=7, command=lambda: self.zoom(2.0)).pack(side="left")
        ttk.Button(tb, text="Daylight", command=self.zoom_daylight).pack(side="left")
        ttk.Separator(tb, orient="vertical").pack(side="left", fill="y", padx=6)
        ttk.Label(tb, text="Smooth").pack(side="left")
        sm = float(self.settings.get("smooth_min", 0) or 0)
        self.smooth_var = tk.StringVar(value=("%g min" % sm) if sm > 0 else "Off")
        cb = ttk.Combobox(tb, textvariable=self.smooth_var, width=8, values=SMOOTH_CHOICES)
        cb.pack(side="left", padx=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self.set_smoothing())
        cb.bind("<Return>", lambda e: self.set_smoothing())
        self.smooth_meth = tk.StringVar(value=self.settings.get("smooth_method", "Moving average"))
        cb2 = ttk.Combobox(tb, textvariable=self.smooth_meth, width=14, values=SMOOTH_METHODS, state="readonly")
        cb2.pack(side="left", padx=2)
        cb2.bind("<<ComboboxSelected>>", lambda e: self.set_smoothing())
        ttk.Separator(tb, orient="vertical").pack(side="left", fill="y", padx=6)
        ttk.Button(tb, text="Get GOES", command=self.fetch_goes).pack(side="left")
        try:
            st_ = ttk.Style()
            st_.configure("Feedback.TButton", background="#ffd54f")
        except Exception:
            pass
        ttk.Button(tb, text="Feedback\u2026", style="Feedback.TButton", command=lambda: FeedbackDialog(self)).pack(
            side="right", padx=4)
        ttk.Button(tb, text="Settings\u2026", command=lambda: SettingsDialog(self)).pack(side="right", padx=2)
        # V2.0: a second row - the station chooser, wide enough for 'ANTHORN 19.6 kHz (raw) [SuperSID]', then the
        # buttons that open the other windows, so nothing is pushed off a window that is not maximised
        tb2 = ttk.Frame(self.root, padding=(6, 0, 6, 4))
        tb2.pack(side="top", fill="x")
        ttk.Label(tb2, text="Station:").pack(side="left", padx=(0, 4))
        self.chan_var = tk.StringVar(value="CH 1")
        self.chan_box = ttk.Combobox(tb2, textvariable=self.chan_var, width=36, state="readonly", values=["CH 1"])
        self.chan_box.pack(side="left")
        self.chan_box.bind("<<ComboboxSelected>>", lambda e: self.set_channel())
        ttk.Button(tb2, text="\u25c0", width=3, command=lambda: self.step_channel(-1)).pack(side="left", padx=(4, 0))
        ttk.Button(tb2, text="\u25b6", width=3, command=lambda: self.step_channel(1)).pack(side="left")
        ttk.Separator(tb2, orient="vertical").pack(side="left", fill="y", padx=6)
        for lab, cmd in (("FFT\u2026", lambda: FFTWindow(self)), ("Survey\u2026", lambda: SurveyWindow(self)),
                         ("Multi-day\u2026", lambda: MultiDayWindow(self)),
                         ("All stations\u2026", lambda: AllChannelsWindow(self)),
                         ("Compare\u2026", lambda: CompareWindow(self)), ("Overview\u2026", lambda: OverviewWindow(self)),
                         ("Thumbnails\u2026", lambda: ThumbnailWindow(self)), ("Report\u2026", lambda: make_day_report(self))):
            ttk.Button(tb2, text=lab, command=cmd).pack(side="left", padx=1)
        self.path_lbl = ttk.Label(tb2, text="", foreground="#444")
        self.path_lbl.pack(side="left", padx=12)

    def step_channel(self, k):
        """Previous / next station in the list (V2.0)."""
        vals = list(getattr(self, "chan_values", None) or [])
        if not vals:
            return
        try:
            i = vals.index(self.chan_var.get())
        except ValueError:
            i = 0
        self.chan_var.set(vals[(i + k) % len(vals)])
        self.set_channel()

    def build_body(self):
        pw = ttk.PanedWindow(self.root, orient="vertical")
        pw.pack(fill="both", expand=True)
        top = ttk.Frame(pw)
        self.fig = Figure(figsize=(12, 6.2), dpi=96, facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=top)
        self.toolbar = NavigationToolbar2Tk(self.canvas, top, pack_toolbar=False)
        self.toolbar.update()
        self.toolbar.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(side="top", fill="both", expand=True)
        self.canvas.mpl_connect("scroll_event", self.on_scroll)
        self.canvas.mpl_connect("button_press_event", self.on_click)
        self.canvas.mpl_connect("motion_notify_event", self.on_motion)
        pw.add(top, weight=3)
        bot = ttk.Notebook(pw)
        self.nb = bot
        f1 = ttk.Frame(bot)
        cols = ("Start UT", "Peak", "End", "Rise min", "Fall min", "Change", "Change (dB)", "S/N",
                "Score", "Verdict", "Importance", "Definiteness", "GOES")
        fr, self.ev_tree = make_table(f1, cols, [140, 55, 55, 65, 65, 80, 80, 50, 50, 210, 75, 80, 330], 7)
        fr.pack(fill="both", expand=True)
        self.ev_tree.bind("<<TreeviewSelect>>", self.on_event_select)
        self.ev_tree.bind("<Double-1>", lambda e: self.zoom_event())
        bot.add(f1, text="SID candidates")
        f2 = ttk.Frame(bot)
        cols = ("Flare class", "Start", "Peak", "End", "Path lit", "VLF change (V)", "Change / noise (z)",
                "VLF response?", "SID candidate")
        fr, self.fl_tree = make_table(f2, cols, [80, 60, 60, 60, 65, 100, 110, 120, 260], 7)
        fr.pack(fill="both", expand=True)
        self.fl_tree.bind("<Double-1>", self.on_flare_dclick)
        bot.add(f2, text="GOES flares")
        self.interp_txt = ScrolledText(bot, 8)
        bot.add(self.interp_txt, text="Interpretation")
        f6 = ttk.Frame(bot)
        lb = ttk.Frame(f6, padding=(4, 2))
        lb.pack(fill="x")
        self.note_lbl = ttk.Label(lb, text="Logbook note for this receiver and day (shown in the interpretation, "
                                  "trace windows and reports):", foreground="#1F3A5F")
        self.note_lbl.pack(side="left")
        ttk.Button(lb, text="Save note", command=self.save_note).pack(side="right")
        self.note_box = tk.Text(f6, height=5, wrap="word", font=("Segoe UI", 9))
        self.note_box.pack(fill="both", expand=True, padx=4, pady=2)
        bot.add(f6, text="Logbook")
        self.stats_txt = ScrolledText(bot, 8)
        bot.add(self.stats_txt, text="Day statistics")
        self.qual_txt = ScrolledText(bot, 8)
        bot.add(self.qual_txt, text="Data quality")
        self.log_txt = ScrolledText(bot, 8)
        bot.add(self.log_txt, text="Messages")
        pw.add(bot, weight=1)
        sb = ttk.Frame(self.root, padding=(6, 2))
        sb.pack(side="bottom", fill="x")
        ttk.Label(sb, textvariable=self.status).pack(side="left")
        self.cursor_lbl = ttk.Label(sb, text="", foreground="#555")
        self.cursor_lbl.pack(side="right")
        self.log_lines = []
        self.draw_empty()

    def draw_empty(self):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        ax.axis("off")
        ax.text(0.5, 0.62, "%s %s" % (PROGRAM, VERSION), ha="center", fontsize=22, color="#1f4e9c",
                transform=ax.transAxes, fontweight="bold")
        ax.text(0.5, 0.52, "VLF receiver recordings \u2022 SID detection \u2022 GOES X-ray flares \u2022 statistics "
                "\u2022 FFT and spectra \u2022 reports", ha="center", fontsize=11, color="#444", transform=ax.transAxes)
        ax.text(0.5, 0.40, "File > Open data folder\u2026  UKRAA receiver (Radio-SkyPipe .spd), SuperSID files,\n"
                "screenshots of the LRO 134 cm loop antenna (plotDDMMYY-HHMM.jpg) and CSV/TXT files; sub-folders are searched",
                ha="center", fontsize=10, color="#666", transform=ax.transAxes)
        ax.text(0.5, 0.06, COPYRIGHT, ha="center", fontsize=8, color="#888", transform=ax.transAxes)
        ax.text(0.5, 0.11, DISCLAIMER_SHORT, ha="center", fontsize=8.5, color="#b35900", transform=ax.transAxes)
        self.canvas.draw()

    # ---------------------------------------------------------------- helpers
    def log(self, msg):
        self.log_lines.append("%s  %s" % (time.strftime("%H:%M:%S"), msg))
        session_log(msg)
        self.log_txt.set(["\n".join(self.log_lines[-400:])])

    def set_smoothing(self):
        """Apply the Smooth box (minutes, or Off) and method; display only - the analysis is unchanged."""
        txt = self.smooth_var.get().strip().lower().replace("min", "").replace("s", "").strip()
        try:
            m = 0.0 if txt in ("", "off", "0", "none") else float(txt)
        except ValueError:
            messagebox.showinfo(PROGRAM, "Type the smoothing width in minutes (e.g. 10), or choose Off.",
                                parent=self.root)
            return
        m = max(0.0, min(m, 720.0))
        self.settings["smooth_min"] = m
        self.settings["smooth_method"] = self.smooth_meth.get()
        save_settings(self.settings)
        self.smooth_var.set(("%g min" % m) if m > 0 else "Off")
        self.status.set(("Plots smoothed: %s. Detection and statistics use the unsmoothed data." %
                         smooth_label(self.settings)) if m > 0 else "Smoothing off.")
        self.draw()
        for w in list(getattr(self, "linked_windows", [])):
            try:
                w.redraw()
            except Exception:
                pass

    def set_setting(self, k, v):
        self.settings[k] = v
        save_settings(self.settings)

    def update_geom(self):
        tx = TRANSMITTERS[int(self.settings.get("tx_index", 0)) % len(TRANSMITTERS)]
        if "tx_custom" in self.settings and self.settings.get("tx_index") == -1:
            tx = tuple(self.settings["tx_custom"])
        if self.channel_name:
            self.geom = station_geom(self.lib, self.channel_name, self.settings)
            return
        self.geom = PathGeometry(float(self.settings["rx_lat"]), float(self.settings["rx_lon"]), tx)

    def tx(self):
        return self.geom.tx

    def first_run(self):
        messagebox.showinfo(PROGRAM, "Welcome to %s.\n\nPlease set the position of your receiver and the "
                            "transmitter you record (DHO38, 23.4 kHz, is chosen) in the Settings window that "
                            "opens next. Sunrise, sunset and daylight on the signal path are worked out from "
                            "them, and a SID can only happen while the path is in daylight." % PROGRAM,
                            parent=self.root)
        SettingsDialog(self)

    def quit(self):
        self.live = False
        session_end()
        try:
            self.root.destroy()
        except Exception:
            pass

    # ---------------------------------------------------------------- opening
    def ask_folder(self, add=None):
        d = filedialog.askdirectory(parent=self.root,
                                    title=("Folder of another receiver's recordings" if add else
                                           "Folder with VLF recordings (sub-folders are searched too)"),
                                    initialdir=self.settings.get("data_folder") or "D:\\")
        if not d:
            return
        if add is None and self.lib.files:
            a = messagebox.askyesnocancel(
                PROGRAM, "Recordings are already loaded (%s).\n\nYes: add this folder as another receiver - "
                "every receiver and every station is analysed separately and can be compared.\nNo: close the "
                "loaded recordings and open only this folder.\nCancel: do nothing." % ", ".join(
                    r["name"] for r in self.lib.receivers()), parent=self.root)
            if a is None:
                return
            add = bool(a)
        self.open_folder(d, add=bool(add) and bool(self.lib.files))

    def reload_folders(self):
        roots = list(getattr(self.lib, "rx_roots", [])) or ([self.lib.root] if self.lib.root else [])
        if roots:
            self.open_folder(roots[0], more=roots[1:])

    def ask_files(self):
        fs = filedialog.askopenfilenames(parent=self.root, title="VLF recordings",
                                         filetypes=[("All VLF recordings and screenshots",
                                                     "*.spd *.csv *.txt *.dat *.tsv *.jpg *.jpeg *.png *.bmp *.gif"),
                                                    ("UKRAA Radio-SkyPipe (*.spd)", "*.spd"),
                                                    ("LRO 134 cm loop antenna screenshots (*.jpg *.png ...)",
                                                     "*.jpg *.jpeg *.png *.bmp *.gif"),
                                                    ("SuperSID / text (*.csv *.txt)", "*.csv *.txt *.dat *.tsv"),
                                                    ("All files", "*.*")])
        if fs:
            fs = list(fs)
            if self.lib.files:
                def kind(p):
                    x = p.lower()
                    return "UKRAA" if x.endswith(".spd") else "loop" if x.endswith(SHOT_EXT_E) else "text"
                old_k = {kind(p) for ps in self.lib.files.values() for p in ps}
                new_k = {kind(p) for p in fs}
                warn = ("\n\nThese files come from a different kind of receiver: they are kept as a receiver of "
                        "their own (its name is added to each station), so the receivers can be compared."
                        if new_k - old_k else "")
                a = messagebox.askyesnocancel(
                    PROGRAM, "%d days of recordings are already loaded (%s).\n\nYes: add these %d file%s to "
                    "them.\nNo: close the loaded recordings and open only these files.\nCancel: do nothing.%s" % (
                        len(self.lib.files), receiver_kind(self.lib, station=""), len(fs), "" if len(fs) == 1 else "s", warn),
                    parent=self.root)
                if a is None:
                    return
                if a is False:
                    self.set_lib(Library())
                    self.survey = None
            self.open_files(fs)

    def open_folder(self, d, add=False, more=()):
        """Read a folder in the background with a progress window (the main window keeps working).
        add: keep what is loaded and add this folder as another receiver. more: further folders to add
        after d (used by Reload)."""
        if getattr(self, "_scanning", False):
            return
        self._scanning = True
        self.status.set("Opening %s \u2026" % d)
        dlg = ScanProgress(self.root, d if not more else "%s   (folder 1 of %d)" % (d, len(more) + 1))
        if add:
            newlib = self.lib.copy_for_adding()
        else:
            newlib = Library()
            newlib.channel = self.lib.channel
            newlib.extra = list(self.lib.extra)
        newlib.rx_user_names = dict(self.settings.get("rx_names") or {})
        more = list(more)

        def work():
            try:
                if add:
                    n = newlib.add_folder(d, progress=lambda *a: self.q.put(("scan_progress", dlg) + a),
                                          cancel=lambda: dlg.cancelled)
                else:
                    n = newlib.scan(d, progress=lambda *a: self.q.put(("scan_progress", dlg) + a),
                                    cancel=lambda: dlg.cancelled)
                for i, x in enumerate(more):
                    if n is None:
                        break
                    # V2.0: the window names the folder being read now, not only the first one
                    self.q.put(("call", lambda x=x, i=i: dlg.sub_lbl.configure(
                        text="%s   (folder %d of %d)" % (x, i + 2, len(more) + 1))))
                    m = newlib.add_folder(x, progress=lambda *a: self.q.put(("scan_progress", dlg) + a),
                                          cancel=lambda: dlg.cancelled)
                    n = None if m is None else n + m
                self.q.put(("scan_done", dlg, d, newlib, n, None))
            except Exception as e:
                self.q.put(("scan_done", dlg, d, newlib, None, str(e)))
        if self.THREADED:
            threading.Thread(target=work, daemon=True).start()
        else:
            work()

    def scan_finished(self, dlg, d, newlib, n, err):
        self._scanning = False
        dlg.close()
        if err:
            messagebox.showerror(PROGRAM, "Could not open %s:\n\n%s" % (d, err), parent=self.root)
            self.status.set("")
            return
        if n is None:
            self.status.set("Opening %s was cancelled." % d)
            return
        added = len(getattr(newlib, "rx_roots", [])) > 1
        self.set_lib(newlib)
        if not added:
            self.goes_cache = {}
        self.survey = None
        rxs = newlib.receivers()
        self.after_open("%d files in %s; %d receiver%s loaded: %s" % (
            n, d, len(rxs), "" if len(rxs) == 1 else "s", ", ".join(r["name"] for r in rxs)),
            prefer=self.cur if added else None)
        if not added:
            self.set_setting("data_folder", d)
        self.path_lbl.configure(text=d if not added else "%d receivers" % len(rxs))

    def open_files(self, files):
        lib = self.lib

        def job(say):
            n = len(files)
            for i, p in enumerate(files):
                say("Indexing file %d of %d" % (i + 1, n))
                lib.add_files([p])
            return n

        def done(n, err):
            if err == "cancelled":
                self.status.set("Opening files was cancelled.")
            elif err:
                messagebox.showerror(PROGRAM, "Could not open the files:\n\n%s" % err, parent=self.root)
            else:
                new = sorted(d for d, ps in lib.files.items() if any(p in files for p in ps))
                self.after_open("%d files opened" % len(files), prefer=new[-1] if new else None)
                self.path_lbl.configure(text=os.path.dirname(files[0]))
        self.run_busy("Opening files", "Opening %d file%s" % (len(files), "" if len(files) == 1 else "s"), job,
                      done)

    def after_open(self, msg, prefer=None):
        self.dates = self.lib.dates()
        for m in self.lib.messages:
            self.log(m)
        if not self.dates:
            messagebox.showwarning(PROGRAM, "No VLF recordings were found.\n\nThe program reads Radio-SkyPipe "
                                   ".spd files, SuperSID files and CSV/TXT files of time and value.", parent=self.root)
            return
        self.date_box.configure(values=[d.isoformat() for d in self.dates])
        names = self.lib.channel_names()
        self.chan_values = ["%d: %s" % (i + 1, n) for i, n in enumerate(names)]
        self.chan_box.configure(values=self.chan_values)
        ch = min(self.lib.channel, len(names) - 1)
        old = getattr(self, "channel_name", None)
        if old and old not in names[ch:ch + 1]:
            # keep showing the same station when receivers are added or renamed (names gain '[receiver]')
            base = re.sub(r"\s*\[[^\]]*\]$", "", old)
            same = [i for i, n in enumerate(names) if n == old] or \
                [i for i, n in enumerate(names) if self.lib.station_base(n) in (old, base)]
            if same:
                ch = same[0]
        self.lib.channel = ch
        self.chan_var.set("%d: %s" % (ch + 1, names[ch]))
        self.channel_name = names[ch]
        self.update_geom()
        self.log("%s; %d days from %s to %s" % (msg, len(self.dates), self.dates[0], self.dates[-1]))
        last = self.settings.get("last_day")
        try:
            d = _dt.date.fromisoformat(last) if last else None
        except ValueError:
            d = None
        if prefer in self.lib.files:
            d = prefer
        if d not in self.lib.files:
            d = self.dates[-1]
            # every day with data is listed, but open on one with a real amount of it (not a few minutes that
            # ran past midnight)
            for x in reversed(self.dates[-5:]):
                span = 0.0
                for k in range(max(1, len(self.lib.all_names))):     # any station will do
                    try:
                        tt = self.lib.day(x, k)[0]
                    except Exception:
                        continue
                    if len(tt) > 1:
                        span = max(span, tt[-1] - tt[0])
                    if span >= 3600:
                        break
                if span >= 3600:
                    d = x
                    break
        # start on a station that has data that day
        try:
            t, v = self.lib.day(d)
            if len(t) < 10:
                for k in range(len(names)):
                    if len(self.lib.day(d, k)[0]) >= 10:
                        self.lib.channel = k
                        self.chan_var.set("%d: %s" % (k + 1, names[k]))
                        self.channel_name = names[k]
                        self.update_geom()
                        break
        except Exception:
            pass
        self.show_date(d)

    def shot_accuracy_test(self):
        """Draw known traces into one of the user's own screenshots (or a made-up chart), read them back
        and report the error - so anyone can check the reading for their own receiver software."""
        a = messagebox.askyesnocancel(PROGRAM, "Screenshot reading accuracy test\n\nKnown traces are drawn into a "
                                      "chart, saved as JPEG, read back and compared.\n\nYes: use one of your own "
                                      "screenshots as the background (its traces are removed first).\nNo: use a "
                                      "made-up chart of each known size.", parent=self.root)
        if a is None:
            return
        cfg = _SHOT_CFG["cfg"]
        if a:
            p = filedialog.askopenfilename(parent=self.root, title="Choose a screenshot",
                                           filetypes=[("Pictures", "*.jpg *.jpeg *.png *.bmp *.gif"), ("All", "*.*")])
            if not p:
                return

            def job(say):
                return shot_accuracy_text(shot_accuracy(template=p, cfg=cfg, trials=3))
        else:
            def job(say):
                out = []
                for sz in list((cfg.get("layouts") or {}).keys()):
                    say(sz)
                    out.append(shot_accuracy_text(shot_accuracy(size=sz, cfg=cfg, trials=2)))
                return ("\n\n" + "-" * 60 + "\n\n").join(out)

        def done(txt, err):
            if err:
                if err != "cancelled":
                    messagebox.showerror(PROGRAM, err, parent=self.root)
                return
            TextWindow(self, "Screenshot reading accuracy", txt)
        self.run_busy("Screenshot accuracy", "Drawing, saving and reading back test charts", job, done)

    def window_picture(self, win):
        """Save a picture (PNG) of a window of the program - for a problem report or your own notes. Kept in the
        folder named by VLF_SCREENSHOT_DIR, else Pictures\\VLF Analyser in your home folder."""
        try:
            from PIL import ImageGrab
        except Exception:
            messagebox.showerror(PROGRAM, "Pictures of windows need the pillow package (pip install pillow).",
                                 parent=self.root)
            return
        try:
            win.update_idletasks()
            win.lift()
            win.update()
            full = ImageGrab.grab(all_screens=False)
            k = full.width / float(win.winfo_screenwidth() or full.width)
            x, y = win.winfo_rootx(), win.winfo_rooty()
            w, h = win.winfo_width(), win.winfo_height()
            box = tuple(int(round(v * k)) for v in (x, y, x + w, y + h))
            if sys.platform.startswith("win"):        # the whole window, with its title bar and menus
                try:
                    import ctypes
                    from ctypes import wintypes
                    hwnd = ctypes.windll.user32.GetParent(win.winfo_id()) or win.winfo_id()
                    r = wintypes.RECT()
                    if ctypes.windll.dwmapi.DwmGetWindowAttribute(hwnd, 9, ctypes.byref(r), ctypes.sizeof(r)) != 0:
                        ctypes.windll.user32.GetWindowRect(hwnd, ctypes.byref(r))
                    if r.right > r.left and r.bottom > r.top:
                        box = tuple(int(round(v * k)) for v in (r.left, r.top, r.right, r.bottom))
                except Exception:
                    pass
            img = full.crop(box)
            d = os.environ.get("VLF_SCREENSHOT_DIR") or os.path.join(os.path.expanduser("~"), "Pictures",
                                                                     "VLF Analyser")
            os.makedirs(d, exist_ok=True)
            name = re.sub(r"[^A-Za-z0-9]+", "_", win.title() if hasattr(win, "title") else "window")[:50].strip("_")
            p = os.path.join(d, "%s_%s.png" % (time.strftime("%Y%m%d_%H%M%S"), name or "window"))
            img.save(p)
            self.status.set("Picture of the window saved: %s" % p)
            self.log("Picture of the window saved: %s" % p)
        except Exception as e:
            messagebox.showerror(PROGRAM, "The picture could not be saved: %s" % e, parent=self.root)

    def set_lib(self, newlib):
        """Replace the loaded recordings. Every background job remembers the generation it started with;
        a result from an older generation is thrown away instead of being shown with the wrong files."""
        self.lib = newlib
        self.lib_gen = getattr(self, "lib_gen", 0) + 1
        un = dict(self.settings.get("rx_names") or {})
        if un and un != getattr(newlib, "rx_user_names", None) and newlib.files:
            newlib.rx_user_names = un
            newlib._kind()

    def jobs_running(self):
        """Names of background jobs still running (main-window job, folder scan, surveys)."""
        out = []
        if getattr(self, "_busy_job", None):
            out.append(self._busy_job)
        if getattr(self, "_scanning", False):
            out.append("opening a folder")
        out += list(getattr(self, "bg_jobs", {}).values())
        return out

    def clear_all(self):
        """Forget every loaded recording (the program stays open)."""
        if self.jobs_running():
            messagebox.showinfo(PROGRAM, "Please wait until the current job has finished (or stop it): %s."
                                % ", ".join(self.jobs_running()), parent=self.root)
            return
        if self.lib.files and not messagebox.askyesno(
                PROGRAM, "Clear all %d loaded days of recordings from the program?\n\n(Your files are not "
                         "changed or deleted - they are only closed here.)" % len(self.lib.files),
                parent=self.root):
            return
        self.set_lib(Library())
        self.dates = []
        self.cur = None
        self.dd = None
        self.survey = None
        self.selected_event = None
        self._drawn_date = None
        self.date_var.set("")
        self.date_box.configure(values=[])
        self.chan_values = []
        self.chan_box.configure(values=[])
        self.chan_var.set("")
        for tv in (self.ev_tree, self.fl_tree):
            tv.delete(*tv.get_children())
        self.fig.clear()
        self.fig.text(0.5, 0.5, "No recordings loaded.\nFile > Open folder or Open files to start.",
                      ha="center", va="center", fontsize=13, color="#666")
        self.canvas.draw()
        self.path_lbl.configure(text="(nothing loaded)")
        for w in list(getattr(self, "linked_windows", [])):
            try:
                w.destroy()
            except Exception:
                pass
        self.log("All loaded recordings cleared.")
        self.status.set("All recordings cleared. Open a folder or files to start again.")

    def show_station_event(self, d, name, t_mark):
        """Show a day in the main window on a given station (of any receiver), with the SID candidate that
        starts nearest t_mark selected and the chart zoomed to it."""
        names = self.lib.channel_names()
        if name in names:
            k = names.index(name)
            self.lib.channel = k
            self.lib.cache = {}
            self.lib.cache_order = []
            self.chan_var.set("%d: %s" % (k + 1, name))
            self.channel_name = name
            self.update_geom()
            self.survey = None

        def then():
            evs = [e for e in self.dd.events if abs(e.start - t_mark) <= 900]
            if evs:
                self.selected_event = min(evs, key=lambda e: abs(e.start - t_mark))
                self.draw()
                self.zoom_event()
            else:
                t0 = day_start(d)
                c = (t_mark - t0) / 3600
                self.ax_main.set_xlim(max(0, c - 2), min(24, c + 2))
                self.draw(self.ax_main.get_xlim())
        self.show_date(d, then=then)

    def set_channel(self):
        try:
            ch = int(self.chan_var.get().split(":")[0]) - 1
        except ValueError:
            ch = 0
        self.lib.channel = ch
        self.lib.cache = {}
        self.lib.cache_order = []
        self.set_setting("channel", ch)
        self.channel_name = self.chan_var.get().split(":", 1)[-1].strip()
        self.set_setting("channel_name", self.channel_name)
        self.update_geom()
        self.survey = None
        if self.cur:
            self.show_date(self.cur)

    # ---------------------------------------------------------------- long jobs
    THREADED = True

    def run_busy(self, title, heading, func, done, total=0, delay_ms=700, note=""):
        """Run func(say) in the background; a 'please wait' window appears if it takes longer than
        delay_ms. say(text) shows what it is doing. done(result, error) is called in the main window
        afterwards (error is None, 'cancelled' or the message). Returns False if another job is running."""
        if getattr(self, "_busy_job", None):
            self.status.set("Still working on: %s \u2013 please wait." % self._busy_job)
            try:
                self.root.bell()
            except Exception:
                pass
            return False
        self._busy_job = heading
        st = {"dlg": None, "n": 0, "name": "", "text": "", "finished": False}
        lib = self.lib

        def on_read(p):
            st["n"] += 1
            st["name"] = p
            if st["dlg"] is not None and st["dlg"].cancelled:
                raise Cancelled()

        def say(text):
            st["text"] = text
            if st["dlg"] is not None and st["dlg"].cancelled:
                raise Cancelled()

        def finish(res, err):
            st["finished"] = True
            lib.on_read = None
            self._busy_job = None
            if st["dlg"] is not None:
                st["dlg"].close()
            self.root.config(cursor="")
            done(res, err)

        def work():
            try:
                res, err = func(say), None
            except Cancelled:
                res, err = None, "cancelled"
            except Exception as e:
                traceback.print_exc()
                res, err = None, str(e) or e.__class__.__name__
            if self.THREADED:
                self.q.put(("call", lambda: finish(res, err)))
            else:
                finish(res, err)

        def tick():
            if st["finished"]:
                return
            if st["dlg"] is None:
                st["dlg"] = BusyWindow(self.root, title, heading, note)
            st["dlg"].show(st["n"], total, st["name"], st["text"])
            self.root.after(250, tick)

        lib.on_read = on_read
        self.status.set(heading + " \u2026")
        try:
            self.root.config(cursor="watch")
        except Exception:
            pass
        if self.THREADED:
            self.root.after(delay_ms, tick)
            threading.Thread(target=work, daemon=True).start()
        else:
            work()
        return True

    def files_needed(self, d):
        """About how many files analysing day d must read (the day and its quiet-day neighbours)."""
        k = int(self.settings.get("qdc_days", 7))
        near = sorted(self.lib.files, key=lambda x: abs((x - d).days))[:2 * k + 2]
        return self.lib.to_read(near)

    # ---------------------------------------------------------------- days
    def show_date(self, d, keep_view=False, then=None):
        """Read and analyse day d in the background (a 'please wait' window appears if it is slow), then
        draw it; then() is called afterwards."""
        if isinstance(d, str):
            d = _dt.date.fromisoformat(d)
        if d is None:
            return
        if getattr(self, "_busy_job", None):
            self.status.set("Still working on: %s \u2013 please wait." % self._busy_job)
            return
        view = self.ax_main.get_xlim() if keep_view and hasattr(self, "ax_main") else None
        g = self.goes_for(d)
        lib, geom, settings = self.lib, self.geom, dict(self.settings)
        gen = self.lib_gen
        need = self.files_needed(d)

        def done(dd, err):
            if gen != self.lib_gen:              # the files were changed while this day was being read
                self.status.set("Analysis of %s dropped: the loaded files changed meanwhile." % d)
                return
            self.show_done(d, dd, err, view, g, then)
        self.run_busy("Analysing %s" % d, "Reading and analysing %s (%s)" % (d.strftime("%d %B %Y"),
                                                                            receiver_kind(lib, d)),
                      lambda say: analyse_day(lib, d, geom, settings, g), done, total=need)

    def show_done(self, d, dd, err, view, g, then=None):
        if err == "cancelled":
            self.status.set("Reading %s was cancelled." % d)
            return
        if err:
            self.log("Analysis of %s failed: %s" % (d, err))
            messagebox.showerror(PROGRAM, "Could not analyse %s:\n\n%s" % (d, err), parent=self.root)
            self.status.set("")
            return
        self.cur = d
        self.date_var.set(d.isoformat())
        self.set_setting("last_day", d.isoformat())
        self.dd = dd
        self.selected_event = None
        self.redraw_all(view)
        try:
            self.note_box.delete("1.0", "end")
            self.note_box.insert("1.0", get_note(self.current_receiver(), d))
            self.fill_interpretation()
            self.root.after(300, self.check_warnings)
        except Exception:
            traceback.print_exc()
        n = len([e for e in self.dd.events if e.score >= 45 or e.flare is not None])
        self.status.set("%s: %d samples, %d SID candidate%s worth a look. %s" % (
            d, len(self.dd.t), n, "" if n == 1 else "s", self.dd.qdc_note))
        if g is None and self.goes_auto.get():
            self.fetch_goes(quiet=True)
        if then is not None:
            try:
                then()
            except Exception:
                traceback.print_exc()

    def goes_for(self, d):
        if self.goes_manual is not None:
            t0 = day_start(d)
            g = GoesDay()
            gm = self.goes_manual
            if len(gm.t):
                m = (gm.t >= t0 - 3600) & (gm.t < t0 + DAY + 3600)
                g.t, g.long = gm.t[m], gm.long[m]
                g.short = gm.short[m] if len(gm.short) == len(gm.t) else np.full(m.sum(), np.nan)
            g.flares = [f for f in gm.flares if t0 - 3600 <= f["peak"] < t0 + DAY + 3600]
            g.source = list(gm.source)
            extra = self.goes_cache.get(d)
            if extra is not None:
                if not len(g.t):
                    g.t, g.long, g.short = extra.t, extra.long, extra.short
                if not g.flares:
                    g.flares = extra.flares
            return g
        return self.goes_cache.get(d)

    def step_day(self, k):
        if not self.dates:
            return
        if self.cur not in self.dates:
            self.show_date(self.dates[-1])
            return
        i = self.dates.index(self.cur) + k
        if 0 <= i < len(self.dates):
            self.show_date(self.dates[i], keep_view=True)

    def ask_date(self):
        s = simpledialog.askstring(PROGRAM, "Date (YYYY-MM-DD):", parent=self.root,
                                   initialvalue=self.cur.isoformat() if self.cur else "")
        if s:
            try:
                d = _dt.date.fromisoformat(s.strip())
            except ValueError:
                messagebox.showerror(PROGRAM, "Please give the date as YYYY-MM-DD.", parent=self.root)
                return
            if d not in self.lib.files:
                near = min(self.dates, key=lambda x: abs((x - d).days)) if self.dates else None
                if near and messagebox.askyesno(PROGRAM, "No data on %s. Show the nearest day, %s?" % (d, near),
                                                parent=self.root):
                    self.show_date(near)
                return
            self.show_date(d)

    # ---------------------------------------------------------------- GOES
    def fetch_goes(self, quiet=False):
        if self.cur is None:
            return
        d = self.cur
        if self.busy:
            return
        self.busy = True
        self.status.set("Getting GOES X-ray data for %s \u2026" % d)

        settings = dict(self.settings)          # the job works on its own copy of the settings

        def work():
            try:
                g = get_goes_day(d, settings)
                self.q.put(("goes", d, g, quiet))
            except Exception as e:
                self.q.put(("goes_err", d, str(e), quiet))
        threading.Thread(target=work, daemon=True).start()

    def poll(self):
        try:
            while True:
                item = self.q.get_nowait()
                kind = item[0]
                if kind == "goes":
                    _, d, g, quiet = item
                    self.busy = False
                    self.goes_cache[d] = g
                    for s in g.source:
                        self.log("GOES %s: %s" % (d, s))
                    for e in g.errors:
                        self.log("GOES %s: %s" % (d, e))
                    if d == self.cur:
                        gg = self.goes_for(d)
                        match_goes(self.dd, gg, self.settings)
                        self.dd.goes = gg
                        self.redraw_all(self.ax_main.get_xlim() if hasattr(self, "ax_main") else None)
                        nf = len(g.flares)
                        if g.ok():
                            self.status.set("GOES for %s: %d flares; X-ray curve %s. %s" % (
                                d, nf, "loaded" if len(g.t) else "not available",
                                "" if len(g.t) or netcdf_available() else
                                "(GOES > Install h5py gives the curve for any date.)"))
                        else:
                            self.status.set("No GOES data could be found for %s (see Messages)." % d)
                            if not quiet:
                                messagebox.showwarning(PROGRAM, "No GOES data could be downloaded for %s.\n\n%s" % (
                                    d, "\n".join(g.errors[-4:])), parent=self.root)
                    if self.cur != d and self.cur not in self.goes_cache and self.goes_auto.get():
                        self.fetch_goes(quiet=True)
                elif kind == "goes_err":
                    _, d, err, quiet = item
                    self.busy = False
                    self.log("GOES %s failed: %s" % (d, err))
                    if not quiet:
                        messagebox.showwarning(PROGRAM, "GOES download failed:\n\n%s" % err, parent=self.root)
                elif kind == "scan_progress":
                    item[1].set_progress(*item[2:])
                elif kind == "scan_done":
                    self.scan_finished(*item[1:])
                elif kind == "call":
                    item[1]()
        except queue.Empty:
            pass
        self.root.after(150, self.poll)

    def load_goes_file(self):
        fs = filedialog.askopenfilenames(parent=self.root, title="GOES X-ray file(s)",
                                         filetypes=[("GOES files", "*.nc *.json *.csv *.txt"), ("All files", "*.*")])
        if not fs:
            return
        g = GoesDay()
        for p in fs:
            try:
                x = read_goes_file(p)
            except Exception as e:
                messagebox.showerror(PROGRAM, "%s could not be read:\n\n%s" % (os.path.basename(p), e),
                                     parent=self.root)
                continue
            if len(x.t):
                g.t = np.concatenate([g.t, x.t])
                g.long = np.concatenate([g.long, x.long])
                g.short = np.concatenate([g.short, x.short if len(x.short) == len(x.t) else np.full(len(x.t), np.nan)])
            g.flares += x.flares
            g.catalogue = getattr(g, "catalogue", False) or getattr(x, "catalogue", False)
            g.source += x.source
        o = np.argsort(g.t)
        g.t, g.long, g.short = g.t[o], g.long[o], g.short[o]
        g.flares.sort(key=lambda f: f["peak"])
        self.goes_manual = g
        self.log("GOES file(s) loaded: %s (%d flares, %d flux points)" % (", ".join(os.path.basename(p) for p in fs),
                                                                       len(g.flares), len(g.t)))
        if self.cur:
            self.show_date(self.cur, keep_view=True)

    def clear_goes_file(self):
        self.goes_manual = None
        if self.cur:
            self.show_date(self.cur, keep_view=True)

    def goes_about(self):
        TextWindow(self, "Where GOES data comes from", GOES_ABOUT + "\n\nThis computer: %s" % (
            "h5py / netCDF4 is installed - NOAA science files can be read for any date." if netcdf_available() else
            "h5py is NOT installed - past flare lists come from the HEK, and the X-ray curve only for the "
            "last 7 days. Use GOES > Install h5py."))

    def install_h5py(self):
        if netcdf_available():
            messagebox.showinfo(PROGRAM, "h5py (or netCDF4) is already installed.", parent=self.root)
            return
        if not messagebox.askyesno(PROGRAM, "Install h5py now with\n\n  %s -m pip install h5py\n\n(needs the internet; "
                                   "it takes a minute)?" % os.path.basename(sys.executable), parent=self.root):
            return
        self.status.set("Installing h5py \u2026")

        def work():
            import subprocess
            exe = sys.executable
            if exe.lower().endswith("pythonw.exe"):
                exe = exe[:-5] + ".exe"
            try:
                r = subprocess.run([exe, "-m", "pip", "install", "h5py"], capture_output=True, text=True,
                                   timeout=600, creationflags=0x08000000 if sys.platform.startswith("win") else 0)
                out = (r.stdout or "")[-1500:] + (r.stderr or "")[-1500:]
                ok = r.returncode == 0
            except Exception as e:
                ok, out = False, str(e)
            self.q.put(("call", lambda: self.after_install(ok, out)))
        threading.Thread(target=work, daemon=True).start()

    def after_install(self, ok, out):
        self.log(out)
        if ok:
            messagebox.showinfo(PROGRAM, "h5py was installed. Please close and start %s again so it is used." %
                                PROGRAM, parent=self.root)
        else:
            messagebox.showerror(PROGRAM, "h5py could not be installed:\n\n%s\n\nIn GNU Radio's radioconda you can "
                                 "instead run in the radioconda prompt:  conda install h5py" % out[-800:],
                                 parent=self.root)
        self.status.set("")

    # ---------------------------------------------------------------- drawing
    def redraw_all(self, view=None):
        self.fill_tables()
        self.draw(view)

    def visible_events(self):
        if self.dd is None:
            return []
        if self.show_unlikely.get():
            return self.dd.events
        return [e for e in self.dd.events if e.score >= 45 or e.flare is not None]

    def draw(self, view=None):
        dd = self.dd
        if dd is None:
            return
        if view is None and hasattr(self, "ax_main"):
            try:
                view = self.ax_main.get_xlim() if getattr(self, "_drawn_date", None) == dd.date else None
            except Exception:
                view = None
        self.fig.clear()
        self.ax_main, self.ax_mid, self.ax_goes = draw_day(self.fig, dd, self.geom, self.settings, {
            "raw": self.show_raw.get(), "qdc": self.show_qdc.get(), "terms": self.show_terms.get(),
            "events": self.visible_events(), "selected": self.selected_event, "mode": self.lower_panel.get()})
        self.ax_main.set_xlim(*(view if view else (0, 24)))
        self._drawn_date = dd.date
        self.canvas.draw()          # draw now (not 'when idle'), so the chart appears even when the PC is busy
        try:
            self.root.update_idletasks()
        except Exception:
            pass

    def current_receiver(self):
        return self.lib.station_receiver(self.channel_name) if self.channel_name else ""

    def save_note(self):
        if not self.cur:
            return
        rx = self.current_receiver()
        try:
            set_note(rx, self.cur, self.note_box.get("1.0", "end"))
            self.status.set("Logbook note saved for %s, %s." % (rx or "this receiver", self.cur))
        except Exception as e:
            messagebox.showerror(PROGRAM, "The note could not be saved: %s" % e, parent=self.root)
            return
        if self.dd is not None:
            self.fill_interpretation()

    def fill_interpretation(self):
        dd = self.dd
        if dd is None:
            return
        note = get_note(self.current_receiver(), dd.date)
        self.interp_txt.set(interp_parts(interpret_day(dd, self.geom, self.settings, note),
                                         getattr(dd, "warnings", [])))

    def check_warnings(self):
        """Pop up the serious data warnings of the day shown (once per station and day in a session)."""
        dd = self.dd
        if dd is None or not self.warn_popup.get():
            return
        hi = [w for w in getattr(dd, "warnings", []) if w[0] == "high"]
        key = (dd.date, self.channel_name)
        if hi and key not in self._warned:
            self._warned.add(key)
            DataWarningWindow(self, "%s \u2013 %s" % (dd.date.strftime("%d %B %Y"), self.channel_name or "station"),
                              dd.warnings)

    def offer_feedback_after_crash(self):
        a = messagebox.askyesnocancel(
            PROGRAM, "The last time %s ran it did not close normally (%s).\n\nWould you like to send a problem "
            "report to the author? The form opens with the session log included; nothing is sent until you "
            "choose to send it.\n\nYes: open the feedback form.  No: not now.  Cancel: don't ask me again." % (
                PROGRAM, SESSION.get("prev_abnormal")), parent=self.root)
        if a is None:
            self.set_setting("feedback_after_crash", False)
        elif a:
            FeedbackDialog(self, kind="problem", with_log=True)

    def fill_tables(self):
        dd = self.dd
        for tv in (self.ev_tree, self.fl_tree):
            tv.delete(*tv.get_children())
        if dd is None:
            return
        self.ev_items = {}
        for i, ev in enumerate(self.visible_events()):
            iid = self.ev_tree.insert("", "end", values=ev.as_row())
            self.ev_items[iid] = ev
        for r in dd.flare_response:
            f = r["flare"]
            sid = r["sid"]
            self.fl_tree.insert("", "end", values=(
                f["cls"], fmt_hm(f.get("begin")), fmt_hm(f["peak"]), fmt_hm(f.get("end")), "%.0f%%" % (100 * r["daylight"]),
                "%+.4f" % r["change"], "%.1f" % r["z"] if np.isfinite(r["z"]) else "-",
                ("yes" if r["seen"] else "no") if r["daylight"] >= 0.5 else "path dark",
                ("%s (score %.0f)" % (sid.verdict, sid.score)) if sid else ""))
        # day statistics
        s = day_summary(dd)
        st = self.geom.sun_times(dd.date)
        parts = [("Day statistics \u2013 %s\n" % dd.date, "h")]
        parts.append("Samples: %d (coverage %.0f%% of the day, every %.1f s)\n" % (
            len(dd.t), 100 * s["coverage"], dd.quality.get("median_dt", np.nan)))
        if np.isfinite(s.get("mean", np.nan)):
            parts.append("Mean %.4f V;  median with the whole path in daylight %.4f V;  at night %.4f V;  "
                         "day/night ratio %.3f\n" % (s["mean"], s["day_med"], s["night_med"], s["ratio"]))
            parts.append("Short-term noise (1-minute steps): day %.5f V, night %.5f V\n" % (
                s.get("day_noise", np.nan), s.get("night_noise", np.nan)))
        for k in ("Rx", "Tx", "Mid"):
            r, ss, alld, alln = st[k]
            parts.append("%s sunrise %s, sunset %s UT%s\n" % (
                {"Rx": "Receiver", "Tx": "Transmitter", "Mid": "Path middle"}[k], fmt_hm(r), fmt_hm(ss),
                " (sun up all day)" if alld else " (sun down all day)" if alln else ""))
        a, b = st["path_full_day"]
        parts.append("Whole path in daylight %s \u2013 %s UT\n" % (fmt_hm(a), fmt_hm(b)))
        parts.append(dd.qdc_note + "\n")
        ev = [e for e in dd.events if e.score >= 45 or e.flare is not None]
        parts.append(("\nSID candidates: %d worth a look (%d with a GOES flare, %d likely, %d possible); %d other "
                      "changes judged unlikely.\n" % (len(ev), sum(1 for e in ev if e.verdict.startswith("SID")),
                                                      sum(1 for e in ev if e.verdict.startswith("Likely")),
                                                      sum(1 for e in ev if e.verdict.startswith("Possible")),
                                                      len(dd.events) - len(ev)), "b"))
        for e in ev:
            parts.append("  %s\u2013%s UT peak %s: %s, score %.0f, change %+.4f %s%s, rise %.0f min, fall "
                         "%.0f min%s. %s\n" % (fmt_hm(e.start), fmt_hm(e.end), fmt_hm(e.peak), e.verdict, e.score,
                                               e.amp, dd.units, (" (%+.2f dB)" % e.amp_db) if np.isfinite(e.amp_db)
                                               else "", e.rise_min, e.decay_min,
                                               ", decay time %.0f min" % e.tau_min if np.isfinite(e.tau_min) else "",
                                               e.goes_text))
            if e.notes:
                parts.append(("      notes: %s\n" % "; ".join(e.notes), "grey"))
        if dd.goes is not None and dd.flare_response:
            fr = dd.flare_response
            lit = [r for r in fr if r["daylight"] >= 0.5]
            seen = [r for r in lit if r["seen"]]
            parts.append(("\nGOES: %d flares today, %d while the path was lit; a VLF change (|z| \u2265 3) was seen at "
                          "%d of them.\n" % (len(fr), len(lit), len(seen)), "b"))
        self.stats_txt.set(parts)
        q = [("Data quality \u2013 %s\n" % dd.date, "h")]
        msgs = dd.quality.get("messages", [])
        q += [m + "\n" for m in msgs] if msgs else ["No problems found.\n"]
        self.qual_txt.set(q)
        try:
            self.fill_interpretation()
        except Exception:
            traceback.print_exc()

    # ---------------------------------------------------------------- zoom / mouse
    def full_day(self):
        if hasattr(self, "ax_main"):
            self.ax_main.set_xlim(0, 24)
            self.canvas.draw()

    def zoom(self, f, centre=None):
        if not hasattr(self, "ax_main"):
            return
        a, b = self.ax_main.get_xlim()
        c = (a + b) / 2 if centre is None else centre
        w = (b - a) * f
        w = min(max(w, 5 / 60.0), 24)
        a, b = c - (c - a) * w / (b - a), c + (b - c) * w / (b - a)
        if a < 0:
            a, b = 0, w
        if b > 24:
            a, b = 24 - w, 24
        self.ax_main.set_xlim(a, b)
        self.canvas.draw()

    def zoom_daylight(self):
        if self.dd is None:
            return
        h = (self.dd.tb - day_start(self.dd.date)) / 3600
        lit = np.where(self.dd.dlit > 0)[0]
        if len(lit):
            self.ax_main.set_xlim(max(0, h[lit[0]] - 0.5), min(24, h[lit[-1]] + 0.5))
            self.canvas.draw()

    def zoom_event(self):
        ev = self.selected_event
        if ev is None:
            return
        t0 = day_start(self.dd.date)
        a, b = (ev.start - t0) / 3600, (ev.end - t0) / 3600
        pad = max(0.4, (b - a) * 0.8)
        self.ax_main.set_xlim(max(0, a - pad), min(24, b + pad))
        self.draw(self.ax_main.get_xlim())

    def on_scroll(self, e):
        if e.inaxes is None or e.xdata is None:
            return
        self.zoom(0.7 if e.button == "up" else 1 / 0.7, e.xdata)

    def on_click(self, e):
        if e.dblclick:
            self.full_day()
            return
        if e.inaxes is None or e.xdata is None or self.dd is None or self.toolbar.mode:
            return
        t = day_start(self.dd.date) + e.xdata * 3600
        for iid, ev in getattr(self, "ev_items", {}).items():
            if ev.start <= t <= ev.end:
                self.ev_tree.selection_set(iid)
                self.ev_tree.see(iid)
                self.nb.select(0)
                return

    def on_motion(self, e):
        if e.inaxes is None or e.xdata is None or self.dd is None:
            self.cursor_lbl.configure(text="")
            return
        t = day_start(self.dd.date) + e.xdata * 3600
        i = int(np.clip((t - self.dd.tb[0]) / float(self.settings["bin_s"]) + 0.5, 0, len(self.dd.tb) - 1))
        sza = solar_zenith(t, *self.geom.mid)
        txt = "%s UT   signal %.4f V   residual %+.4f V   z %+.1f   path lit %.0f%%   sun at path middle %.1f\u00b0 " \
              "below zenith" % (fmt_hm(t), self.dd.vb[i], self.dd.resid[i] if self.dd.resid is not None else np.nan,
                                self.dd.z[i] if self.dd.z is not None else np.nan, 100 * self.dd.daylight[i], sza)
        self.cursor_lbl.configure(text=txt)

    def on_event_select(self, e=None):
        sel = self.ev_tree.selection()
        if not sel:
            return
        self.selected_event = self.ev_items.get(sel[0])
        self.draw(self.ax_main.get_xlim())

    def on_flare_dclick(self, e=None):
        sel = self.fl_tree.selection()
        if not sel or self.dd is None:
            return
        idx = self.fl_tree.index(sel[0])
        r = self.dd.flare_response[idx]
        t0 = day_start(self.dd.date)
        x = (r["flare"]["peak"] - t0) / 3600
        self.ax_main.set_xlim(max(0, x - 1.5), min(24, x + 2))
        self.canvas.draw()

    # ---------------------------------------------------------------- saving
    def save_day_csv(self):
        if self.dd is None:
            return
        rows = ((fmt_dt(t), "%.6f" % v) for t, v in zip(self.dd.t, self.dd.v))
        p = save_rows_csv(self.root, "Save samples", ["time_UT", "signal"], rows,
                          "VLF_%s_samples %s.csv" % (self.dd.date.isoformat(), date_tag()))
        if p:
            self.log("Saved %s" % p)

    def save_day_analysis_csv(self):
        dd = self.dd
        if dd is None:
            return
        rows = []
        for i in range(len(dd.tb)):
            rows.append([fmt_dt(dd.tb[i]), "%.6f" % dd.vb[i], "%.6f" % dd.vclean[i], "%.6f" % dd.qdc[i],
                         "%.6f" % dd.resid[i], "%.3f" % dd.z[i], "%.3f" % dd.daylight[i], "%.3f" % dd.dlit[i]])
        p = save_rows_csv(self.root, "Save analysis", ["time_UT", "signal", "signal_clean", "quiet_day_curve",
                                                       "residual", "z", "path_lit_ground", "path_lit_80km"], rows,
                          "VLF_%s_analysis %s.csv" % (dd.date.isoformat(), date_tag()))
        if p:
            self.log("Saved %s" % p)

    def save_events_csv(self):
        if self.dd is None:
            return
        hdr = ["start_UT", "peak", "end", "rise_min", "fall_min", "change_V", "change_dB", "S/N", "score", "verdict",
               "importance", "definiteness", "GOES"]
        p = save_rows_csv(self.root, "Save SID candidates", hdr, [e.as_row() for e in self.dd.events],
                          "VLF_%s_SIDs %s.csv" % (self.dd.date.isoformat(), date_tag()))
        if p:
            self.log("Saved %s" % p)

    def save_flares_csv(self):
        if self.dd is None or not self.dd.flare_response:
            messagebox.showinfo(PROGRAM, "No GOES flares for this day yet (GOES > Get GOES data).", parent=self.root)
            return
        rows = [[r["flare"]["cls"], fmt_dt(r["flare"].get("begin")), fmt_dt(r["flare"]["peak"]),
                 fmt_dt(r["flare"].get("end")), "%.2f" % r["daylight"], "%.5f" % r["change"], "%.2f" % r["z"],
                 r["seen"], r["sid"].verdict if r["sid"] else ""] for r in self.dd.flare_response]
        p = save_rows_csv(self.root, "Save flares", ["class", "begin", "peak", "end", "path_lit", "vlf_change_V", "z",
                                                     "response_seen", "sid"], rows,
                          "VLF_%s_flares %s.csv" % (self.dd.date.isoformat(), date_tag()))
        if p:
            self.log("Saved %s" % p)

    def save_chart(self):
        p = filedialog.asksaveasfilename(parent=self.root, defaultextension=".png",
                                         initialfile="VLF_%s %s.png" % (self.cur.isoformat() if self.cur else "chart",
                                                                        date_tag()),
                                         filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if p:
            self.fig.savefig(p, dpi=150)
            write_provenance_for(self, p, "main chart")
            self.log("Saved %s" % p)

    def save_sid_report(self):
        src = self.survey["events"] if self.survey else [(self.dd.date, e) for e in (self.dd.events if self.dd else [])]
        rows = []
        for d, e in src:
            if e.score < 45 and e.flare is None:
                continue
            rows.append([d.strftime("%Y-%m-%d"), utc_dt(e.start).strftime("%H%M"), utc_dt(e.peak).strftime("%H%M"),
                         utc_dt(e.end).strftime("%H%M"), e.importance, e.definiteness, self.tx()[0],
                         "%.2f" % self.tx()[1], e.verdict, e.flare["cls"] if e.flare else ""])
        if not rows:
            messagebox.showinfo(PROGRAM, "No SID candidates to list (run a many-day survey or open a day first).",
                                parent=self.root)
            return
        p = save_rows_csv(self.root, "SID event list", ["date", "start_UT", "max_UT", "end_UT", "importance",
                                                        "definiteness", "station", "kHz", "verdict", "GOES_class"],
                          rows, "SID event list %s.csv" % date_tag())
        if p:
            self.log("Saved %s" % p)

    # ---------------------------------------------------------------- live
    def toggle_live(self):
        self.live = self.live_var.get()
        if self.live:
            self.log("Live view on: the folder is re-read every minute and today's chart redrawn.")
            self.live_tick()

    def live_tick(self):
        """Re-read the folder in the background (no window) and show today."""
        if not self.live:
            return
        if self.lib.root and not getattr(self, "_scanning", False):
            self._scanning = True
            root = self.lib.root
            others = [r for r in getattr(self.lib, "rx_roots", []) if r != root]
            newlib = Library()
            newlib.channel = self.lib.channel
            newlib.extra = list(self.lib.extra)
            newlib.rx_user_names = dict(self.settings.get("rx_names") or {})

            def work():
                try:
                    newlib.scan(root)
                    for r in others:              # every receiver loaded is followed
                        newlib.add_folder(r)
                    self.q.put(("call", lambda: self.live_done(newlib)))
                except Exception as e:
                    self.q.put(("call", lambda: self.live_done(None, str(e))))
            threading.Thread(target=work, daemon=True).start()
        self.root.after(60000, self.live_tick)

    def live_done(self, newlib, err=None):
        self._scanning = False
        if newlib is None:
            self.log("Live view: %s" % err)
            return
        if getattr(self, "_busy_job", None) or getattr(self, "bg_jobs", {}):
            self.log("Live view: new files found; the view is updated when the current job has finished.")
            self.root.after(5000, lambda: self.live_done(newlib))
            self._scanning = True                 # no second folder scan meanwhile
            return
        try:
            self.set_lib(newlib)
            self.dates = self.lib.dates()
            self.date_box.configure(values=[d.isoformat() for d in self.dates])
            today = _dt.datetime.now(_dt.timezone.utc).date()
            d = today if today in self.lib.files else (self.dates[-1] if self.dates else None)
            if d is not None:
                self.goes_cache.pop(d, None)
                self.show_date(d, keep_view=True)
        except Exception as e:
            self.log("Live view: %s" % e)

    # ---------------------------------------------------------------- misc
    def open_flarestats(self, tab=0):
        if not self.survey:
            if messagebox.askyesno(PROGRAM, "Flare statistics need a many-day survey first.\n\nOpen the survey window "
                                   "now?", parent=self.root):
                SurveyWindow(self)
            return
        FlareStatsWindow(self, tab)

    def quick_guide(self):
        TextWindow(self, "Getting started", GETTING_STARTED)

    def about(self):
        TextWindow(self, "About %s" % PROGRAM, ABOUT_TEXT % (PROGRAM, VERSION, VERSION_DATE, AUTHOR, COPYRIGHT,
                                                              sys.version.split()[0], np.__version__,
                                                              matplotlib.__version__,
                                                              netcdf_available() or "not installed"))



# ===========================================================================
# Windows
# ===========================================================================
class TextWindow(tk.Toplevel):
    def __init__(self, app, title, text):
        tk.Toplevel.__init__(self, app.root)
        self.title(title)
        self.geometry("820x640")
        st = ScrolledText(self, 30)
        st.pack(fill="both", expand=True, padx=6, pady=6)
        parts = []
        for line in text.strip("\n").split("\n"):
            if line.startswith(("## ", "### ")):
                parts.append((line.lstrip("#").strip() + "\n", "h"))
            else:
                parts.append(line + "\n")
        st.set(parts)
        ttk.Button(self, text="Close", command=self.destroy).pack(pady=4)


def date_range_picker(parent, app, default_days=30):
    fr = ttk.Frame(parent)
    vals = [d.isoformat() for d in app.dates]
    # V2.0: the range ends on the day being looked at (not the last day recorded)
    cur = getattr(app, "cur", None)
    end_i = len(vals) - 1
    if hasattr(cur, "isoformat") and cur.isoformat() in vals:
        end_i = vals.index(cur.isoformat())
    a = tk.StringVar(value=vals[max(0, end_i + 1 - default_days)] if vals else "")
    b = tk.StringVar(value=vals[end_i] if vals else "")
    ttk.Label(fr, text="From").pack(side="left")
    ttk.Combobox(fr, textvariable=a, values=vals, width=11).pack(side="left", padx=2)
    ttk.Label(fr, text="to").pack(side="left")
    ttk.Combobox(fr, textvariable=b, values=vals, width=11).pack(side="left", padx=2)

    def quick(n):
        if not vals:
            return
        if n == 0:
            a.set(vals[0])
        else:
            end = _dt.date.fromisoformat(b.get() or vals[-1])
            st = end - _dt.timedelta(days=n - 1)
            cands = [v for v in vals if v >= st.isoformat()]
            a.set(cands[0] if cands else vals[0])
    for n, lab in ((7, "week"), (31, "month"), (92, "3 months"), (366, "year"), (0, "all")):
        ttk.Button(fr, text=lab, width=len(lab) + 1, command=lambda n=n: quick(n)).pack(side="left", padx=1)

    def get():
        try:
            d0 = _dt.date.fromisoformat(a.get())
            d1 = _dt.date.fromisoformat(b.get())
        except ValueError:
            return []
        if d1 < d0:
            d0, d1 = d1, d0
        return [d for d in app.dates if d0 <= d <= d1]
    fr.get = get
    fr.a, fr.b = a, b
    return fr


class ChartWindow(tk.Toplevel):
    """A window with controls on top, a chart and a findings panel."""

    def __init__(self, app, title, size="1250x860", findings=True, figsize=(11, 6)):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("%s \u2013 %s" % (title, PROGRAM))
        self.geometry(size)
        self.ctrl = ttk.Frame(self, padding=6)
        self.ctrl.pack(side="top", fill="x")
        pw = ttk.PanedWindow(self, orient="vertical")
        self.pw = pw
        top = ttk.Frame(pw)
        self.fig = Figure(figsize=figsize, dpi=96, facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=top)
        tb = NavigationToolbar2Tk(self.canvas, top, pack_toolbar=False)
        tb.update()
        tb.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        pw.add(top, weight=3)
        if findings:
            self.find = ScrolledText(pw, 9)
            pw.add(self.find, weight=1)
        bf = ttk.Frame(self, padding=4)
        bf.pack(side="bottom", fill="x")
        pw.pack(fill="both", expand=True)          # after the buttons, so the buttons always show
        self.btns = bf
        ttk.Button(bf, text="Save picture\u2026", command=self.save_pic).pack(side="right")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right", padx=4)
        self.base_title = title
        try:
            self.lift()
            self.after(300, self.lift)
        except tk.TclError:
            pass

    def save_pic(self):
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".png",
                                         initialfile="%s %s.png" % (self.base_title, date_tag()),
                                         filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if p:
            self.fig.savefig(p, dpi=150)
            write_provenance_for(self, p, "chart")

    def error(self, e):
        traceback.print_exc()
        if hasattr(self, "find"):
            self.find.set([("Error\n", "h"), str(e) + "\n\n" + traceback.format_exc()[-1500:]])


# ---------------------------------------------------------------------------
PERIOD_TICKS = [(10, "10 s"), (30, "30 s"), (60, "1 min"), (120, "2 min"), (300, "5 min"), (600, "10 min"),
                (900, "15 min"), (1800, "30 min"), (3600, "1 h"), (7200, "2 h"), (3 * 3600, "3 h"),
                (6 * 3600, "6 h"), (12 * 3600, "12 h"), (DAY, "1 day"), (2 * DAY, "2 d"), (7 * DAY, "1 week"),
                (14 * DAY, "2 weeks"), (27.27 * DAY, "27 d"), (60 * DAY, "2 months")]


def period_axis(ax, fmin, fmax):
    top = ax.secondary_xaxis("top")
    ticks = [(1.0 / p, lab) for p, lab in PERIOD_TICKS if fmin <= 1.0 / p <= fmax]
    top.set_xticks([t for t, _ in ticks])
    top.set_xticklabels([l for _, l in ticks], fontsize=7.5)
    top.set_xlabel("Period (how long one repeat takes)", fontsize=8)
    return top


class FFTWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Time series and FFT", figsize=(11, 6.5))
        c = self.ctrl
        r1 = ttk.Frame(c)
        r1.pack(fill="x")
        self.src = tk.StringVar(value="The part of the day on the main chart now")
        ttk.Label(r1, text="Data:").pack(side="left")
        ttk.Combobox(r1, textvariable=self.src, width=40, state="readonly",
                     values=["The part of the day on the main chart now", "The whole day", "Several days"]
                     ).pack(side="left", padx=3)
        self.rng = date_range_picker(r1, app, 7)
        self.rng.pack(side="left", padx=6)
        r2 = ttk.Frame(c)
        r2.pack(fill="x", pady=3)
        self.val = tk.StringVar(value="1-minute averages (transmitter-off removed)")
        ttk.Label(r2, text="Values:").pack(side="left")
        ttk.Combobox(r2, textvariable=self.val, width=40, state="readonly",
                     values=["Every sample", "1-minute averages (transmitter-off removed)",
                             "Residual (signal minus quiet-day curve)", "GOES X-ray flux (log10, needs GOES data)"]
                     ).pack(side="left", padx=3)
        self.det = tk.StringVar(value="linear")
        ttk.Label(r2, text="Remove first:").pack(side="left", padx=(8, 0))
        ttk.Combobox(r2, textvariable=self.det, width=26, state="readonly",
                     values=["none", "mean", "linear", "high-pass (changes slower than 3 h)"]).pack(side="left")
        self.win = tk.StringVar(value="Hann")
        ttk.Label(r2, text="Window:").pack(side="left", padx=(8, 0))
        ttk.Combobox(r2, textvariable=self.win, width=16, state="readonly", values=list(WINDOWS)).pack(side="left")
        self.seg = tk.StringVar(value="1")
        ttk.Label(r2, text="Averaged segments (Welch):").pack(side="left", padx=(8, 0))
        ttk.Combobox(r2, textvariable=self.seg, width=4, state="readonly",
                     values=["1", "2", "4", "8", "16", "32"]).pack(side="left")
        r3 = ttk.Frame(c)
        r3.pack(fill="x")
        self.meth = tk.StringVar(value="FFT")
        ttk.Radiobutton(r3, text="FFT", variable=self.meth, value="FFT").pack(side="left")
        ttk.Radiobutton(r3, text="Lomb-Scargle (for data with gaps)", variable=self.meth, value="LS").pack(side="left")
        self.logy = tk.BooleanVar(value=True)
        self.logx = tk.BooleanVar(value=True)
        ttk.Checkbutton(r3, text="log power", variable=self.logy).pack(side="left", padx=8)
        ttk.Checkbutton(r3, text="log frequency", variable=self.logx).pack(side="left")
        ttk.Button(r3, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=12)
        ttk.Button(self.btns, text="Save spectrum (CSV)\u2026", command=self.save_spec).pack(side="left")
        ttk.Button(self.btns, text="Save time series (CSV)\u2026", command=self.save_series).pack(side="left", padx=4)
        self.res = None
        self.after(100, self.run)

    def get_data(self):
        app = self.app
        src = self.src.get()
        val = self.val.get()
        if src.startswith("Several"):
            dates = self.rng.get()
        else:
            dates = [app.cur] if app.cur else []
        if not dates:
            raise ValueError("No data: open a folder first.")
        T, V = [], []
        qdc = None
        for d in dates:
            if val.startswith("Every"):
                t, v = app.lib.day(d)
                t, v = t.copy(), v.astype(float).copy()
                lim = clip_of(app.lib, app.settings)
                if lim:
                    v[v >= lim] = np.nan
            elif val.startswith("GOES"):
                g = app.goes_for(d) if d != app.cur or app.dd is None else app.dd.goes
                if g is None or not len(g.t):
                    g = get_goes_day(d, app.settings)
                    app.goes_cache[d] = g
                if not len(g.t):
                    raise ValueError("No GOES X-ray curve for %s (GOES > Install h5py, or a date in the last week)." % d)
                t, v = g.t, np.log10(g.long)
            else:
                dd = app.dd if (app.dd is not None and app.dd.date == d) else analyse_day(app.lib, d, app.geom,
                                                                                          app.settings)
                t = dd.tb
                v = dd.vclean if val.startswith("1-minute") else dd.resid
            T.append(t)
            V.append(v)
        t = np.concatenate(T)
        v = np.concatenate(V)
        if src.startswith("The part") and app.cur and hasattr(app, "ax_main"):
            a, b = app.ax_main.get_xlim()
            t0 = day_start(app.cur)
            m = (t >= t0 + a * 3600) & (t <= t0 + b * 3600)
            t, v = t[m], v[m]
        g = np.isfinite(v)
        return t[g], v[g], dates

    def run(self):
        try:
            t, v, dates = self.get_data()
            det = self.det.get()
            step = float(np.median(np.diff(t))) if len(t) > 2 else 60.0
            if self.val.get().startswith("Every"):
                step = max(step, 1.0)
            grid, y, step, gaps = prepare_series(t, v, step, det.split(" ")[0] if not det.startswith("high") else det)
            dur = grid[-1] - grid[0] + step
            if self.meth.get() == "LS":
                tt = t - t[0]
                yy = v - np.polyval(np.polyfit(tt, v, 1), tt) if det == "linear" else v - np.mean(v)
                nf = min(4000, len(t) // 2)
                f = np.logspace(np.log10(1.0 / dur), np.log10(0.5 / step), nf)
                if len(tt) > 20000:     # keep it quick
                    k = len(tt) // 20000 + 1
                    tt, yy = tt[::k], yy[::k]
                P = lomb_scargle(tt, yy, f)
                navg = 1
                unit = "normalised power"
            else:
                f, P, navg, L = fft_spectrum(y, step, self.win.get(), int(self.seg.get()))
                unit = "power density (units\u00b2/Hz)"
            lines, rows = spectral_findings(f, P, step, navg, len(y), dur, window=self.win.get(),
                                            segments=1 if self.meth.get() == "LS" else int(self.seg.get()),
                                            method="LS" if self.meth.get() == "LS" else "FFT")
            self.res = (f, P, grid, y, rows)
            self.fig.clear()
            a1 = self.fig.add_subplot(211)
            a2 = self.fig.add_subplot(212)
            if dur <= 2 * DAY:
                x = (grid - day_start(to_date(grid[0]))) / 3600
                a1.plot(x, y, color=COL["sig"], lw=0.7)
                a1.xaxis.set_major_formatter(FuncFormatter(hm_formatter))
                a1.set_xlabel("Time (UT)", fontsize=8)
            else:
                a1.plot([utc_dt(x) for x in grid], y, color=COL["sig"], lw=0.5)
                a1.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
            a1.set_title("%s \u2013 %s, %s removed, %s" % (self.val.get(), (dates[0].isoformat() if len(dates) == 1 else
                                                                            "%s to %s" % (dates[0], dates[-1])),
                                                        det, period_words(dur)), fontsize=10)
            a1.grid(True, color="#e5e5e5")
            a1.tick_params(labelsize=8)
            a2.plot(f, P, color=COL["res"], lw=0.8)
            if self.logy.get():
                a2.set_yscale("log")
            if self.logx.get():
                a2.set_xscale("log")
            for r in rows:
                if r["fap"] < 0.01:
                    a2.annotate(period_words(r["period_s"]), xy=(r["freq_hz"], P[np.argmin(abs(f - r["freq_hz"]))]),
                                xytext=(0, 8), textcoords="offset points", fontsize=7.5, ha="center", color="#c0392b",
                                arrowprops=dict(arrowstyle="-", color="#c0392b", lw=0.5))
            a2.set_xlabel("Frequency (Hz) \u2013 how often a change repeats", fontsize=8)
            a2.set_ylabel(unit, fontsize=8)
            a2.grid(True, which="both", color="#eee")
            a2.tick_params(labelsize=8)
            period_axis(a2, f[0], f[-1])
            a2.set_title("Spectrum (%s%s)" % ("FFT, %s window, %d segment%s averaged" % (
                self.win.get(), navg, "" if navg == 1 else "s") if self.meth.get() == "FFT" else "Lomb-Scargle",
                ", %.0f%% of the time empty and filled in" % (100 * gaps) if gaps > 0.01 else ""), fontsize=9,
                pad=26)
            self.fig.tight_layout()
            self.canvas.draw()
            parts = [("What stands out\n", "h")] + ["\u2022 " + l + "\n" for l in lines]
            parts.append(("\nHow to read this\n", "b"))
            parts.append("A spectrum splits the recording into regular waves of different periods. A flat "
                         "spectrum means changes happen equally at all time scales (random); a spectrum that rises "
                         "to the left means slow wandering dominates. A narrow peak means something repeats "
                         "regularly - for VLF often the daily sunrise/sunset cycle, interference from equipment "
                         "switching on a timer, or transmitter keying. The false-alarm chance is the probability "
                         "of a peak that high anywhere in the spectrum from noise alone.\n")
            self.find.set(parts)
        except Exception as e:
            self.error(e)

    def save_spec(self):
        if not self.res:
            return
        f, P = self.res[0], self.res[1]
        save_rows_csv(self, "Save spectrum", ["frequency_Hz", "period_s", "power"],
                      [["%.8g" % a, "%.6g" % (1 / a), "%.6g" % b] for a, b in zip(f, P)],
                      "VLF spectrum %s.csv" % date_tag())

    def save_series(self):
        if not self.res:
            return
        save_rows_csv(self, "Save series", ["time_UT", "value"],
                      [[fmt_dt(a), "%.6g" % b] for a, b in zip(self.res[2], self.res[3])],
                      "VLF series for FFT %s.csv" % date_tag())


class SpectrogramWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Spectrogram")
        c = self.ctrl
        self.src = tk.StringVar(value="This day")
        ttk.Combobox(c, textvariable=self.src, values=["This day", "Several days"], width=12,
                     state="readonly").pack(side="left")
        self.rng = date_range_picker(c, app, 3)
        self.rng.pack(side="left", padx=6)
        self.val = tk.StringVar(value="Every sample")
        ttk.Combobox(c, textvariable=self.val, values=["Every sample", "Residual (1-minute)"], width=20,
                     state="readonly").pack(side="left", padx=4)
        self.seg = tk.StringVar(value="1 h")
        ttk.Label(c, text="Segment").pack(side="left")
        ttk.Combobox(c, textvariable=self.seg, values=["10 min", "30 min", "1 h", "2 h", "4 h"], width=7,
                     state="readonly").pack(side="left")
        ttk.Button(c, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=10)
        self.after(100, self.run)

    def run(self):
        app = self.app
        try:
            dates = [app.cur] if self.src.get() == "This day" else self.rng.get()
            if not dates or dates[0] is None:
                raise ValueError("Open some data first.")
            seg = {"10 min": 600, "30 min": 1800, "1 h": 3600, "2 h": 7200, "4 h": 14400}[self.seg.get()]
            T, V = [], []
            for d in dates:
                if self.val.get().startswith("Every"):
                    t, v = app.lib.day(d)
                    v = v.astype(float).copy()
                    lim = clip_of(app.lib, app.settings)
                    if lim:
                        v[v >= lim] = np.nan
                else:
                    dd = app.dd if app.dd is not None and app.dd.date == d else analyse_day(app.lib, d, app.geom,
                                                                                         app.settings)
                    t, v = dd.tb, dd.resid
                T.append(t)
                V.append(v)
            t, v = np.concatenate(T), np.concatenate(V)
            g = np.isfinite(v)
            step = max(1.0, float(np.median(np.diff(t[g]))))
            grid, y, step, gaps = prepare_series(t[g], v[g], step, "none")
            y = y - nan_running(y, max(3, int(seg / step) | 1), "mean")
            cen, f, S = spectrogram(y, step, seg)
            self.fig.clear()
            ax = self.fig.add_subplot(111)
            t0 = day_start(dates[0])
            x = (grid[0] + cen - t0) / 3600
            Z = np.log10(S + 1e-30)
            lo, hi = np.nanpercentile(Z, [5, 99.5])
            im = ax.pcolormesh(x, 1 / f / 60, Z, shading="nearest", cmap="magma", vmin=lo, vmax=hi)
            ax.set_yscale("log")
            ax.set_ylabel("Period (minutes)")
            ax.set_xlabel("Hours from %s 00:00 UT" % dates[0])
            for d in dates:
                for tt, lab in terminator_times(app.geom, d):
                    ax.axvline((tt - t0) / 3600, color="cyan", lw=0.6, ls=":")
            self.fig.colorbar(im, ax=ax, label="log\u2081\u2080 power")
            ax.set_title("Spectrogram: how much the signal varies at each period through time (segments %s); "
                         "dotted lines = sunrise/sunset" % self.seg.get(), fontsize=10)
            self.canvas.draw()
            self.find.set([("Reading the spectrogram\n", "h"),
                           "Bright colours show periods at which the signal is varying strongly at that time. At VLF "
                           "the night is usually much more variable than the day; the change at sunrise and sunset "
                           "shows as a sharp edge. A SID shows as a short bright column at long periods. Narrow "
                           "horizontal lines are regular interference.\n"])
        except Exception as e:
            self.error(e)


class DistWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Signal statistics")
        ttk.Label(self.ctrl, text="Distribution of the residual (signal minus quiet-day curve) for the day shown, "
                  "in daylight and at night, with normality tests and autocorrelation.").pack(side="left")
        self.after(100, self.run)

    def run(self):
        dd = self.app.dd
        if dd is None:
            return
        try:
            self.fig.clear()
            r = dd.resid
            day = r[dd.daylight >= 0.999]
            night = r[dd.dlit <= 0.001]
            a1 = self.fig.add_subplot(221)
            parts = [("Statistics of %s\n" % dd.date, "h")]
            for x, lab, c in ((day, "path in daylight", "#e67e22"), (night, "night", "#34495e")):
                x = x[np.isfinite(x)]
                if len(x) < 10:
                    continue
                a1.hist(x, bins=60, alpha=0.5, color=c, label=lab, density=True)
                jb, p, sk, ku = jarque_bera(x)
                parts.append("%s: n=%d, mean %+.5f V, standard deviation %.5f V, robust \u03c3 %.5f V, skewness %.2f, "
                             "excess kurtosis %.2f; Jarque-Bera normality test %s\n" % (
                                 lab.capitalize(), len(x), x.mean(), x.std(ddof=1), robust_sigma(x), sk, ku, p_words(p)))
            a1.legend(fontsize=8)
            a1.set_title("Residual distribution", fontsize=9)
            a2 = self.fig.add_subplot(222)
            x = r[np.isfinite(r)]
            if len(x) > 10:
                xs = np.sort((x - x.mean()) / x.std())
                n = len(xs)
                pp = (np.arange(1, n + 1) - 0.5) / n
                # normal quantiles (Acklam-free: use erfinv via numpy approximation)
                qn = np.sqrt(2) * erfinv_approx(2 * pp - 1)
                a2.plot(qn, xs, ".", ms=2, color=COL["res"])
                a2.plot([-4, 4], [-4, 4], color="#999", lw=0.8)
                a2.set_title("Q-Q plot against a normal distribution", fontsize=9)
                a2.set_xlabel("normal quantile", fontsize=8)
            a3 = self.fig.add_subplot(212)
            for x, lab, c in ((day, "daylight", "#e67e22"), (night, "night", "#34495e")):
                x = x[np.isfinite(x)]
                if len(x) < 60:
                    continue
                x = x - x.mean()
                ac = np.correlate(x, x, "full")[len(x) - 1:len(x) - 1 + min(240, len(x) // 2)]
                ac = ac / ac[0]
                lags = np.arange(len(ac)) * float(self.app.settings["bin_s"]) / 60
                a3.plot(lags, ac, label=lab, color=c)
                k = np.where(ac < 1 / math.e)[0]
                if len(k):
                    parts.append("Autocorrelation (%s) falls to 1/e after %.0f minutes: values that far apart are "
                                 "roughly independent.\n" % (lab, lags[k[0]]))
            a3.axhline(1 / math.e, color="#aaa", ls="--", lw=0.7)
            a3.set_xlabel("lag (minutes)", fontsize=8)
            a3.set_title("Autocorrelation of the residual", fontsize=9)
            a3.legend(fontsize=8)
            d1, d2 = day[np.isfinite(day)], night[np.isfinite(night)]
            if len(d1) > 5 and len(d2) > 5:
                D, p = ks_2samp(d1, d2)
                parts.append("Day and night residuals compared (Kolmogorov-Smirnov): D = %.3f, %s. Night-time "
                             "scatter is %.1f times the daytime scatter.\n" % (D, p_words(p),
                                                                              robust_sigma(d2) / robust_sigma(d1)))
            self.fig.tight_layout()
            self.canvas.draw()
            self.find.set(parts)
        except Exception as e:
            self.error(e)


def erfinv_approx(y):
    y = np.clip(np.asarray(y, float), -0.999999, 0.999999)
    a = 0.147
    ln = np.log(1 - y * y)
    t = 2 / (math.pi * a) + ln / 2
    return np.sign(y) * np.sqrt(np.sqrt(t * t - ln / a) - t)


# ---------------------------------------------------------------------------
class SurveyWindow(tk.Toplevel):
    """Analyse many days (optionally fetching GOES for each) and list every SID candidate."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Many-day SID survey \u2013 %s" % PROGRAM)
        self.geometry("1250x780")
        c = ttk.Frame(self, padding=6)
        c.pack(fill="x")
        self.rng = date_range_picker(c, app, 31)
        self.rng.pack(side="left")
        self.goes = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="get GOES data for each day", variable=self.goes).pack(side="left", padx=8)
        self.go_btn = ttk.Button(c, text="Start survey", style="Big.TButton", command=self.start)
        self.go_btn.pack(side="left", padx=6)
        self.stop_btn = ttk.Button(c, text="Stop", command=self.stop, state="disabled")
        self.stop_btn.pack(side="left")
        self.prog = ttk.Progressbar(c, length=220)
        self.prog.pack(side="left", padx=8)
        self.lbl = ttk.Label(c, text="")
        self.lbl.pack(side="left")
        nb = ttk.Notebook(self)
        nb.pack(fill="both", expand=True)
        f1 = ttk.Frame(nb)
        cols = ("Date", "Start UT", "Peak", "End", "Rise min", "Fall min", "Change", "S/N", "Score", "Verdict",
                "Imp.", "GOES")
        fr, self.tree = make_table(f1, cols, [90, 60, 55, 55, 60, 60, 80, 50, 50, 230, 45, 320], 20)
        fr.pack(fill="both", expand=True)
        self.tree.bind("<Double-1>", self.open_day)
        nb.add(f1, text="SID candidates (double-click: chart of that day)")
        f2 = ttk.Frame(nb)
        cols = ("Date", "Coverage", "Day median V", "Night median V", "Day/night", "Noise", "Tx off min",
                "Flares", "Flares in daylight", "Seen", "SIDs", "Quality")
        fr, self.dtree = make_table(f2, cols, [90, 70, 90, 95, 70, 80, 75, 60, 110, 50, 50, 300], 20)
        fr.pack(fill="both", expand=True)
        self.dtree.bind("<Double-1>", self.open_day2)
        nb.add(f2, text="Days")
        self.sum = ScrolledText(nb, 10)
        nb.add(self.sum, text="Summary")
        self.nb = nb
        bf = ttk.Frame(self, padding=4)
        bf.pack(fill="x")
        bf2 = ttk.Frame(self, padding=(4, 0, 4, 4))     # V2.0: second row, so nothing is cut off a narrow window
        bf2.pack(fill="x")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        self.show_all = tk.BooleanVar(value=False)
        ttk.Checkbutton(bf, text="list unlikely candidates too", variable=self.show_all,
                        command=self.fill).pack(side="left")
        ttk.Button(bf, text="Flare and SID statistics\u2026", command=lambda: app.open_flarestats()).pack(side="left",
                                                                                                         padx=6)
        ttk.Button(bf, text="Overview picture\u2026", command=lambda: OverviewWindow(app)).pack(side="left")
        ttk.Button(bf, text="Thumbnails\u2026", command=lambda: ThumbnailWindow(app)).pack(side="left", padx=6)
        ttk.Button(bf, text="Open in main window", command=self.open_in_main).pack(side="left")
        ttk.Button(bf2, text="Report\u2026", command=lambda: make_survey_report(app)).pack(side="left", padx=6)
        ttk.Button(bf2, text="Presentation\u2026", command=lambda: PresentationDialog(app)).pack(side="left")
        ttk.Button(bf2, text="Poster\u2026", command=lambda: PosterDialog(app)).pack(side="left", padx=6)
        ttk.Button(bf2, text="Paper\u2026", command=lambda: make_survey_report(app, paper=True)).pack(side="left")
        ttk.Button(bf2, text="Save candidates (CSV)\u2026", command=self.save).pack(side="left")
        ttk.Button(bf2, text="Save days (CSV)\u2026", command=self.save_days).pack(side="left", padx=6)
        ttk.Button(bf2, text="SIDs over time vs GOES\u2026", style="Big.TButton",
                   command=lambda: SidTimelineWindow(app)).pack(side="left")       # V2.1
        self.running = False
        if app.survey:
            self.fill()

    def start(self):
        dates = self.rng.get()
        if not dates:
            messagebox.showinfo(PROGRAM, "Choose a range of dates with data.", parent=self)
            return
        self.running = True
        self.go_btn.configure(state="disabled")
        self.stop_btn.configure(state="normal")
        self.prog.configure(maximum=len(dates), value=0)
        self._ndays = len(dates)
        app = self.app
        lib = app.lib.snapshot()        # same station by name, never by column position (audit F01)
        settings = dict(app.settings)
        geom = app.geom
        want_goes = self.goes.get()
        goes_known = dict(app.goes_cache)  # the worker gets its own copies; it never reads the app's state
        goes_manual = app.goes_manual
        self.gen = getattr(app, "lib_gen", 0)
        app.bg_jobs = getattr(app, "bg_jobs", {})
        app.bg_jobs[id(self)] = "survey of %d days" % len(dates)
        res = {"dates": [], "summaries": {}, "events": [], "responses": [], "goes": {}, "resid": {},
               "settings": settings, "tx": geom.tx, "rx": geom.rx, "made": time.time(), "errors": []}
        q = queue.Queue()
        self.q = q

        def work():
            for i, d in enumerate(dates):
                if not self.running:
                    break
                g = None
                if want_goes:
                    g = goes_known.get(d)
                    if g is None:
                        try:
                            g = get_goes_day(d, settings)
                        except Exception as e:
                            g = GoesDay()
                            g.errors.append(str(e))
                    if goes_manual is not None:
                        gm = goes_manual
                        t0 = day_start(d)
                        extra = [f for f in gm.flares if t0 - 3600 <= f["peak"] < t0 + DAY + 3600]
                        if extra and not g.flares:
                            g.flares = extra
                            g.catalogue = getattr(gm, "catalogue", False)
                try:
                    dd = analyse_day(lib, d, geom, settings, g)
                    q.put(("day", i, d, dd, g))
                except Exception as e:
                    q.put(("err", i, d, str(e), g))
            q.put(("done",))
        self.res = res
        threading.Thread(target=work, daemon=True).start()
        self.after(200, self.poll)

    def poll(self):
        try:
            while True:
                it = self.q.get_nowait()
                if it[0] == "day":
                    _, i, d, dd, g = it
                    r = self.res
                    r["dates"].append(d)
                    s = day_summary(dd)
                    fr = dd.flare_response
                    s["flares"] = len(fr)
                    s["flares_lit"] = len([x for x in fr if x["daylight"] >= 0.5])
                    s["seen"] = len([x for x in fr if x["seen"]])
                    s["quality"] = "; ".join(dd.quality.get("messages", [])[:2])
                    r["summaries"][d] = s
                    for e in dd.events:
                        r["events"].append((d, e))
                    for x in fr:
                        r["responses"].append((d, x))
                    if g is not None:
                        r["goes"][d] = g
                        if self.gen == getattr(self.app, "lib_gen", 0):
                            self.app.goes_cache.setdefault(d, g)
                    r["resid"][d] = (dd.tb.copy(), dd.resid.copy(), dd.daylight.copy())
                    self.prog.configure(value=i + 1)
                    self.lbl.configure(text="%s done" % d)
                elif it[0] == "err":
                    _, i, d, msg, g = it
                    self.res["errors"].append("%s: %s" % (d, msg))
                    self.prog.configure(value=i + 1)
                elif it[0] == "done":
                    partial = getattr(self, "_stopped", False)
                    self.running = False
                    self._stopped = False
                    self.go_btn.configure(state="normal")
                    self.stop_btn.configure(state="disabled")
                    self.res["partial"] = partial
                    getattr(self.app, "bg_jobs", {}).pop(id(self), None)
                    if self.gen != getattr(self.app, "lib_gen", 0):
                        self.lbl.configure(text="Survey dropped: the loaded files changed while it ran.")
                        return
                    self.app.survey = self.res
                    self.lbl.configure(text=("Stopped - PARTIAL results, %d of %d days" % (
                        len(self.res["dates"]), getattr(self, "_ndays", 0))) if partial else
                        "Finished: %d days" % len(self.res["dates"]))
                    self.fill()
                    return
        except queue.Empty:
            pass
        self.after(250, self.poll)          # keep listening until the worker's last message ('done')

    def stop(self):
        self._stopped = True
        self.running = False

    def destroy(self):
        # closing the window stops its survey; the job is no longer counted as running
        self.running = False
        getattr(self.app, "bg_jobs", {}).pop(id(self), None)
        tk.Toplevel.destroy(self)

    def fill(self):
        r = self.app.survey
        if not r:
            return
        self.tree.delete(*self.tree.get_children())
        self.items = {}
        for d, e in r["events"]:
            if not self.show_all.get() and e.score < 45 and e.flare is None:
                continue
            iid = self.tree.insert("", "end", values=(d.isoformat(), fmt_hm(e.start), fmt_hm(e.peak), fmt_hm(e.end),
                                                      "%.0f" % e.rise_min, "%.0f" % e.decay_min, "%+.4f" % e.amp,
                                                      "%.1f" % e.snr, "%.0f" % e.score, e.verdict, e.importance,
                                                      e.goes_text))
            self.items[iid] = (d, e)
        self.dtree.delete(*self.dtree.get_children())
        for d in r["dates"]:
            s = r["summaries"][d]
            self.dtree.insert("", "end", values=(d.isoformat(), "%.0f%%" % (100 * s["coverage"]),
                                                 "%.4f" % s["day_med"], "%.4f" % s["night_med"], "%.3f" % s["ratio"],
                                                 "%.5f" % s["noise"], "%.0f" % s["tx_off_min"], s.get("flares", ""),
                                                 s.get("flares_lit", ""), s.get("seen", ""), s["n_likely"],
                                                 s.get("quality", "")))
        self.sum.set(survey_summary_parts(r))

    def open_day(self, e=None):
        """Double-click a SID: that day's chart opens in a window of its own, zoomed to the SID."""
        sel = self.tree.selection()
        if sel:
            d, ev = self.items[sel[0]]
            DayChartWindow(self.app, d, event_span(d, ev), ev)

    def open_in_main(self):
        sel = self.tree.selection()
        if sel:
            d, ev = self.items[sel[0]]
            self.app.show_date(d, then=lambda: self.zoom_to(ev))

    def zoom_to(self, ev):
        app = self.app
        for iid, e in getattr(app, "ev_items", {}).items():
            if abs(e.start - ev.start) < 120:
                app.ev_tree.selection_set(iid)
                app.selected_event = e
                app.zoom_event()
                return

    def open_day2(self, e=None):
        sel = self.dtree.selection()
        if sel:
            DayChartWindow(self.app, _dt.date.fromisoformat(str(self.dtree.item(sel[0])["values"][0])))

    def save(self):
        r = self.app.survey
        if not r:
            return
        rows = [[d.isoformat()] + e.as_row()[0:] + ["%.1f" % e.tau_min if np.isfinite(e.tau_min) else ""]
                for d, e in r["events"]]
        save_rows_csv(self, "Save candidates", ["date", "start_UT", "peak", "end", "rise_min", "fall_min", "change_V",
                                                "change_dB", "S/N", "score", "verdict", "importance", "definiteness",
                                                "GOES", "decay_time_min"], rows,
                      "VLF survey SID candidates %s.csv" % date_tag())

    def save_days(self):
        r = self.app.survey
        if not r:
            return
        rows = []
        for d in r["dates"]:
            s = r["summaries"][d]
            rows.append([d.isoformat(), "%.3f" % s["coverage"], s["day_med"], s["night_med"], s["ratio"], s["noise"],
                         s["tx_off_min"], s.get("flares", ""), s.get("flares_lit", ""), s.get("seen", ""),
                         s["n_likely"], s.get("quality", "")])
        save_rows_csv(self, "Save days", ["date", "coverage", "day_median_V", "night_median_V", "day_night_ratio",
                                          "noise_V", "tx_off_min", "flares", "flares_lit", "responses_seen",
                                          "likely_SIDs", "quality"], rows, "VLF survey days %s.csv" % date_tag())


def survey_stats(r):
    """Statistics of a survey: efficiency by class, coincidence and contingency tests,
    size and timing relations."""
    st = r["settings"]
    out = {}
    # the event set is chosen from the VLF data alone (score before any GOES match), so testing its
    # association with flares afterwards is not circular (audit F13)
    good = [(d, e) for d, e in r["events"] if getattr(e, "vlf_score", e.score) >= 45 and not getattr(e, "recurring", 0)
            and max(e.daylight, e.daylight_peak) >= 0.5]
    out["good"] = good
    out["matched"] = [(d, e) for d, e in good if e.flare is not None]
    resp = [(d, x) for d, x in r["responses"] if x["daylight"] >= 0.5]
    out["resp_lit"] = resp
    eff = {}
    for cls in ("B", "C", "M", "X"):
        xs = [x for d, x in resp if x["flare"]["cls"][:1] == cls]
        k = sum(1 for x in xs if x["seen"] or x["sid"] is not None)
        eff[cls] = (k, len(xs)) + wilson(k, len(xs))
    out["eff"] = eff
    # coincidence (binomial): chance that a random candidate has a flare in its matching window
    lit_hours = 0.0
    nfl = 0
    # only days whose GOES flare list is known count, and only daylight minutes that have VLF data:
    # a day without a flare list is not a day 'with no flares' (audit F13)
    cat_days = {d for d, g in (r["goes"] or {}).items()
                if g is not None and (g.has_catalogue() if hasattr(g, "has_catalogue") else bool(g.flares))}
    out["catalogue_days"] = len(cat_days)
    for d in r["dates"]:
        if d not in cat_days:
            continue
        tb, res, dl = r["resid"][d]
        lit_hours += np.sum((dl >= 0.5) & np.isfinite(res)) * float(st.get("bin_s", 60)) / 3600
        g = r["goes"].get(d)
        if g is not None:
            t0 = day_start(d)
            for f in g.flares:
                if t0 <= f["peak"] < t0 + DAY:
                    i = int((f["peak"] - t0) / float(st.get("bin_s", 60)))
                    if 0 <= i < len(dl) and dl[i] >= 0.5 and np.isfinite(res[i]):     # same exposure as above
                        nfl += 1
    out["lit_hours"] = lit_hours
    out["n_flares_lit"] = nfl
    have_goes = any(len(g.flares) for g in r["goes"].values()) if r["goes"] else False
    out["have_goes"] = have_goes
    good_c = [(d, e) for d, e in good if d in cat_days]
    if have_goes and good_c and lit_hours > 0:
        rate = nfl / lit_hours
        ws = [(float(st.get("match_before_min", 10)) + float(st.get("match_after_min", 10))) / 60 +
              (e.peak - e.start) / 3600 + 0.25 for d, e in good_c]
        p_ch = float(np.mean([1 - math.exp(-rate * w) for w in ws]))
        nm = sum(1 for d, e in good_c if e.flare is not None)
        out["coinc"] = (nm, len(good_c), p_ch, binom_sf(nm, len(good_c), p_ch))
        # 2x2 contingency on half-hour slots of daylight: flare >= C1 begins / SID starts
        a = b = c = dd_ = 0
        for d in r["dates"]:
            if d not in cat_days:
                continue
            tb, res, dl = r["resid"][d]
            t0 = day_start(d)
            g = r["goes"].get(d)
            fl = [f for f in (g.flares if g else []) if class_to_flux(f["cls"]) >= 1e-6]
            ev = [e for dd2, e in good if dd2 == d]
            step = float(st.get("bin_s", 60))
            for s0 in np.arange(0, DAY, 1800):
                i = int((s0 + 900) / step)
                if i >= len(dl) or dl[i] < 0.99 or not np.isfinite(res[int(s0 / step):int((s0 + 1800) / step)]).any():
                    continue
                hasf = any(t0 + s0 <= (f["begin"] if np.isfinite(f.get("begin", np.nan)) else f["peak"]) < t0 + s0 + 1800
                           for f in fl)
                hass = any(t0 + s0 <= e.start < t0 + s0 + 1800 for e in ev)      # each SID in one slot only
                if hasf and hass:
                    a += 1
                elif hasf:
                    b += 1
                elif hass:
                    c += 1
                else:
                    dd_ += 1
        out["table"] = (a, b, c, dd_) + fisher_exact(a, b, c, dd_)
    # one amplitude measure only: dB where every matched event has it, otherwise the raw change - never a
    # mixture of the two in one correlation (audit F14)
    mt = [(d, e) for d, e in out["matched"] if e.flare and np.isfinite(e.flare.get("flux", np.nan))
          and e.flare["flux"] > 0]
    use_db = bool(mt) and all(np.isfinite(e.amp_db) for d, e in mt)
    out["amp_measure"] = "dB" if use_db else "raw change"
    pairs = [(math.log10(e.flare["flux"]), abs(e.amp_db) if use_db else abs(e.amp), e.lag_min,
              e.rise_min, e.tau_min) for d, e in mt]
    out["pairs"] = pairs
    if len(pairs) >= 3:
        x = np.array([p[0] for p in pairs])
        y = np.array([p[1] for p in pairs])
        out["spearman"] = spearman(x, y)
        out["pearson"] = pearson(x, y)
        out["fit"] = np.polyfit(x, y, 1) if len(pairs) >= 3 else None
        lags = np.array([p[2] for p in pairs])
        rng = np.random.default_rng(3)
        bs = [np.median(rng.choice(lags, len(lags))) for _ in range(1000)]
        out["lag"] = (float(np.median(lags)), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5)))
    # importance counts
    imp = {}
    for d, e in good:
        imp[e.importance] = imp.get(e.importance, 0) + 1
    out["importance"] = imp
    return out


def survey_summary_parts(r):
    s = survey_stats(r)
    nd = len(r["dates"])
    parts = [("Survey of %d days (%s to %s), %s %.2f kHz\n" % (nd, r["dates"][0] if nd else "-",
                                                                 r["dates"][-1] if nd else "-", r["tx"][0], r["tx"][1]),
              "h")]
    good = s["good"]
    parts.append("SID candidates worth a look (VLF-only score \u2265 45, chosen before any GOES matching; path lit; "
                 "not a daily repeat): %d, of which %d matched a GOES flare.\n" % (len(good), len(s["matched"])))
    if r.get("partial"):
        parts.append(("The survey was STOPPED before the end: these results cover only the days listed.\n", "b"))
    parts.append("All p-values below are exploratory: they assume independent events and are not calibrated "
                 "against real labelled data.\n")
    if s["importance"]:
        parts.append("By traditional importance (from duration): %s\n" % ", ".join(
            "%s: %d" % (k, s["importance"][k]) for k in ("1-", "1", "1+", "2", "2+", "3", "3+") if k in s["importance"]))
    if s["have_goes"]:
        parts.append(("\nDetection of GOES flares while the path was lit\n", "b"))
        for cls, (k, n, p, lo, hi) in s["eff"].items():
            if n:
                parts.append("  %s-class: %d of %d (%.0f%%, 95%% range %.0f\u2013%.0f%%)\n" % (cls, k, n, 100 * p,
                                                                                            100 * lo, 100 * hi))
        if "coinc" in s:
            m, n, p, pv = s["coinc"]
            parts.append(("\nAre SIDs and flares linked? (coincidence test)\n", "b"))
            parts.append("%d of %d candidates fall in a flare's time window. If candidates were unrelated to flares, "
                         "%.1f would be expected (chance %.1f%% each). Binomial test: %s.\n" % (m, n, n * p, 100 * p,
                                                                                              p_words(pv)))
        if "table" in s:
            a, b, c, d, pg, p2 = s["table"]
            parts.append("Half-hour daylight slots: flare and SID %d, flare only %d, SID only %d, neither %d. Fisher's "
                         "exact test (SIDs more common when a flare starts): %s.\n" % (a, b, c, d, p_words(pg)))
        if "spearman" in s:
            rr, pp, n = s["spearman"]
            parts.append(("\nFlare size and SID size\n", "b"))
            parts.append("Spearman rank correlation between log X-ray peak flux and the size of the SID: r = %.2f "
                         "(n = %d), %s.\n" % (rr, n, p_words(pp)))
            md, lo, hi = s["lag"]
            parts.append("SID peak after the X-ray peak: median %+.1f minutes (95%% range %+.1f to %+.1f) - the lower "
                         "ionosphere responds with a delay of a few minutes ('sluggishness').\n" % (md, lo, hi))
    else:
        parts.append("\nNo GOES data in this survey - tick 'get GOES data for each day' for the flare comparisons.\n")
    if r.get("errors"):
        parts.append(("\nProblems\n", "b"))
        parts += [e + "\n" for e in r["errors"][:20]]
    return parts


class FlareStatsWindow(ChartWindow):
    def __init__(self, app, tab=0):
        ChartWindow.__init__(self, app, "Flare and SID statistics", figsize=(11, 6.8))
        c = self.ctrl
        self.view = tk.StringVar(value=["Summary", "Flare size and SID size", "Superposed epoch analysis",
                                        "Timing"][tab])
        for v in ("Summary", "Flare size and SID size", "Superposed epoch analysis", "Timing"):
            ttk.Radiobutton(c, text=v, variable=self.view, value=v, command=self.run).pack(side="left", padx=4)
        ttk.Label(c, text="   Epoch flares at least").pack(side="left")
        self.mincls = tk.StringVar(value="C1")
        ttk.Combobox(c, textvariable=self.mincls, values=["B5", "C1", "C5", "M1"], width=5,
                     state="readonly").pack(side="left")
        self.absval = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="size of change (either direction)", variable=self.absval,
                        command=self.run).pack(side="left", padx=6)
        self.after(100, self.run)

    def run(self):
        r = self.app.survey
        if not r:
            return
        try:
            s = survey_stats(r)
            self.fig.clear()
            self.extra = []
            v = self.view.get()
            if v == "Summary":
                ax = self.fig.add_subplot(121)
                cl = [c for c in ("B", "C", "M", "X") if s["eff"][c][1]]
                if cl:
                    p = [100 * s["eff"][c][2] for c in cl]
                    lo = [100 * (s["eff"][c][2] - s["eff"][c][3]) for c in cl]
                    hi = [100 * (s["eff"][c][4] - s["eff"][c][2]) for c in cl]
                    ax.bar(cl, p, color=["#95a5a6", "#f39c12", "#e74c3c", "#8e44ad"][:len(cl)], yerr=[lo, hi], capsize=4)
                    for i, c in enumerate(cl):
                        ax.text(i, 2, "%d/%d" % (s["eff"][c][0], s["eff"][c][1]), ha="center", fontsize=8)
                ax.set_ylim(0, 105)
                ax.set_ylabel("% of flares with a VLF response")
                ax.set_title("Flares seen while the path was lit (95% ranges)", fontsize=9)
                ax2 = self.fig.add_subplot(122)
                imp = s["importance"]
                keys = [k for k in ("1-", "1", "1+", "2", "2+", "3", "3+")]
                ax2.bar(keys, [imp.get(k, 0) for k in keys], color=COL["likely"])
                ax2.set_title("SID candidates by importance (duration)", fontsize=9)
            elif v == "Flare size and SID size":
                ax = self.fig.add_subplot(111)
                P = s["pairs"]
                if P:
                    x = np.array([p[0] for p in P])
                    y = np.array([p[1] for p in P])
                    ax.scatter(x, y, color=COL["confirmed"], s=22)
                    if s.get("fit") is not None:
                        xx = np.linspace(x.min(), x.max(), 10)
                        ax.plot(xx, np.polyval(s["fit"], xx), color="#555", ls="--")
                    ax.set_xlabel("log\u2081\u2080 GOES peak flux (W/m\u00b2):  -6 = C1, -5 = M1, -4 = X1")
                    ax.set_ylabel("SID size (%s)" % s.get("amp_measure", "raw change"))
                    if "spearman" in s:
                        ax.set_title("Spearman r = %.2f, %s (n = %d)" % (s["spearman"][0], p_words(s["spearman"][1]),
                                                                       s["spearman"][2]), fontsize=9)
                else:
                    ax.text(0.5, 0.5, "No SIDs matched to flares yet.", ha="center", transform=ax.transAxes)
            elif v == "Timing":
                ax = self.fig.add_subplot(121)
                P = s["pairs"]
                if P:
                    ax.hist([p[2] for p in P], bins=15, color=COL["res"])
                    ax.set_xlabel("SID peak minus X-ray peak (minutes)")
                    ax.set_title("Delay of the SID after the flare", fontsize=9)
                    ax2 = self.fig.add_subplot(122)
                    ax2.scatter([p[3] for p in P], [p[4] for p in P], color=COL["sig"])
                    ax2.set_xlabel("rise time (min)")
                    ax2.set_ylabel("decay time constant (min)")
                    ax2.set_title("Rise and decay of matched SIDs", fontsize=9)
            else:
                self.epoch(s)
            self.fig.tight_layout()
            self.canvas.draw()
            self.find.set(survey_summary_parts(r) + self.extra)
        except Exception as e:
            self.error(e)

    extra = []

    def epoch(self, s):
        r = self.app.survey
        st = r["settings"]
        step = float(st.get("bin_s", 60))
        minf = class_to_flux(self.mincls.get())
        absval = self.absval.get()
        epochs = []
        pool = []
        rng = np.random.default_rng(7)
        for d in r["dates"]:
            tb, res, dl = r["resid"][d]
            g = r["goes"].get(d)
            for f in (g.flares if g else []):
                i = int((f["peak"] - tb[0]) / step)
                if 0 <= i < len(dl) and dl[i] >= 0.99 and f["flux"] >= minf:
                    epochs.append(f["peak"])
            lit = np.where(dl >= 0.99)[0]
            if len(lit):
                pool += list(tb[rng.choice(lit, size=min(20, len(lit)), replace=False)])

        def getter(t, lags_s):
            d = to_date(t)
            if d not in r["resid"]:
                return None
            tb, res, dl = r["resid"][d]
            x = np.interp(t + lags_s, tb, res, left=np.nan, right=np.nan)
            if absval:
                base = np.nanmedian(x[lags_s < 0]) if np.isfinite(x[lags_s < 0]).any() else np.nan
                return np.abs(x - base)
            return x
        # exclude random times close to flares
        ep = np.array(epochs)
        pool = [t for t in pool if not len(ep) or np.min(np.abs(ep - t)) > 3600]
        res = superposed_epoch(getter, epochs, 30, 120, step, 200, pool, rng)
        ax = self.fig.add_subplot(111)
        self.extra = []
        if res is None:
            ax.text(0.5, 0.5, "No daylight flares of class %s or larger in the survey." % self.mincls.get(),
                    ha="center", transform=ax.transAxes)
            return
        L = res["lags_min"]
        ax.plot(L, res["mean"], color=COL["confirmed"], lw=1.6, label="mean of %d flares" % res["n"])
        ax.fill_between(L, res["mean"] - 2 * res["se"], res["mean"] + 2 * res["se"], color=COL["confirmed"],
                        alpha=0.15, label="\u00b1 2 standard errors")
        if len(res["random"]):
            lo, hi = np.percentile(res["random"], [2.5, 97.5])
            ax.axhspan(lo, hi, color="#aaa", alpha=0.25, label="95% of random daytime times (30-min mean)")
        ax.axvline(0, color="k", lw=0.8)
        ax.axvspan(0, 30, color="#f39c12", alpha=0.08)
        ax.set_xlabel("minutes from the X-ray peak")
        ax.set_ylabel("%s change in VLF residual (V)" % ("size of" if absval else "signed"))
        ax.legend(fontsize=8)
        ax.set_title("Superposed epoch analysis: flares \u2265 %s with the path in daylight; permutation test %s" % (
            self.mincls.get(), p_words(res["p"])), fontsize=9)
        self.extra = [("\nSuperposed epoch analysis\n", "b"),
                      "The VLF residual is lined up on the X-ray peak of %d daylight flares and averaged. If flares "
                      "affect the signal, the average changes after time 0. The mean change in the first 30 minutes "
                      "(%.5f V) is compared with %d sets of the same number of random daytime times: %s.\n" % (
                          res["n"], res["obs"], len(res["random"]), p_words(res["p"]))]


# ---------------------------------------------------------------------------
class OverviewWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Overview of many days", figsize=(11, 7))
        c = self.ctrl
        self.rng = date_range_picker(c, app, 92)
        self.rng.pack(side="left")
        self.mode = tk.StringVar(value="Signal minus that day's median")
        ttk.Combobox(c, textvariable=self.mode, width=30, state="readonly",
                     values=["Signal (V)", "Signal minus that day's median", "Change from the hour before"]
                     ).pack(side="left", padx=6)
        self.sids = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="mark survey SIDs", variable=self.sids).pack(side="left")
        ttk.Button(c, text="Draw", style="Big.TButton", command=self.run).pack(side="left", padx=8)
        self.canvas.mpl_connect("button_press_event", self.click)
        self.after(100, self.run)

    def run(self):
        app = self.app
        try:
            dates = self.rng.get()
            if not dates:
                return
            self.dates = dates
            M = heatmap_matrix(app.lib, dates, 300)
            mode = self.mode.get()
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                if mode.startswith("Signal minus"):
                    M = M - np.nanmedian(M, axis=1)[:, None]
                elif mode.startswith("Change"):
                    M = M - np.roll(M, 12, axis=1)
                    M[:, :12] = np.nan
            self.fig.clear()
            ax = self.fig.add_subplot(111)
            fin = M[np.isfinite(M)]
            lo, hi = (np.percentile(fin, [2, 98]) if len(fin) else (0, 1))
            cmap = "RdBu_r" if not mode.startswith("Signal (") else "viridis"
            if cmap == "RdBu_r":
                m = max(abs(lo), abs(hi))
                lo, hi = -m, m
            im = ax.imshow(M, aspect="auto", extent=[0, 24, len(dates), 0], cmap=cmap, vmin=lo, vmax=hi,
                           interpolation="nearest")
            self.fig.colorbar(im, ax=ax, label="V")
            ys = np.arange(len(dates)) + 0.5
            for key, c, lab in (("Rx", "#ffffff", "receiver"), ("Tx", "#ffd166", "transmitter")):
                rr, ss = [], []
                for d in dates:
                    st = app.geom.sun_times(d)[key]
                    rr.append((st[0] - day_start(d)) / 3600 if st[0] else np.nan)
                    ss.append((st[1] - day_start(d)) / 3600 if st[1] else np.nan)
                ax.plot(rr, ys, color=c, lw=1, ls="--", label="sunrise/sunset at %s" % lab)
                ax.plot(ss, ys, color=c, lw=1, ls="--")
            if self.sids.get() and app.survey:
                for d, e in app.survey["events"]:
                    if d in dates and (e.score >= 45 or e.flare is not None) and not getattr(e, "recurring", 0):
                        y = dates.index(d) + 0.5
                        ax.plot((e.peak - day_start(d)) / 3600, y, marker="o", ms=4,
                                mfc=verdict_colour(e), mec="k", mew=0.4)
                    if d in dates and e.flare is not None:
                        pass
            n = len(dates)
            k = max(1, n // 25)
            ax.set_yticks(np.arange(0, n, k) + 0.5)
            ax.set_yticklabels([dates[i].strftime("%d %b %y") for i in range(0, n, k)], fontsize=7)
            ax.set_xlabel("Time of day (UT) \u2013 click a row to open that day")
            ax.xaxis.set_major_locator(MaxNLocator(13))
            ax.legend(loc="lower right", fontsize=7)
            ax.set_title("%d days, %s \u2013 each row is one day (grey = no data / receiver off)" % (n, mode), fontsize=10)
            self.canvas.draw()
            self.find.set([("Reading the overview\n", "h"),
                           "Each row is a day and the colour is the signal. The dashed lines show sunrise and "
                           "sunset at the receiver and transmitter; the daytime level and the sunrise/sunset dips "
                           "follow them through the seasons. Short marks that do not follow the sun - or that appear "
                           "at the same time every day - are usually local interference. SIDs appear as short "
                           "patches in daylight (dots, after a survey).\n"])
        except Exception as e:
            self.error(e)

    def click(self, e):
        if e.inaxes is None or e.ydata is None or not getattr(self, "dates", None):
            return
        if e.dblclick or e.button == 1:
            i = int(e.ydata)
            if 0 <= i < len(self.dates):
                x = e.xdata

                def zoom():
                    if x is not None:
                        self.app.ax_main.set_xlim(max(0, x - 2), min(24, x + 2))
                        self.app.canvas.draw()
                self.app.show_date(self.dates[i], then=zoom)


def quick_summary(lib, d, geom, settings):
    step = 60.0
    tb, vb, t, v = day_binned(lib, d, step, clip_of(lib, settings))
    q = quality_day(t, v, clip_of(lib, settings))
    y, off = clean_binned(tb, vb, step, q.get("flat", False))
    dd = DayData()
    dd.date, dd.t, dd.v, dd.tb, dd.vb, dd.vclean, dd.tx_off, dd.quality = d, t, v, tb, vb, y, off, q
    dd.daylight = geom.daylight_fraction(tb, GROUND_SZA)
    dd.dlit = geom.daylight_fraction(tb, D_REGION_SZA)
    return day_summary(dd), dd


class TrendsWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Daily levels, trends and seasons", figsize=(11, 7.2))
        self.rng = date_range_picker(self.ctrl, app, 400)
        self.rng.pack(side="left")
        ttk.Button(self.ctrl, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=8)
        self.prog = ttk.Progressbar(self.ctrl, length=200)
        self.prog.pack(side="left")
        self.after(100, self.run)

    def run(self):
        dates = self.rng.get()
        if not dates:
            return
        self.rows = []
        self.prog.configure(maximum=len(dates), value=0)
        self.todo = list(dates)
        self.step_()

    def step_(self):
        app = self.app
        for _ in range(8):
            if not self.todo:
                return self.draw_()
            d = self.todo.pop(0)
            try:
                s, dd = quick_summary(app.lib, d, app.geom, app.settings)
                if app.survey and d in app.survey["summaries"]:
                    s["n_likely"] = app.survey["summaries"][d]["n_likely"]
                else:
                    s["n_likely"] = np.nan
                self.rows.append(s)
            except Exception:
                pass
            self.prog.step(1)
        self.after(1, self.step_)

    def draw_(self):
        try:
            R = [r for r in self.rows if not r["flat"]]
            self.fig.clear()
            if not R:
                return
            dts = [utc_dt(day_start(r["date"]) + 43200) for r in R]
            ax1 = self.fig.add_subplot(311)
            ax1.plot(dts, [r["day_med"] for r in R], ".-", color="#e67e22", ms=3, lw=0.6, label="whole path in daylight")
            ax1.plot(dts, [r["night_med"] for r in R], ".-", color="#34495e", ms=3, lw=0.6, label="night")
            ax1.set_ylabel("median V", fontsize=8)
            ax1.legend(fontsize=7)
            ax2 = self.fig.add_subplot(312, sharex=ax1)
            ax2.plot(dts, [r["ratio"] for r in R], ".-", color=COL["res"], ms=3, lw=0.6)
            ax2.set_ylabel("day / night", fontsize=8)
            ax3 = self.fig.add_subplot(313, sharex=ax1)
            ax3.plot(dts, [r.get("day_noise", np.nan) for r in R], ".-", color="#e67e22", ms=3, lw=0.5, label="day noise")
            ax3.plot(dts, [r.get("night_noise", np.nan) for r in R], ".-", color="#34495e", ms=3, lw=0.5,
                     label="night noise")
            ax3.set_ylabel("noise V", fontsize=8)
            ax3.legend(fontsize=7)
            if any(np.isfinite(r["n_likely"]) for r in R):
                a4 = ax3.twinx()
                a4.bar(dts, [r["n_likely"] for r in R], color=COL["likely"], alpha=0.35, width=0.8)
                a4.set_ylabel("SIDs/day", fontsize=8)
            for a in (ax1, ax2, ax3):
                a.grid(True, color="#eee")
                a.tick_params(labelsize=8)
            ax3.xaxis.set_major_formatter(mdates.DateFormatter("%b %y"))
            self.fig.tight_layout()
            self.canvas.draw()
            parts = [("Trends over %d working days (%d days left out: receiver off or no signal)\n" % (
                len(R), len(self.rows) - len(R)), "h")]
            for key, lab in (("day_med", "Daytime level"), ("night_med", "Night level"), ("ratio", "Day/night ratio"),
                             ("day_noise", "Daytime noise"), ("night_noise", "Night noise")):
                y = np.array([r.get(key, np.nan) for r in R], float)
                sl, z, p = mann_kendall(y)
                if np.isfinite(sl):
                    parts.append("%s: Mann-Kendall trend test %s; Sen's slope %+.3g per day (%+.3g over the period).\n" %
                                 (lab, p_words(p), sl, sl * len(y)))
            # monthly
            months = {}
            for r in R:
                months.setdefault(r["date"].strftime("%Y-%m"), []).append(r["ratio"])
            parts.append(("\nMonthly median day/night ratio\n", "b"))
            for k in sorted(months):
                v = np.array(months[k], float)
                parts.append("  %s: %.3f (%d days)\n" % (k, np.nanmedian(v), np.isfinite(v).sum()))
            parts.append("\nThe daytime level depends on the height of the sunlit D region (lower in summer, when "
                         "the sun is higher); the night level is more variable. Seasonal changes, receiver gain "
                         "changes and aerial work all show here.\n")
            self.find.set(parts)
        except Exception as e:
            self.error(e)


class TerminatorWindow(ChartWindow):
    def __init__(self, app):
        ChartWindow.__init__(self, app, "Sunrise and sunset effects", figsize=(11, 6.5))
        self.rng = date_range_picker(self.ctrl, app, 400)
        self.rng.pack(side="left")
        ttk.Button(self.ctrl, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=8)
        self.prog = ttk.Progressbar(self.ctrl, length=200)
        self.prog.pack(side="left")
        self.after(100, self.run)

    def run(self):
        dates = self.rng.get()
        self.todo = list(dates)
        self.rows = []
        self.prog.configure(maximum=len(dates), value=0)
        self.step_()

    def step_(self):
        app = self.app
        for _ in range(10):
            if not self.todo:
                return self.draw_()
            d = self.todo.pop(0)
            try:
                s, dd = quick_summary(app.lib, d, app.geom, app.settings)
                if s["flat"]:
                    continue
                st = app.geom.sun_times(d)
                y = nan_running(dd.vclean, 9, "mean")
                t0 = day_start(d)
                row = {"date": d}
                for kind, idx in (("rise", 0), ("set", 1)):
                    ref = st["Mid"][idx]
                    if ref is None:
                        continue
                    m = (dd.tb >= ref - 2 * 3600) & (dd.tb <= ref + 2 * 3600) & np.isfinite(y)
                    if m.sum() < 60:
                        continue
                    i = np.where(m)[0][np.argmin(y[m])]
                    row[kind] = (dd.tb[i] - t0) / 3600
                    row[kind + "_ref"] = (ref - t0) / 3600
                    row[kind + "_depth"] = np.nanmedian(y[m]) - y[i]
                self.rows.append(row)
            except Exception:
                pass
            self.prog.step(1)
        self.after(1, self.step_)

    def draw_(self):
        try:
            R = self.rows
            self.fig.clear()
            ax = self.fig.add_subplot(111)
            parts = [("Sunrise and sunset minima\n", "h")]
            for kind, c, lab in (("rise", "#e67e22", "sunrise"), ("set", "#8e44ad", "sunset")):
                rr = [r for r in R if kind in r]
                if not rr:
                    continue
                dts = [utc_dt(day_start(r["date"])) for r in rr]
                obs = np.array([r[kind] for r in rr])
                ref = np.array([r[kind + "_ref"] for r in rr])
                ax.plot(dts, obs, ".", color=c, ms=4, label="deepest dip near %s" % lab)
                ax.plot(dts, ref, "-", color=c, lw=1, label="%s at the middle of the path (ground)" % lab)
                dif = (obs - ref) * 60
                rho = pearson(obs, ref)
                parts.append("%s: the dip comes %+.0f minutes (median; middle 50%% %+.0f to %+.0f) after %s at the "
                             "path middle; dip times follow the predicted times with r = %.2f (%s), n = %d days.\n" % (
                                 lab.capitalize(), np.median(dif), np.percentile(dif, 25), np.percentile(dif, 75), lab,
                                 rho[0], p_words(rho[1]), len(rr)))
            ax.set_ylabel("Time of day (UT, hours)")
            ax.legend(fontsize=8)
            ax.grid(True, color="#eee")
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%b %y"))
            ax.set_title("Sunrise and sunset dips through the year", fontsize=10)
            parts.append("\nAt sunrise and sunset the sunlit and dark parts of the path give signals by two routes "
                         "(modes) that partly cancel, so the signal dips. The dips move with the season exactly as "
                         "the sun does - a good check that the receiver clock and the station position are right.\n")
            self.canvas.draw()
            self.find.set(parts)
        except Exception as e:
            self.error(e)


class QualityWindow(tk.Toplevel):
    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Data quality of every day \u2013 %s" % PROGRAM)
        self.geometry("1150x700")
        c = ttk.Frame(self, padding=6)
        c.pack(fill="x")
        self.prog = ttk.Progressbar(c, length=300, maximum=max(1, len(app.dates)))
        self.prog.pack(side="left")
        self.lbl = ttk.Label(c, text="")
        self.lbl.pack(side="left", padx=8)
        cols = ("Date", "Files", "Samples", "Coverage", "Gaps", "Longest gap", "Clipped", "Spikes", "Tx off min",
                "Verdict")
        fr, self.tv = make_table(self, cols, [90, 50, 70, 70, 50, 90, 60, 60, 80, 420], 25)
        fr.pack(fill="both", expand=True)
        self.tv.bind("<Double-1>", self.open_day)
        bf = ttk.Frame(self, padding=4)
        bf.pack(fill="x")
        ttk.Button(bf, text="Save (CSV)\u2026", command=self.save).pack(side="left")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        self.rows = []
        self.todo = list(app.dates)
        self.after(50, self.step_)

    def step_(self):
        app = self.app
        for _ in range(10):
            if not self.todo:
                self.lbl.configure(text="%d days checked; %d with problems" % (
                    len(self.rows), sum(1 for r in self.rows if r[-1] != "good")))
                return
            d = self.todo.pop(0)
            t, v = app.lib.day(d)
            q = quality_day(t, v, clip_of(app.lib, app.settings))
            tb, vb, _, _ = day_binned(app.lib, d, 60.0, clip_of(app.lib, app.settings))
            off = [] if q.get("flat") else find_tx_off(tb, vb, 60.0)
            lg = max([g[2] for g in q["gaps"]] + [0])
            verdict = []
            if q.get("flat"):
                verdict.append("no signal / receiver off")
            if q["coverage"] < 0.9:
                verdict.append("incomplete")
            if q["clipped"] > 2:
                verdict.append("clipped")
            if off:
                verdict.append("transmitter off %d\u00d7" % len(off))
            if any(abs(g[2] - 3600) < 30 for g in q["gaps"]):
                verdict.append("1-hour gap (clock change?)")
            row = (d.isoformat(), len(app.lib.files.get(d, [])), q["n"], "%.0f%%" % (100 * q["coverage"]),
                   len(q["gaps"]), period_words(lg) if lg else "-", q["clipped"], q["spikes"],
                   "%.0f" % (sum(b - a for a, b in off) / 60), ", ".join(verdict) or "good")
            self.rows.append(row)
            self.tv.insert("", "end", values=row)
            self.prog.step(1)
        self.after(1, self.step_)

    def open_day(self, e=None):
        sel = self.tv.selection()
        if sel:
            self.app.show_date(_dt.date.fromisoformat(self.tv.item(sel[0])["values"][0]))

    def save(self):
        save_rows_csv(self, "Save", ["date", "files", "samples", "coverage", "gaps", "longest_gap", "clipped",
                                     "spikes", "tx_off_min", "verdict"], self.rows,
                      "VLF data quality %s.csv" % date_tag())


# ---------------------------------------------------------------------------
SETTING_LIMITS = {"rx_lat": (-90, 90), "rx_lon": (-180, 180), "bin_s": (5, 900), "det_threshold": (1, 50),
                  "det_min_snr": (0, 100), "qdc_days": (1, 30), "terminator_min": (0, 240),
                  "match_before_min": (0, 180), "match_after_min": (0, 180), "cache_mb": (0, 65536)}
SETTING_LABELS = {"rx_lat": "Latitude", "rx_lon": "Longitude", "bin_s": "Analysis step (seconds)",
                  "det_threshold": "Trigger", "det_min_snr": "Smallest signal-to-noise", "qdc_days":
                  "Quiet-day curve days", "terminator_min": "Caution near sunrise/sunset",
                  "match_before_min": "GOES match (before)", "match_after_min": "GOES match (after)",
                  "cache_mb": "Memory for files (MB, 0 = automatic)"}


class SettingsDialog(tk.Toplevel):
    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Settings \u2013 %s" % PROGRAM)
        self.transient(app.root)
        s = app.settings
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        self.vars = {}

        def row(r, label, key, width=12, tip=""):
            ttk.Label(f, text=label).grid(row=r, column=0, sticky="w", pady=2)
            v = tk.StringVar(value=str(s.get(key, "")))
            ttk.Entry(f, textvariable=v, width=width).grid(row=r, column=1, sticky="w")
            if tip:
                ttk.Label(f, text=tip, foreground="#666").grid(row=r, column=2, sticky="w", padx=6)
            self.vars[key] = v
        ttk.Label(f, text="Receiver", font=("Segoe UI", 10, "bold")).grid(row=0, column=0, sticky="w")
        row(1, "Name", "rx_name", 30)
        row(2, "Latitude (\u00b0, north +)", "rx_lat", 12, "e.g. 52.5")
        row(3, "Longitude (\u00b0, east +, west \u2212)", "rx_lon", 12, "e.g. -1.5 for 1.5\u00b0 W")
        ttk.Label(f, text="Transmitter", font=("Segoe UI", 10, "bold")).grid(row=4, column=0, sticky="w", pady=(10, 0))
        self.txv = tk.StringVar()
        vals = ["%s  %.2f kHz  %s" % (t[0], t[1], t[2]) for t in TRANSMITTERS]
        cb = ttk.Combobox(f, textvariable=self.txv, values=vals, width=45, state="readonly")
        cb.grid(row=5, column=0, columnspan=3, sticky="w")
        self.txv.set(vals[int(s.get("tx_index", 0)) % len(vals)])
        ttk.Label(f, text="Detection", font=("Segoe UI", 10, "bold")).grid(row=6, column=0, sticky="w", pady=(10, 0))
        row(7, "Analysis step (seconds)", "bin_s", 8, "60 recommended")
        row(8, "Trigger: 3-minute change in robust \u03c3", "det_threshold", 8, "4 = default; lower finds more, "
                                                                                 "with more false alarms")
        row(9, "Smallest signal-to-noise kept", "det_min_snr", 8)
        ttk.Label(f, text="Direction of SIDs").grid(row=10, column=0, sticky="w")
        self.pol = tk.StringVar(value=s.get("det_polarity", "either"))
        ttk.Combobox(f, textvariable=self.pol, values=["either", "up", "down"], state="readonly",
                     width=8).grid(row=10, column=1, sticky="w")
        ttk.Label(f, text="At 23.4 kHz over a short path the signal can rise or fall during a SID.",
                  foreground="#666").grid(row=10, column=2, sticky="w", padx=6)
        row(11, "Quiet-day curve: days either side", "qdc_days", 8)
        self.past = tk.BooleanVar(value=bool(s.get("qdc_past_only")))
        ttk.Checkbutton(f, text="use only earlier days (for live use)", variable=self.past).grid(row=12, column=0,
                                                                                               sticky="w")
        row(13, "Caution near sunrise/sunset (minutes)", "terminator_min", 8)
        row(14, "GOES match: SID may start this many min before the flare", "match_before_min", 8)
        row(15, "GOES match: ...or this many min after the flare peak", "match_after_min", 8)
        row(16, "GOES satellites to try, in order", "goes_sats", 12, "18,19,16")
        row(17, "Receiver input limit (V) - samples at it are ignored", "adc_max", 8, "LabJack U3: 2.44")
        self.txauto = tk.BooleanVar(value=bool(s.get("tx_auto", True)))
        ttk.Checkbutton(f, text="Choose the transmitter from the channel name (multi-station receivers: loop, "
                        "SuperSID)", variable=self.txauto).grid(row=18, column=0, columnspan=3, sticky="w")
        ttk.Label(f, text="Clocks", font=("Segoe UI", 10, "bold")).grid(row=19, column=0, sticky="w", pady=(10, 0))
        self.spdbst = tk.BooleanVar(value=bool(s.get("spd_bst", False)))
        ttk.Checkbutton(f, text="UKRAA / Radio-SkyPipe times are UK clock time (BST in summer), not UT",
                        variable=self.spdbst).grid(row=20, column=0, columnspan=3, sticky="w")
        self.shotbst = tk.BooleanVar(value=bool(s.get("shot_bst", False)))
        ttk.Checkbutton(f, text="Screenshot (LRO 134 cm loop antenna) file-name times are UK clock time (BST in summer)",
                        variable=self.shotbst).grid(row=21, column=0, columnspan=3, sticky="w")
        ttk.Button(f, text="Screenshot settings\u2026", command=lambda: ShotSettingsDialog(self.app)).grid(
            row=22, column=0, sticky="w", pady=4)
        ttk.Label(f, text="Memory", font=("Segoe UI", 10, "bold")).grid(row=23, column=0, sticky="w", pady=(10, 0))
        row(24, "Memory for files held in memory (MB)", "cache_mb", 8,
            "0 = automatic (about a quarter of the RAM: %.0f MB now)" % (MEM_CAP["bytes"] / 2 ** 20))
        bf = ttk.Frame(f)
        bf.grid(row=30, column=0, columnspan=3, pady=10, sticky="e")
        ttk.Button(bf, text="Save", command=self.ok).pack(side="right")
        ttk.Button(bf, text="Cancel", command=self.destroy).pack(side="right", padx=6)
        self.cb_vals = vals

    def ok(self):
        s = self.app.settings
        new = {}
        try:                                    # check everything on a copy; change nothing until all is valid
            for k, v in self.vars.items():
                x = v.get().strip()
                if k in ("rx_name", "goes_sats"):
                    new[k] = x
                elif k in ("qdc_days", "cache_mb"):
                    fx = float(x)
                    if not math.isfinite(fx) or fx != int(fx):
                        raise ValueError("%s must be a whole number" % SETTING_LABELS.get(k, k))
                    new[k] = int(fx)
                else:
                    new[k] = float(x)
                    if not math.isfinite(new[k]):
                        raise ValueError("%s must be a number" % SETTING_LABELS.get(k, k))
            for k, (lo, hi) in SETTING_LIMITS.items():
                if k in new and not lo <= new[k] <= hi:
                    raise ValueError("%s must be between %g and %g" % (SETTING_LABELS.get(k, k), lo, hi))
        except (ValueError, OverflowError) as e:
            messagebox.showerror(PROGRAM, "Please check the numbers: %s" % e, parent=self)
            return
        s.update(new)
        s.update(normalise_settings(s))
        s["tx_index"] = self.cb_vals.index(self.txv.get()) if self.txv.get() in self.cb_vals else 0
        s["det_polarity"] = self.pol.get()
        s["qdc_past_only"] = self.past.get()
        s["rx_set"] = True
        clocks = (s.get("spd_bst"), s.get("shot_bst"))
        s["tx_auto"] = self.txauto.get()
        s["spd_bst"] = self.spdbst.get()
        s["shot_bst"] = self.shotbst.get()
        save_settings(s)
        set_shot_config(s)
        self.app.update_geom()
        self.destroy()
        if clocks != (s["spd_bst"], s["shot_bst"]) and self.app.lib.root:
            self.app.open_folder(self.app.lib.root)
            return
        if self.app.cur:
            self.app.show_date(self.app.cur, keep_view=True)


class SyntheticDialog(tk.Toplevel):
    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Synthetic data maker \u2013 %s" % PROGRAM)
        f = ttk.Frame(self, padding=10)
        f.pack()
        ttk.Label(f, text="Makes Radio-SkyPipe .spd files of made-up days with SIDs at known times, for practice,\n"
                  "teaching and checking the detector. A list of the SIDs put in is saved with them.").grid(
            row=0, column=0, columnspan=3, sticky="w")
        self.folder = tk.StringVar(value="D:\\VLF synthetic data")
        ttk.Label(f, text="Folder").grid(row=1, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.folder, width=40).grid(row=1, column=1)
        ttk.Button(f, text="\u2026", width=3, command=lambda: self.folder.set(
            filedialog.askdirectory(parent=self) or self.folder.get())).grid(row=1, column=2)
        self.start = tk.StringVar(value=_dt.date.today().replace(day=1).isoformat())
        ttk.Label(f, text="First day").grid(row=2, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.start, width=12).grid(row=2, column=1, sticky="w")
        self.ndays = tk.StringVar(value="20")
        ttk.Label(f, text="Number of days").grid(row=3, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.ndays, width=6).grid(row=3, column=1, sticky="w")
        self.rate = tk.StringVar(value="1.0")
        ttk.Label(f, text="SIDs per day (average)").grid(row=4, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.rate, width=6).grid(row=4, column=1, sticky="w")
        ttk.Button(f, text="Make", style="Big.TButton", command=self.make).grid(row=5, column=1, pady=8, sticky="w")

    def make(self):
        try:
            root = self.folder.get()
            d0 = _dt.date.fromisoformat(self.start.get())
            n = int(self.ndays.get())
            rate = float(self.rate.get())
            rng = np.random.default_rng(int(time.time()))
            truth = []
            for k in range(n):
                d = d0 + _dt.timedelta(days=k)
                st = self.app.geom.sun_times(d)["path_full_day"]
                sids = []
                if st[0] is not None:
                    for _ in range(rng.poisson(rate)):
                        s0 = rng.uniform(st[0] + 3600, st[1] - 3600)
                        A = rng.choice([-1, 1]) * rng.uniform(0.01, 0.08)
                        sids.append((s0, A, rng.uniform(3, 15), rng.uniform(10, 50)))
                        truth.append([d.isoformat(), fmt_hm(s0), "%.3f" % A, "%.1f" % sids[-1][2], "%.1f" % sids[-1][3]])
                t0 = day_start(d)
                off = (t0 + 7 * 3600, t0 + 8 * 3600) if rng.random() < 0.15 else None
                t, v = synthetic_day(d, self.app.geom, 5.0, sids, seed=k + 1000 * d.month, tx_off=off)
                sub = os.path.join(root, d.strftime("%y%m"), d.strftime("%y%m%d"))
                os.makedirs(sub, exist_ok=True)
                write_spd(os.path.join(sub, "UT%s000000_SYNTHETIC.spd" % d.strftime("%y%m%d")), t, v)
            import csv
            with open(os.path.join(root, "SIDs put in %s.csv" % date_tag()), "w", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["date", "start_UT", "amplitude_V", "rise_min", "decay_min"])
                w.writerows(truth)
            if messagebox.askyesno(PROGRAM, "%d days made in %s with %d SIDs.\n\nOpen them now?" % (n, root, len(truth)),
                                   parent=self):
                self.app.open_folder(root)
            self.destroy()
        except Exception as e:
            messagebox.showerror(PROGRAM, str(e), parent=self)


# ---------------------------------------------------------------------------
PY_DEFAULT = "3.12.9"
PACKAGES = ["%s%s" % (k, v) for k, v in PACKAGE_SPECS.items() if k != "scipy"]


def make_offline_archive(out_dir, pyver=PY_DEFAULT, arch="amd64", log=print):
    """ZIP with the Windows Python installer, every package wheel, the program and an
    install script, for a computer with no internet."""
    import subprocess
    import zipfile
    import shutil
    work = os.path.join(out_dir, "VLF_Analyser_%s_offline" % VERSION)
    os.makedirs(os.path.join(work, "wheels"), exist_ok=True)
    inst = "python-%s-%s.exe" % (pyver, arch)
    url = "https://www.python.org/ftp/python/%s/%s" % (pyver, inst)
    log("Downloading %s \u2026" % url)
    with urllib.request.urlopen(url, timeout=300) as r, open(os.path.join(work, inst), "wb") as f:
        shutil.copyfileobj(r, f)
    short = ".".join(pyver.split(".")[:2])
    plat = {"amd64": "win_amd64", "arm64": "win_arm64"}.get(arch, "win_amd64")
    exe = sys.executable
    if exe.lower().endswith("pythonw.exe"):
        exe = exe[:-5] + ".exe"
    cmd = [exe, "-m", "pip", "download", "--only-binary=:all:", "--platform", plat, "--python-version", short,
           "-d", os.path.join(work, "wheels")] + PACKAGES
    log("Downloading packages: %s" % " ".join(PACKAGES))
    r = subprocess.run(cmd, capture_output=True, text=True)
    log((r.stdout or "")[-2000:] + (r.stderr or "")[-2000:])
    if r.returncode != 0:
        raise RuntimeError("pip download failed")
    # exact versions and SHA-256 checksums of every file, so the offline install takes exactly these
    # wheels and pip refuses any file that has been changed or damaged
    wd = os.path.join(work, "wheels")
    req = []
    for fn in sorted(os.listdir(wd)):
        if fn.endswith(".whl"):
            parts = fn[:-4].split("-")
            h = sha256_file(os.path.join(wd, fn))
            req.append("%s==%s --hash=sha256:%s" % (parts[0].replace("_", "-"), parts[1], h))
    with open(os.path.join(work, "requirements-offline.txt"), "w") as f:
        f.write("\n".join(req) + "\n")
    me = os.path.abspath(sys.argv[0] if sys.argv[0].endswith(".py") else __file__)
    shutil.copy(me, os.path.join(work, "VLF_Analyser_%s.py" % VERSION))
    for h in program_home():
        for fn in ("VLF_Analyser_%s_Manual.pdf" % VERSION, "VLF_Analyser_%s_Manual.docx" % VERSION, "LICENSE.txt"):
            p = os.path.join(h, fn)
            if os.path.exists(p) and not os.path.exists(os.path.join(work, fn)):
                shutil.copy(p, work)
    with open(os.path.join(work, "Install VLF Analyser offline.bat"), "w") as f:
        f.write("@echo off\r\ncd /d \"%%~dp0\"\r\necho Installing Python %s (for this user) ...\r\n"
                "%s /passive InstallAllUsers=0 PrependPath=1 Include_tcltk=1 Include_launcher=1\r\n"
                "echo Installing packages from the wheels folder ...\r\n"
                "py -%s -m pip install --no-index --find-links wheels --require-hashes -r requirements-offline.txt\r\n"
                "echo Done. Start VLF Analyser with \"Start VLF Analyser (offline install).bat\".\r\npause\r\n" % (
                    pyver, inst, short))
    with open(os.path.join(work, "Start VLF Analyser (offline install).bat"), "w") as f:
        f.write("@echo off\r\ncd /d \"%%~dp0\"\r\nstart \"\" pyw -%s VLF_Analyser_%s.py %%*\r\n" % (short, VERSION))
    with open(os.path.join(work, "SHA256SUMS.txt"), "w") as f:
        for dp, dn, fn in os.walk(work):
            for x in sorted(fn):
                if x != "SHA256SUMS.txt":
                    full = os.path.join(dp, x)
                    f.write("%s  %s\n" % (sha256_file(full), os.path.relpath(full, work).replace(os.sep, "/")))
    zp = work + "_%s.zip" % date_tag()
    with zipfile.ZipFile(zp, "w", zipfile.ZIP_DEFLATED) as z:
        for dp, dn, fn in os.walk(work):
            for x in fn:
                full = os.path.join(dp, x)
                z.write(full, os.path.relpath(full, os.path.dirname(work)))
    log("Made %s" % zp)
    return zp


class OfflineDialog(tk.Toplevel):
    def __init__(self, app=None, root=None):
        tk.Toplevel.__init__(self, app.root if app else root)
        self.title("Make offline install archive \u2013 %s" % PROGRAM)
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Downloads the Python installer for Windows and every package VLF Analyser uses (numpy, "
                  "matplotlib, h5py)\nand puts them with the program in one ZIP. On a computer with no internet, unzip "
                  "it and double-click\n\"Install VLF Analyser offline.bat\".").pack(anchor="w")
        r = ttk.Frame(f)
        r.pack(fill="x", pady=6)
        self.pyv = tk.StringVar(value=PY_DEFAULT)
        ttk.Label(r, text="Python version").pack(side="left")
        ttk.Entry(r, textvariable=self.pyv, width=8).pack(side="left", padx=4)
        self.arch = tk.StringVar(value="amd64")
        ttk.Combobox(r, textvariable=self.arch, values=["amd64", "arm64"], width=7, state="readonly").pack(side="left")
        self.out = tk.StringVar(value="D:\\")
        ttk.Label(r, text="Save in").pack(side="left", padx=(10, 2))
        ttk.Entry(r, textvariable=self.out, width=30).pack(side="left")
        ttk.Button(r, text="\u2026", width=3, command=lambda: self.out.set(filedialog.askdirectory(parent=self) or
                                                                          self.out.get())).pack(side="left")
        ttk.Button(f, text="Make the archive", style="Big.TButton", command=self.go).pack(anchor="w")
        self.txt = ScrolledText(f, 12)
        self.txt.pack(fill="both", expand=True, pady=6)
        self.lines = []
        self.q = queue.Queue()
        self.after(200, self.poll)

    def go(self):
        out, pyv, arch = self.out.get(), self.pyv.get(), self.arch.get()   # read in the main thread

        def work():
            try:
                make_offline_archive(out, pyv, arch, lambda m: self.q.put(m))
                self.q.put("Finished.")
            except Exception as e:
                self.q.put("FAILED: %s" % e)
        threading.Thread(target=work, daemon=True).start()

    def poll(self):
        try:
            while True:
                self.lines.append(self.q.get_nowait())
                self.txt.set(["\n".join(self.lines)])
        except queue.Empty:
            pass
        try:
            self.after(300, self.poll)
        except tk.TclError:
            pass


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------
def fig_png(fig, dpi=110):
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    return buf.getvalue()


def write_document(path, blocks, title):
    """blocks: ('h1'|'h2'|'p'|'small', text) | ('img', png, caption) | ('table', header, rows).
    Writes HTML, or Word if the name ends in .docx (needs python-docx)."""
    if path.lower().endswith(".docx"):
        doc = []
        first = True
        for b in blocks:
            if b[0] == "h1" and first:
                doc.append(("title", b[1]))
                first = False
            elif b[0] in ("h1", "h2"):
                doc.append((b[0], b[1]))
            elif b[0] in ("p", "small"):
                for para_ in str(b[1]).split("\n\n"):
                    doc.append(("p", para_.strip()))
            elif b[0] == "img":
                doc.append(("fig", b[1], struct.unpack(">II", b[1][16:24]), b[2] if len(b) > 2 else ""))
            elif b[0] == "table":
                doc.append(("table", "", [str(h) for h in b[1]], [[str(v) for v in row] for row in b[2]]))
        render_docx(doc, path)
        return
    import base64
    import html as _h
    out = ["<!DOCTYPE html><html><head><meta charset='utf-8'><title>%s</title><style>body{font-family:Segoe UI,"
           "Arial,sans-serif;max-width:1000px;margin:30px auto;color:#222;line-height:1.45}h1{color:#1f4e9c}"
           "h2{color:#1f4e9c;border-bottom:1px solid #ddd;padding-bottom:3px;margin-top:28px}table{border-collapse:"
           "collapse;font-size:12px;margin:8px 0}td,th{border:1px solid #ccc;padding:3px 6px}th{background:#eef2f8}"
           "img{max-width:100%%;border:1px solid #eee}.small{font-size:12px;color:#555}.cap{font-style:italic;"
           "font-size:12px;color:#555}</style></head><body>" % _h.escape(title)]
    for b in blocks:
        if b[0] in ("h1", "h2"):
            out.append("<%s>%s</%s>" % (b[0], _h.escape(b[1]), b[0]))
        elif b[0] == "p":
            out.append("<p>%s</p>" % _h.escape(b[1]).replace("\n", "<br>"))
        elif b[0] == "small":
            out.append("<p class='small'>%s</p>" % _h.escape(b[1]).replace("\n", "<br>"))
        elif b[0] == "img":
            out.append("<p><img src='data:image/png;base64,%s'></p>" % base64.b64encode(b[1]).decode())
            if len(b) > 2 and b[2]:
                out.append("<p class='cap'>%s</p>" % _h.escape(b[2]))
        elif b[0] == "table":
            out.append("<table><tr>%s</tr>" % "".join("<th>%s</th>" % _h.escape(str(h)) for h in b[1]))
            for row in b[2]:
                out.append("<tr>%s</tr>" % "".join("<td>%s</td>" % _h.escape(str(v)) for v in row))
            out.append("</table>")
    out.append("</body></html>")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(out))


def ask_report_path(parent, name):
    types = [("Word (.docx)", "*.docx"), ("Web page (HTML)", "*.html")]
    return filedialog.asksaveasfilename(parent=parent, initialfile="%s %s.docx" % (name, date_tag()),
                                        defaultextension=".docx", filetypes=types)


def parts_text(parts):
    return "".join(p[0] if isinstance(p, tuple) else p for p in parts)


METHODS = ("Recordings were averaged into 1-minute steps after isolated spikes were removed (Hampel filter) and "
           "samples at the receiver's input limit were ignored. Periods when the transmitter was off the air were "
           "found as sudden drops to a low, quiet level and left out. A quiet-day curve (QDC) was made for each "
           "day as the median, minute by minute, of up to 7 days either side, shifted to the day's level; the "
           "residual is the signal minus the QDC. SID candidates were found where the 3-minute change of the "
           "smoothed residual exceeded a set number of robust standard deviations (median absolute deviation). "
           "For each candidate the start, peak, end (return to 15% of the change), rise and fall times, an "
           "exponential decay time and a signal-to-noise ratio were measured, and a score (0-100) was given from "
           "the signal-to-noise ratio, the shape (fast rise, slower fall), the fraction of the transmitter-receiver "
           "path in daylight (solar zenith angle below 90.8\u00b0 along the great circle), the distance from "
           "sunrise and sunset, and the quality of the exponential fit. Changes that happen at the same time with "
           "a similar size and steepness on 3 or more nearby days were marked as daily repeats (local "
           "interference or the sunrise/sunset pattern). GOES XRS X-ray flares (NOAA) were matched when a "
           "candidate started between 10 minutes before the flare began and 10 minutes after its peak. "
           "Importance follows the traditional duration classes (1- under 19 min to 3+ over 125 min).")


def make_day_report(app):
    dd = app.dd
    if dd is None:
        messagebox.showinfo(PROGRAM, "Open a day first.", parent=app.root)
        return
    p = ask_report_path(app.root, "VLF report %s" % dd.date.isoformat())
    if not p:
        return
    tx = app.tx()
    view = app.ax_main.get_xlim()
    app.ax_main.set_xlim(0, 24)
    png = fig_png(app.fig)
    app.ax_main.set_xlim(*view)
    app.canvas.draw()
    blocks = [("h1", "VLF report \u2013 %s" % dd.date.strftime("%d %B %Y")),
              ("p", "Transmitter %s %.2f kHz (%s) to %s (%.3f\u00b0, %.3f\u00b0); path %.0f km.\nMade by %s %s on "
               "%s." % (tx[0], tx[1], tx[2], app.settings.get("rx_name"), app.settings["rx_lat"],
                        app.settings["rx_lon"], app.geom.length_km, PROGRAM, VERSION,
                        _dt.date.today().strftime("%d %B %Y"))),
              ("img", png, "Top: signal (blue), every sample (grey), quiet-day curve (green). Middle: %s. Bottom: GOES "
               "X-rays. Yellow: path in daylight; coloured bands: SID candidates; dotted: sunrise/sunset." %
               app.lower_panel.get())]
    blocks.append(("h2", "SID candidates"))
    rows = [e.as_row() for e in app.visible_events()]
    if rows:
        blocks.append(("table", ["Start", "Peak", "End", "Rise min", "Fall min", "Change V", "dB", "S/N", "Score",
                                 "Verdict", "Imp.", "Def.", "GOES"], rows))
    else:
        blocks.append(("p", "No SID candidates."))
    if dd.flare_response:
        blocks.append(("h2", "GOES flares and the VLF response"))
        blocks.append(("table", ["Class", "Start", "Peak", "End", "Path lit", "VLF change V", "z", "Response"],
                       [[r["flare"]["cls"], fmt_hm(r["flare"].get("begin")), fmt_hm(r["flare"]["peak"]),
                         fmt_hm(r["flare"].get("end")), "%.0f%%" % (100 * r["daylight"]), "%+.4f" % r["change"],
                         "%.1f" % r["z"], "yes" if r["seen"] else "no"] for r in dd.flare_response]))
    blocks.append(("h2", "Statistics"))
    blocks.append(("p", app.stats_txt.get()))
    blocks.append(("h2", "Data quality"))
    blocks.append(("p", app.qual_txt.get()))
    blocks.append(("h2", "Method"))
    blocks.append(("small", METHODS))
    blocks.append(("small", "GOES data: %s." % ("; ".join(dd.goes.source) if dd.goes else "none")))
    blocks.append(("small", COPYRIGHT))
    try:
        write_document(p, blocks, "VLF report %s" % dd.date)
        app.log("Report saved: %s" % p)
        if messagebox.askyesno(PROGRAM, "Report saved:\n%s\n\nOpen it now?" % p, parent=app.root):
            open_path(p)
    except Exception as e:
        messagebox.showerror(PROGRAM, "Could not write the report:\n\n%s" % e, parent=app.root)


def survey_figures(app, r):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    figs = []
    s = survey_stats(r)
    dates = r["dates"]
    # overview heatmap
    f = Figure(figsize=(10, 5.5))
    FigureCanvasAgg(f)
    ax = f.add_subplot(111)
    n = int(DAY // float(r["settings"].get("bin_s", 60)))
    M = np.vstack([r["resid"][d][1] for d in dates]) if dates else np.zeros((1, n))
    fin = M[np.isfinite(M)]
    m = np.percentile(np.abs(fin), 98) if len(fin) else 1
    im = ax.imshow(M, aspect="auto", extent=[0, 24, len(dates), 0], cmap="RdBu_r", vmin=-m, vmax=m,
                   interpolation="nearest")
    f.colorbar(im, ax=ax, label="residual (V)")
    for d, e in s["good"]:
        ax.plot((e.peak - day_start(d)) / 3600, dates.index(d) + 0.5, "o", ms=4, mfc=verdict_colour(e), mec="k",
                mew=0.4)
    k = max(1, len(dates) // 20)
    ax.set_yticks(np.arange(0, len(dates), k) + 0.5)
    ax.set_yticklabels([dates[i].strftime("%d %b %y") for i in range(0, len(dates), k)], fontsize=7)
    ax.set_xlabel("Time of day (UT)")
    ax.set_title("Residual for every day with SID candidates (dots)", fontsize=10)
    f.tight_layout()
    figs.append((fig_png(f), "Figure 1. The VLF residual (signal minus quiet-day curve) for each day; dots mark SID "
                             "candidates (red: with a GOES flare at the same time, green: likely, orange: possible)."))
    if s["have_goes"]:
        f = Figure(figsize=(10, 4))
        FigureCanvasAgg(f)
        ax = f.add_subplot(121)
        cl = [c for c in ("B", "C", "M", "X") if s["eff"][c][1]]
        ax.bar(cl, [100 * s["eff"][c][2] for c in cl], color="#f39c12")
        for i, c in enumerate(cl):
            ax.text(i, 2, "%d/%d" % (s["eff"][c][0], s["eff"][c][1]), ha="center", fontsize=8)
        ax.set_ylim(0, 105)
        ax.set_ylabel("% with a VLF response")
        ax.set_title("Flares seen (path in daylight)", fontsize=9)
        ax2 = f.add_subplot(122)
        P = s["pairs"]
        if P:
            ax2.scatter([p[0] for p in P], [p[1] for p in P], color="#c0392b")
            ax2.set_xlabel("log10 GOES peak flux")
            ax2.set_ylabel("SID size (%s)" % s.get("amp_measure", "raw change"))
            ax2.set_title("Flare size and SID size", fontsize=9)
        f.tight_layout()
        figs.append((fig_png(f), "Figure 2. Left: share of GOES flares of each class that gave a VLF response while "
                                 "the path was in daylight. Right: GOES peak flux against SID size for matched "
                                 "events."))
    return figs, s


def make_survey_report(app, paper=False):
    r = app.survey
    if not r:
        messagebox.showinfo(PROGRAM, "Run a many-day survey first (Analyse > Many days: SID survey).", parent=app.root)
        return
    p = ask_report_path(app.root, ("Draft paper VLF SIDs" if paper else "VLF survey report"))
    if not p:
        return
    fs, s = survey_figure_set(app, r)
    order = ["overview", "best_day", "best_zoom", "efficiency", "sizes", "delay", "epoch"]
    figs = [(fs[k][0], "Figure %d. %s" % (n + 1, fs[k][1])) for n, k in enumerate([k for k in order if k in fs])]
    tx = r["tx"]
    d0, d1 = r["dates"][0], r["dates"][-1]
    nd = len(r["dates"])
    good, matched = s["good"], s["matched"]
    summ = parts_text(survey_summary_parts(r))
    blocks = []
    if paper:
        blocks.append(("h1", "Sudden ionospheric disturbances on %s %.1f kHz, %s to %s" % (
            tx[0], tx[1], d0.strftime("%B %Y"), d1.strftime("%B %Y"))))
        blocks.append(("p", "%s\nDRAFT made by %s %s on %s \u2013 check every number and statement before "
                            "submitting." % (AUTHOR, PROGRAM, VERSION, _dt.date.today().strftime("%d %B %Y"))))
        blocks.append(("h2", "Abstract"))
        coinc = s.get("coinc")
        blocks.append(("p", "The %s transmitter (%.1f kHz, %s) was recorded with a VLF receiver at %s on %d days. %d "
                       "sudden ionospheric disturbance (SID) candidates were found with the path in daylight, %d of "
                       "which coincided with GOES X-ray flares%s." % (
                           tx[0], tx[1], tx[2], app.settings.get("rx_name"), nd, len(good), len(matched),
                           (" (binomial test against chance: %s)" % p_words(coinc[3])) if coinc else "")))
        blocks.append(("h2", "Introduction"))
        blocks.append(("p", "Solar flares raise the X-ray flux reaching the Earth. X-rays shorter than about 1 nm "
                       "ionise the D region of the ionosphere (60\u201390 km) on the sunlit side, lowering the "
                       "reflection height of VLF waves travelling in the Earth-ionosphere waveguide and changing "
                       "the amplitude and phase received from distant transmitters - a sudden ionospheric "
                       "disturbance. Amateur VLF receivers can record these events and compare them with the "
                       "X-ray measurements of the GOES satellites."))
        blocks.append(("h2", "Equipment and method"))
        blocks.append(("p", "Receiver: %s at %.3f\u00b0, %.3f\u00b0. Transmitter: %s, %.2f kHz, %s (%.3f\u00b0, "
                       "%.3f\u00b0). Great-circle path length %.0f km. Recordings were made with Radio-SkyPipe and "
                       "analysed with %s %s." % (app.settings.get("rx_name"), r["rx"][0], r["rx"][1], tx[0], tx[1],
                                                 tx[2], tx[3], tx[4], app.geom.length_km, PROGRAM, VERSION)))
        blocks.append(("p", METHODS))
        blocks.append(("h2", "Results"))
    else:
        blocks.append(("h1", "VLF survey report: %s to %s" % (d0, d1)))
        blocks.append(("p", "%s %.2f kHz (%s) at %s. %d days. Made by %s %s on %s." % (
            tx[0], tx[1], tx[2], app.settings.get("rx_name"), nd, PROGRAM, VERSION,
            _dt.date.today().strftime("%d %B %Y"))))
    blocks.append(("p", summ))
    for png, cap in figs:
        blocks.append(("img", png, cap))
    blocks.append(("h2", "Table of SID candidates" if not paper else "Table 1. SID candidates"))
    blocks.append(("table", ["Date", "Start", "Peak", "End", "Rise", "Fall", "Change V", "S/N", "Score", "Verdict",
                             "Imp.", "GOES"],
                   [[d.isoformat(), fmt_hm(e.start), fmt_hm(e.peak), fmt_hm(e.end), "%.0f" % e.rise_min,
                     "%.0f" % e.decay_min, "%+.4f" % e.amp, "%.1f" % e.snr, "%.0f" % e.score, e.verdict, e.importance,
                     e.flare["cls"] if e.flare else ""] for d, e in good]))
    if paper:
        blocks.append(("h2", "Discussion"))
        txt = ("SIDs were seen only while the path was sunlit, as expected for X-ray ionisation of the D region. ")
        if "lag" in s:
            txt += ("The VLF peak followed the X-ray peak by a median of %.1f minutes, consistent with the "
                    "recombination time ('sluggishness') of the D region. " % s["lag"][0])
        if "spearman" in s:
            txt += ("Larger flares tended to give larger disturbances (Spearman r = %.2f, %s). " % (
                s["spearman"][0], p_words(s["spearman"][1])))
        txt += ("Small flares (B and low C class) are often lost in the day-to-day variation of the signal, so the "
                "detection rate rises with flare class. Changes repeating at the same time each day were traced to "
                "local interference or the sunrise/sunset pattern and excluded.")
        blocks.append(("p", txt))
        blocks.append(("h2", "Conclusions"))
        blocks.append(("p", "[Write the conclusions here.]"))
        blocks.append(("h2", "Acknowledgements"))
        blocks.append(("p", "GOES X-ray data courtesy of NOAA (National Centers for Environmental Information and the "
                       "Space Weather Prediction Center). The UKRAA VLF receiver design is by the UK Radio Astronomy "
                       "Association."))
        blocks.append(("h2", "References"))
        blocks.append(("p", "Mitra, A. P. (1974). Ionospheric Effects of Solar Flares. Reidel, Dordrecht.\n"
                       "Thomson, N. R., Rodger, C. J. & Clilverd, M. A. (2005). Large solar flares and their "
                       "ionospheric D region enhancements. J. Geophys. Res. 110, A06306.\n"
                       "Scherrer, D. et al. (2008). Distributing space weather monitoring instruments and "
                       "educational materials worldwide for IHY 2007: The AWESOME and SID project. Adv. Space Res. "
                       "42, 1777-1785.\n"
                       "NOAA NCEI: GOES-R Series XRS Level 2 data user's guide."))
    blocks.append(("small", COPYRIGHT))
    try:
        write_document(p, blocks, "VLF survey")
        app.log("Saved %s" % p)
        if messagebox.askyesno(PROGRAM, "Saved:\n%s\n\nOpen it now?" % p, parent=app.root):
            open_path(p)
    except Exception as e:
        messagebox.showerror(PROGRAM, "Could not write the report:\n\n%s" % e, parent=app.root)


# ---------------------------------------------------------------------------
# Texts
# ---------------------------------------------------------------------------
ABOUT_TEXT = """## %s %s  (%s)
BETA - see the disclaimer below.
Analysis of VLF receiver recordings (UKRAA VLF receiver, LRO 134 cm loop antenna screenshots, SuperSID): sudden ionospheric
disturbance (SID) detection, GOES X-ray flare comparison, statistics, FFT and spectra, many-day surveys and reports.

Author: %s
%s

This program is free software: you can redistribute it and/or modify it under the terms of the GNU Affero
General Public License as published by the Free Software Foundation, version 3. It is distributed WITHOUT ANY
WARRANTY. See LICENSE.txt.

Designed to run under Windows 10 and Windows 11.

## Disclaimer
"""+DISCLAIMER.replace("%", "%%")+"""

## Acknowledgements
GOES X-ray data: NOAA National Centers for Environmental Information (GOES-R XRS science files) and the NOAA
Space Weather Prediction Center (real-time lists); flare lists for past dates without h5py come from the
Heliophysics Event Knowledgebase (LMSAL). Ideas for features came from Tweako Pico (A. Thornett), Radio-SkyPipe
(Radio-Sky Publishing), SuperSID (Stanford SOLAR Center / AAVSO) and the UKRAA VLF receiver notes. No code from
any of them is included.

## This computer
Python %s, numpy %s, matplotlib %s, h5py/netCDF4: %s
"""

SCREENSHOT_HOWTO = """## How the LRO 134 cm loop antenna screenshots are turned into a day of data

The LRO 134 cm loop antenna records with a sound card and a strip-chart program that saves a picture (a
screenshot) of its chart every hour. A picture holds no numbers and no hidden time stamps, so VLF Analyser
rebuilds the measurements from what it can see, in five steps.

### 1. The time comes from the file NAME
A picture is used only if its name matches the pattern in Tools > Screenshot settings (normally
plotDDMMYY-HHMM, e.g. plot291126-1200.jpg = 29 Nov 2026, 12:00). That time is taken to be the RIGHT-HAND
(newest) edge of the chart, i.e. when the picture was saved. The file's own date (modified/created) and any
other metadata are NOT used - they change when files are copied. If the names are written in UK clock time,
tick "file-name times are UK clock time (BST in summer)" in Settings so they are turned into UT.
Other names (e.g. DDMMYY-HHMM_e.jpg spectrum pictures, p6021513.jpg, annotated pictures) are left out.

### 2. The size of the picture gives the chart area
The chart software draws a bigger chart when its window is bigger, so the picture size tells the program where
the plot area is. Built in: 710x351, 999x569, 999x592, 1432x931, 1895x504 and 1895x644 pixels; for any other
size the plot frame is found from the chart's light grid lines. The bottom of the plot area is 0 and the top
is 100 (the chart's signal-level scale).

### 3. Ten seconds per pixel
The chart scrolls one pixel every 10 seconds, so the chart's width gives the time it covers:
  710 wide  -> 555 px  = 1 h 32 min        999 wide  -> 844 px  = 2 h 21 min
  1432 wide -> 1277 px = 3 h 33 min        1895 wide -> 1759 px = 4 h 53 min
The left edge is therefore (time in the name) minus (width x 10 s). "Check the time scale" in Screenshot
settings measures the seconds per pixel by lining up two overlapping pictures; change it there if the chart
scrolls at another speed.

### 4. Each station is a colour
Each station's trace has its own colour (18k3 yellow, 19k6 green, 20k27 cyan, 20k9 dark red, 23k4 magenta,
22k12 navy, 15k99 orange...). In every pixel column the program finds the pixels of that colour - allowing for
faint, anti-aliased lines on the grey background - and turns their height into a level from 0 to 100. That
gives one reading every 10 seconds for every station. A station drawn in less than 15 % of a picture is taken
as absent from it.

### 5. The pictures are joined into one UT day
Every picture that overlaps the day is read; readings outside 00:00-24:00 UT are dropped; the rest are put in
time order. Where two pictures overlap, the same 10-second times appear twice and one copy is kept. Where the
pictures do not reach each other there is a gap - nothing is invented. From then on the day is handled
exactly like the UKRAA and SuperSID data: 1-minute averages, the quiet-day curve, SID detection and GOES
matching. Each picture, once read, is kept in a cache (%USERPROFILE%\\.vlf_analyser\\shot_cache), so a day
opens almost at once the second time.

### Will other pictures work?
Yes, from any VLF receiver or program, if:
  - the chart is a time strip chart with a FIXED vertical scale (no auto-scaling) - set the top and bottom
    values in Screenshot settings if they are not 100 and 0;
  - it scrolls at a constant, known number of seconds per pixel;
  - each station is drawn in its own colour on a plain background (set the colours in Screenshot settings);
  - the file name holds the date and time of the right-hand edge (any order - set the pattern);
  - pictures of the same size have the chart in the same place (true for screenshots of one window).
It will not work with waterfall/spectrum pictures, auto-scaled charts, or charts whose time can only be read
from the axis labels (the program does not read text in pictures).

### Saving less often than every hour
Any saving interval works, as long as each picture covers at least the time since the previous one:
  - hourly with a 1 h 32 min chart: continuous, with overlap (as now);
  - every 4 hours with a 1 h 32 min chart: only 1 h 32 min of every 4 hours - gaps of 2 h 28 min;
  - every 4 hours with a 4 h 53 min chart (a wider window): continuous.
So when saving less often, make the chart window wider (or slow its scrolling and change the seconds per
pixel to match) so that one picture spans the whole interval, preferably with a few minutes to spare.
"""

GETTING_STARTED = """## Getting started (the manual's Step-by-step guide has pictures of every step)
1. Start: the start screen shows the version and the BETA notice. The first time, enter your receiver's
   latitude and longitude (west negative) and transmitter (Tools > Settings later).
2. File > Open data folder: choose the folder of recordings (all sub-folders are searched). A progress window
   shows the files read; large folders can take minutes - the program is still working.
3. The newest day with an hour or more of data opens: top panel the signal with the quiet-day curve (green
   dashes) and daylight shaded yellow, middle the residual, bottom the GOES X-rays and flares.
4. Move: Day buttons, Page Up / Page Down or the date box. Zoom: mouse wheel, View menu; double-click for the
   whole day. The Smooth box smooths what is drawn.
5. Read the Interpretation tab: what the day shows, its SIDs and flares, cautions, and how far to trust it.
6. SID candidates are listed under the chart; click one to highlight it, double-click to zoom. A SID at a GOES
   flare in daylight says "SID - GOES flare at the same time" (a coincidence in time, not proof).
7. Stations: choose one in the Station box (second toolbar row; ◀ ▶ step through them). File > Add another receiver's folder loads more receivers;
   File > Receivers loaded names them and sets their positions.
8. Analyse > SIDs matching GOES flares: every SID on every receiver and station at a GOES flare;
   click > show for its trace with the SID and the flare marked.
9. If a Data warning pops up, the day has dropouts or steps made by the equipment: SIDs next to them are
   marked Doubtful. Write notes in the Logbook tab.
10. Many days: Multi-day chart, Thumbnails, Overview picture, SID survey with GOES comparison (then
    statistics, superposed epoch analysis and reports). Spectra: Time series and FFT, Spectrogram.
11. Report menu: day and survey reports, draft paper, presentation and poster.
12. Help > Send feedback (or the yellow Feedback button) reports a problem to contact@astronomy.me.uk;
    F12 saves a picture of any window.

## Three kinds of receiver
UKRAA VLF receiver (one station, Radio-SkyPipe .spd files): open the folder of month folders.
LRO 134 cm loop antenna with a sound card (several stations, hourly screenshots plotDDMMYY-HHMM.jpg): open the folder of
   pictures. Each picture is read back colour by colour (Tools > Screenshot settings) and the hours are joined
   into whole days. Analyse > Day mosaic shows the original pictures joined into one day.
SuperSID (several stations, .csv files from the Stanford SOLAR Center / AAVSO software): open the folder.
For several stations choose one in the Station box (its transmitter is chosen from its name), or use
Analyse > All stations to see every station of a day and find SIDs seen on several stations at once.

## Colours
Green band: strong SID candidate; red: with a GOES flare at the same time; orange: possible; grey: unlikely
(shown if View > Show unlikely candidates). Hatched grey: transmitter off; cross-hatched grey: signal dropout;
grey dashed line: sudden step. Yellow background: path in daylight.
"""

ABOUT_SID = """## VLF and sudden ionospheric disturbances
Very low frequency (VLF, 3-30 kHz) signals from naval transmitters such as DHO38 (23.4 kHz, Rhauderfehn,
Germany) travel thousands of kilometres between the ground and the bottom of the ionosphere, which acts as
the ceiling of a waveguide. By day the ceiling is the D region (about 70 km), made by the sun's X-rays and
ultraviolet; at night the D region disappears and the signal reflects higher (about 85-90 km) from the E region.

The daily pattern: a steady daytime level, a more variable night level, and dips at sunrise and sunset when the
path is partly lit and the signal arrives by two routes that partly cancel.

A solar flare increases the X-rays (0.1-0.8 nm, measured by the GOES satellites) within minutes. On the sunlit
side of the Earth this ionises the D region more strongly and lowers the ceiling, changing the strength (and
phase) of the VLF signal: a sudden ionospheric disturbance (SID). The VLF change starts with the flare, peaks a
few minutes after the X-ray peak (the ionosphere is 'sluggish') and recovers over tens of minutes. Whether the
signal goes up or down depends on the path length and frequency - on a short path like DHO38 to the UK it can
do either.

Flare classes by peak X-ray flux (W/m2): A < 1e-7 < B < 1e-6 < C < 1e-5 < M < 1e-4 < X. C-class flares and larger
usually give a SID that a good receiver can see; B-class flares rarely do.
"""

ABOUT_DETECT = """## How SIDs are recognised
1. Every recording is averaged into 1-minute steps; spikes and samples at the input limit are removed, and
   periods when the transmitter was off (sudden drop to a low quiet level) are left out.
2. A quiet-day curve is made from the same minutes of the 7 days either side (median), and subtracted: the
   residual shows what is unusual about the day.
3. A candidate starts where the residual rises (or falls) over 3 minutes by more than 4 robust standard
   deviations (adjustable in Settings). Its start, peak and end (back to 15 % of the change) are found.
4. Score out of 100: signal-to-noise (35), shape - faster rise than fall (15), a rise of 2-40 minutes (15),
   the path in daylight (20), away from sunrise and sunset (5), a clean exponential fall (10).
   Limits: path dark - at most 30; within the sunrise/sunset caution time - at most 44; falls faster than it
   rose - at most 50; the same change at the same time on 3 or more nearby days - at most 25 ('repeats daily').
5. With GOES data: a candidate is linked to a flare if it starts between 10 minutes before the flare begins and
   10 minutes after its peak (adjustable); a linked candidate gains 15 points and is marked 'GOES flare at the same time'
   (a time coincidence, not independent proof). The VLF-only score is kept for statistics.
   For every flare the change in the residual is also measured directly (z = change / noise; |z| >= 3 = response).
6. Verdict: GOES flare at the same time / likely (score >= 70) / possible (45-69) / unlikely. Importance is from the
   duration (1- under 19 min ... 3+ over 125 min) and definiteness (0-5) from the score.
"""

GOES_ABOUT = """## GOES X-ray data sources (tried in this order)
1. NOAA NCEI GOES-R XRS science files (1-minute averages and the flare summary), any date since 2017, for the
   GOES satellites set in Settings (18, 19, 16). These are netCDF-4 files and need the h5py package.
2. NOAA SWPC real-time JSON (last 7 days only): X-ray flux and flare list from the primary GOES satellite.
3. The Heliophysics Event Knowledgebase (HEK, LMSAL): the SWPC GOES flare list for any date (flare times and
   classes only, no X-ray curve).
Downloads are kept in the program folder (.vlf_analyser\\goes_cache) so each day is fetched only once.
You can also open files saved yourself: NOAA .nc files, SWPC .json files, or a CSV with columns
begin, peak, end, class  (or  time, flux).
"""





# ===========================================================================
# V1.1: day chart window, thumbnails, multi-day comparison, poster, presentation
# ===========================================================================
def goes_known(app, d):
    """GOES data already in hand for a day (survey, downloads or a file) - no download."""
    g = app.goes_for(d)
    if g is None and app.survey and d in app.survey["goes"]:
        g = app.survey["goes"][d]
    return g


class DayChartWindow(tk.Toplevel):
    """One day's chart in a window of its own (from the survey, thumbnails or overview)."""

    def __init__(self, app, d, span=None, event=None):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.d = d
        self.title("%s – %s – %s" % (d.strftime("%A %d %B %Y"), receiver_kind(app.lib, d), PROGRAM))
        self.geometry("1250x820")
        if not hasattr(app, "linked_windows"):
            app.linked_windows = []
        app.linked_windows.append(self)
        self.bind("<Destroy>", lambda e: (e.widget is self and self in app.linked_windows and
                                          app.linked_windows.remove(self)))
        tb = ttk.Frame(self, padding=4)
        tb.pack(fill="x")
        ttk.Button(tb, text="Whole day", command=lambda: self.setx(0, 24)).pack(side="left")
        ttk.Button(tb, text="Zoom +", command=lambda: self.zoom(0.5)).pack(side="left")
        ttk.Button(tb, text="Zoom −", command=lambda: self.zoom(2)).pack(side="left")
        ttk.Button(tb, text="Daylight", command=self.daylight).pack(side="left")
        ttk.Button(tb, text="Get GOES", command=self.get_goes).pack(side="left", padx=6)
        ttk.Button(tb, text="Open in the main window", command=self.to_main).pack(side="left")
        ttk.Button(tb, text="Save picture…", command=self.save).pack(side="left", padx=6)
        self.lbl = ttk.Label(tb, text="")
        self.lbl.pack(side="left", padx=8)
        self.fig = Figure(figsize=(12, 6.5), dpi=96, facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        nt = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
        nt.update()
        nt.pack(side="bottom", fill="x")
        self.info = ScrolledText(self, 6)
        self.info.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("scroll_event", self.on_scroll)
        self.canvas.mpl_connect("button_press_event", lambda e: self.setx(0, 24) if e.dblclick else None)
        self.event = event
        self.analyse()
        if span:
            self.setx(*span)

    def analyse(self, goes=None):
        app = self.app
        g = goes or goes_known(app, self.d)
        self.dd = analyse_day(app.lib, self.d, app.geom, app.settings, g)
        sel = None
        if self.event is not None:
            for e in self.dd.events:
                if abs(e.start - self.event.start) < 180:
                    sel = e
        self.sel = sel
        self.redraw()

    def redraw(self):
        view = self.ax.get_xlim() if hasattr(self, "ax") else (0, 24)
        self.fig.clear()
        evs = [e for e in self.dd.events if e.score >= 45 or e.flare is not None or e is self.sel]
        self.ax, a2, a3 = draw_day(self.fig, self.dd, self.app.geom, self.app.settings,
                                   {"events": evs, "selected": self.sel, "mode": self.app.lower_panel.get()})
        self.ax.set_xlim(*view)
        self.canvas.draw()
        parts = [("SID candidates on %s\n" % self.d, "h")]
        for e in evs:
            txt = "%s\u2013%s UT, peak %s: %s (score %.0f), change %+.4f V, rise %.0f min, fall %.0f min. %s\n" % (
                fmt_hm(e.start), fmt_hm(e.end), fmt_hm(e.peak), e.verdict, e.score, e.amp, e.rise_min, e.decay_min,
                e.goes_text)
            parts.append((txt, "b") if e is self.sel else txt)
        if not evs:
            parts.append("None.\n")
        parts.append("\n")
        try:
            rx = self.app.lib.station_receiver(self.app.channel_name) if self.app.channel_name else ""
            parts += interp_parts(interpret_day(self.dd, self.app.geom, self.app.settings, get_note(rx, self.d)),
                                  getattr(self.dd, "warnings", []))
        except Exception as e:
            parts.append("(interpretation not available: %s)\n" % e)
        self.info.set(parts)

    def setx(self, a, b):
        self.ax.set_xlim(max(0, a), min(24, b))
        self.canvas.draw()

    def zoom(self, f, c=None):
        a, b = self.ax.get_xlim()
        c = (a + b) / 2 if c is None else c
        w = min(24, max(5 / 60, (b - a) * f))
        a = c - (c - a) * w / (b - a)
        a = min(max(0, a), 24 - w)
        self.setx(a, a + w)

    def on_scroll(self, e):
        if e.inaxes is not None and e.xdata is not None:
            self.zoom(0.7 if e.button == "up" else 1 / 0.7, e.xdata)

    def daylight(self):
        h = (self.dd.tb - day_start(self.d)) / 3600
        lit = np.where(self.dd.dlit > 0)[0]
        if len(lit):
            self.setx(h[lit[0]] - 0.5, h[lit[-1]] + 0.5)

    def get_goes(self):
        self.lbl.configure(text="Getting GOES data …")
        q = queue.Queue()
        settings = dict(self.app.settings)

        def work():
            try:
                q.put(get_goes_day(self.d, settings))
            except Exception as e:
                q.put(e)
        threading.Thread(target=work, daemon=True).start()

        def check():
            try:
                g = q.get_nowait()
            except queue.Empty:
                self.after(300, check)
                return
            if isinstance(g, Exception):
                self.lbl.configure(text="GOES download failed: %s" % g)
                return
            self.app.goes_cache[self.d] = g
            self.lbl.configure(text="; ".join(g.source[-2:]) or "no GOES data found")
            self.analyse(g)
        self.after(300, check)

    def to_main(self):
        view = self.ax.get_xlim()
        self.app.show_date(self.d, then=lambda: (self.app.ax_main.set_xlim(*view), self.app.canvas.draw()))

    def save(self):
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".png",
                                         initialfile="VLF_%s %s.png" % (self.d.isoformat(), date_tag()),
                                         filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if p:
            self.fig.savefig(p, dpi=150)
            write_provenance_for(self, p, "chart")


def event_span(d, e, pad_min=60):
    t0 = day_start(d)
    a, b = (e.start - t0) / 3600, (e.end - t0) / 3600
    pad = max(pad_min / 60.0, (b - a) * 0.8)
    return a - pad, b + pad


# ---------------------------------------------------------------------------
class ThumbnailWindow(tk.Toplevel):
    """Small charts of many days on one page; click one to open it."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Thumbnails of many days – %s" % PROGRAM)
        self.geometry("1350x900")
        c = ttk.Frame(self, padding=6)
        c.pack(fill="x")
        self.rng = date_range_picker(c, app, 31)
        self.rng.pack(side="left")
        self.val = tk.StringVar(value="Signal")
        ttk.Combobox(c, textvariable=self.val, values=["Signal", "Residual", "Signal minus day median"], width=22,
                     state="readonly").pack(side="left", padx=6)
        self.cols = tk.StringVar(value="6")
        ttk.Label(c, text="across").pack(side="left")
        ttk.Combobox(c, textvariable=self.cols, values=["3", "4", "5", "6", "7", "8"], width=3,
                     state="readonly").pack(side="left")
        self.rows = tk.StringVar(value="5")
        ttk.Label(c, text="down").pack(side="left")
        ttk.Combobox(c, textvariable=self.rows, values=["2", "3", "4", "5", "6", "7"], width=3,
                     state="readonly").pack(side="left")
        self.same = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="same scale", variable=self.same).pack(side="left", padx=6)
        self.mark = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="mark SIDs and flares", variable=self.mark).pack(side="left")
        ttk.Button(c, text="Draw", style="Big.TButton", command=self.start).pack(side="left", padx=8)
        ttk.Button(c, text="◀ Page", command=lambda: self.page_step(-1)).pack(side="left")
        ttk.Button(c, text="Page ▶", command=lambda: self.page_step(1)).pack(side="left")
        self.lbl = ttk.Label(c, text="")
        self.lbl.pack(side="left", padx=8)
        self.fig = Figure(figsize=(13, 8.2), dpi=96, facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("button_press_event", self.click)
        bf = ttk.Frame(self, padding=4)
        bf.pack(fill="x")
        ttk.Label(bf, text="Click a thumbnail to open that day in its own window; double-click to open it in the "
                  "main window.", foreground="#555").pack(side="left")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        ttk.Button(bf, text="Save this page…", command=self.save).pack(side="right", padx=4)
        self.cache = {}
        self.page = 0
        self.after(100, self.start)

    def day_series(self, d):
        if d in self.cache:
            return self.cache[d]
        app = self.app
        if app.survey and d in app.survey["resid"] and self.val.get() == "Residual":
            tb, y, dl = app.survey["resid"][d]
        else:
            step = 300.0
            tb, vb, t, v = day_binned(app.lib, d, step, clip_of(app.lib, app.settings))
            q = (np.nanpercentile(vb, [5, 95]) if np.isfinite(vb).any() else (0, 0))
            y, _ = clean_binned(tb, vb, step, q[1] - q[0] < 0.008)
            dl = app.geom.daylight_fraction(tb, GROUND_SZA)
            if self.val.get() == "Residual":
                dd = analyse_day(app.lib, d, app.geom, app.settings)
                tb, y, dl = dd.tb, dd.resid, dd.daylight
            elif self.val.get().startswith("Signal minus"):
                y = y - (np.nanmedian(y) if np.isfinite(y).any() else 0)
        self.cache[d] = (tb, y, dl)
        return self.cache[d]

    def start(self):
        self.dates = self.rng.get()
        self.cache = {}
        self.page = 0
        self.draw()

    def page_step(self, k):
        n = int(self.cols.get()) * int(self.rows.get())
        if 0 <= (self.page + k) * n < len(getattr(self, "dates", [])):
            self.page += k
            self.draw()

    def draw(self):
        app = self.app
        nc, nr = int(self.cols.get()), int(self.rows.get())
        per = nc * nr
        ds = self.dates[self.page * per:(self.page + 1) * per]
        pages = max(1, (len(self.dates) + per - 1) // per)
        self.lbl.configure(text="page %d of %d (%d days)" % (self.page + 1, pages, len(self.dates)))
        self.fig.clear()
        self.axmap = {}
        if not ds:
            self.canvas.draw()
            return
        series = [self.day_series(d) for d in ds]
        allv = np.concatenate([s[1][np.isfinite(s[1])] for s in series if np.isfinite(s[1]).any()] or [np.zeros(1)])
        lo, hi = np.percentile(allv, [0.5, 99.5]) if len(allv) > 2 else (0, 1)
        survey_ev = {}
        if app.survey:
            for d, e in app.survey["events"]:
                if (e.score >= 45 or e.flare is not None) and not getattr(e, "recurring", 0):
                    survey_ev.setdefault(d, []).append(e)
        for k, (d, (tb, y, dl)) in enumerate(zip(ds, series)):
            ax = self.fig.add_subplot(nr, nc, k + 1)
            self.axmap[ax] = d
            h = (tb - day_start(d)) / 3600
            ax.fill_between(h, 0, 1, where=dl >= 0.999, transform=ax.get_xaxis_transform(), color=COL["day"], lw=0)
            ax.plot(h, smooth_display(y, float(app.settings.get("bin_s", 60)), app.settings),
                    color=COL["res"] if self.val.get() == "Residual" else COL["sig"], lw=0.6)
            if self.mark.get():
                for e in survey_ev.get(d, []):
                    ax.axvspan((e.start - day_start(d)) / 3600, (e.end - day_start(d)) / 3600, color=verdict_colour(e),
                               alpha=0.35, lw=0)
                g = goes_known(app, d)
                if g is not None:
                    for f in g.flares:
                        if f["cls"][:1] in ("M", "X") or (f["cls"][:1] == "C" and class_to_flux(f["cls"]) >= 5e-6):
                            ax.axvline((f["peak"] - day_start(d)) / 3600, color=COL["xray"], lw=0.7)
            ax.set_xlim(0, 24)
            if self.same.get() and hi > lo:
                ax.set_ylim(lo - 0.05 * (hi - lo), hi + 0.05 * (hi - lo))
            ax.set_xticks([0, 6, 12, 18, 24])
            ax.tick_params(labelsize=6, length=2)
            if k < len(ds) - nc:
                ax.set_xticklabels([])
            if k % nc:
                ax.set_yticklabels([])
            n_s = len(survey_ev.get(d, []))
            ax.set_title("%s%s" % (d.strftime("%a %d %b %Y"), ("  • %d SID%s" % (n_s, "s" if n_s > 1 else ""))
                                   if n_s else ""), fontsize=7.5, pad=2,
                         color=COL["confirmed"] if n_s else "#222")
            if not np.isfinite(y).any():
                ax.text(0.5, 0.5, "no signal", ha="center", va="center", transform=ax.transAxes, fontsize=7,
                        color="#999")
        sl = smooth_label(app.settings)
        self.fig.suptitle("%s – %s, %s%s – yellow: path in daylight; bands: survey SIDs; red lines: GOES flares "
                          "≥ C5" % (receiver_kind(app.lib), self.val.get(), app.tx()[0],
                                     (" (" + sl + ")") if sl else ""), fontsize=9)
        self.fig.subplots_adjust(left=0.04, right=0.99, top=0.93, bottom=0.04, wspace=0.08, hspace=0.42)
        self.canvas.draw()

    def click(self, e):
        d = self.axmap.get(e.inaxes) if hasattr(self, "axmap") else None
        if d is None:
            return
        if e.dblclick:
            self.app.show_date(d)
        else:
            DayChartWindow(self.app, d)

    def save(self):
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".png",
                                         initialfile="VLF thumbnails page %d %s.png" % (self.page + 1, date_tag()),
                                         filetypes=[("PNG", "*.png"), ("PDF", "*.pdf")])
        if p:
            self.fig.savefig(p, dpi=150)
            write_provenance_for(self, p, "chart")


# ---------------------------------------------------------------------------
def trace_values(app, d, value, part, h0, h1):
    """Values of one day for comparison: (time-of-day hours, values, day results)."""
    dd = analyse_day(app.lib, d, app.geom, app.settings, goes_known(app, d))
    y = dd.resid.copy() if value == "Residual" else dd.vclean.copy()
    if value.startswith("Signal minus"):
        y = y - np.nanmedian(y) if np.isfinite(y).any() else y
    h = (dd.tb - day_start(d)) / 3600
    if part == "Whole path in daylight":
        m = dd.daylight >= 0.999
    elif part == "Night":
        m = dd.dlit <= 0.001
    elif part == "Hours chosen":
        m = (h >= h0) & (h <= h1)
    else:
        m = np.ones(len(y), bool)
    y[~m] = np.nan
    return h, y, dd


class CompareWindow(ChartWindow):
    """Compare two or more days: statistics of each, tests across all of them and between each pair."""

    def __init__(self, app):
        ChartWindow.__init__(self, app, "Compare days", figsize=(11, 6))
        c = self.ctrl
        f = ttk.Frame(c)
        f.pack(side="left", anchor="n")
        ttk.Label(f, text="Days (Ctrl/Shift+click, 2 or more):").pack(anchor="w")
        fl = ttk.Frame(f)
        fl.pack()
        self.lb = tk.Listbox(fl, selectmode="extended", height=7, width=14, exportselection=False)
        sb = ttk.Scrollbar(fl, command=self.lb.yview)
        self.lb.configure(yscrollcommand=sb.set)
        self.lb.pack(side="left")
        sb.pack(side="left", fill="y")
        for d in app.dates:
            self.lb.insert("end", d.isoformat())
        if app.cur in app.dates:
            i = app.dates.index(app.cur)
            for k in range(max(0, i - 2), i + 1):
                self.lb.selection_set(k)
            self.lb.see(i)
        g = ttk.Frame(c)
        g.pack(side="left", anchor="n", padx=10)
        self.val = tk.StringVar(value="Signal")
        ttk.Label(g, text="Values").grid(row=0, column=0, sticky="w")
        ttk.Combobox(g, textvariable=self.val, values=["Signal", "Residual", "Signal minus day median"],
                     state="readonly", width=22).grid(row=0, column=1, sticky="w")
        self.part = tk.StringVar(value="Whole path in daylight")
        ttk.Label(g, text="Part of the day").grid(row=1, column=0, sticky="w")
        ttk.Combobox(g, textvariable=self.part, values=["Whole day", "Whole path in daylight", "Night",
                                                        "Hours chosen"], state="readonly",
                     width=22).grid(row=1, column=1, sticky="w")
        self.h0 = tk.StringVar(value="10")
        self.h1 = tk.StringVar(value="14")
        hf = ttk.Frame(g)
        hf.grid(row=2, column=1, sticky="w")
        ttk.Label(g, text="Hours (UT)").grid(row=2, column=0, sticky="w")
        ttk.Entry(hf, textvariable=self.h0, width=5).pack(side="left")
        ttk.Label(hf, text="to").pack(side="left")
        ttk.Entry(hf, textvariable=self.h1, width=5).pack(side="left")
        self.view = tk.StringVar(value="Traces")
        ttk.Label(g, text="Chart").grid(row=3, column=0, sticky="w")
        ttk.Combobox(g, textvariable=self.view, values=["Traces", "Box plots", "Distributions",
                                                        "Similarity of shapes"], state="readonly",
                     width=22).grid(row=3, column=1, sticky="w")
        ttk.Button(c, text="Compare", style="Big.TButton", command=self.run).pack(side="left", padx=8, anchor="n")
        ttk.Button(self.btns, text="Save results (CSV)…", command=self.save_csv).pack(side="left")
        self.rows = []
        self.after(100, self.run)

    def run(self):
        app = self.app
        try:
            ds = [app.dates[i] for i in self.lb.curselection()]
            if len(ds) < 2:
                self.find.set(["Choose two or more days in the list."])
                return
            try:
                h0, h1 = float(self.h0.get()), float(self.h1.get())
            except ValueError:
                h0, h1 = 0, 24
            data = []
            for d in ds[:30]:
                h, y, dd = trace_values(app, d, self.val.get(), self.part.get(), h0, h1)
                data.append((d, h, y, dd))
            vals = [y[np.isfinite(y)] for d, h, y, dd in data]
            names = [d.isoformat() for d, h, y, dd in data]
            self.draw_(data, vals, names)
            self.find.set(self.results(data, vals, names))
        except Exception as e:
            self.error(e)

    def draw_(self, data, vals, names):
        self.fig.clear()
        v = self.view.get()
        if v == "Traces":
            ax = self.fig.add_subplot(111)
            for d, h, y, dd in data:
                ax.plot(h, y, lw=0.9, label=d.isoformat())
            ax.xaxis.set_major_formatter(FuncFormatter(hm_formatter))
            ax.set_xlim(0, 24)
            ax.legend(fontsize=7, ncol=2)
            ax.grid(True, color="#eee")
        elif v == "Box plots":
            ax = self.fig.add_subplot(111)
            ax.boxplot([x if len(x) else [np.nan] for x in vals], showfliers=False)
            ax.set_xticks(range(1, len(names) + 1))
            ax.set_xticklabels(names)
            ax.tick_params(axis="x", labelrotation=45, labelsize=7)
            ax.grid(True, axis="y", color="#eee")
        elif v == "Distributions":
            ax = self.fig.add_subplot(111)
            allv = np.concatenate([x for x in vals if len(x)])
            e = np.histogram_bin_edges(allv, 50)
            for n, x in zip(names, vals):
                if len(x):
                    hh, _ = np.histogram(x, e)
                    ax.stairs(100.0 * hh / len(x), e, label=n)
            ax.set_ylabel("% of minutes")
            ax.legend(fontsize=7, ncol=2)
        else:
            ax = self.fig.add_subplot(111)
            M = self.corr_matrix(data)
            im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
            ax.set_xticks(range(len(names)))
            ax.set_yticks(range(len(names)))
            ax.set_xticklabels(names, rotation=45, fontsize=7, ha="right")
            ax.set_yticklabels(names, fontsize=7)
            for i in range(len(names)):
                for j in range(len(names)):
                    if np.isfinite(M[i, j]):
                        ax.text(j, i, "%.2f" % M[i, j], ha="center", va="center", fontsize=7)
            self.fig.colorbar(im, ax=ax, label="correlation of the traces minute by minute")
        ax.set_title("%s – %s, %s" % (v, self.val.get(), self.part.get()), fontsize=10)
        self.fig.tight_layout()
        self.canvas.draw()

    def corr_matrix(self, data):
        n = len(data)
        M = np.full((n, n), np.nan)
        for i in range(n):
            for j in range(n):
                a, b = data[i][2], data[j][2]
                L = min(len(a), len(b))
                g = np.isfinite(a[:L]) & np.isfinite(b[:L])
                if g.sum() > 10:
                    M[i, j] = np.corrcoef(a[:L][g], b[:L][g])[0, 1]
        return M

    def results(self, data, vals, names):
        step = float(self.app.settings.get("bin_s", 60))
        parts = [("Statistics of each day (%s, %s)\n" % (self.val.get(), self.part.get()), "h")]
        self.rows = []
        hdr = ["day", "n", "mean", "median", "SD", "robust σ", "IQR", "min", "max", "skew", "kurtosis",
               "noise", "eff. n", "SIDs"]
        parts.append(("%-11s %5s %9s %9s %8s %8s %8s %9s %9s %6s %6s %8s %6s %4s\n" % tuple(hdr), "b"))
        for (d, h, y, dd), x in zip(data, vals):
            if len(x) < 3:
                parts.append("%s: too few values\n" % d)
                continue
            jb, pj, sk, ku = jarque_bera(x)
            q1, q3 = np.percentile(x, [25, 75])
            ns = len([e for e in dd.events if (e.score >= 45 or e.flare is not None) and not getattr(e, "recurring", 0)])
            row = [d.isoformat(), len(x), x.mean(), np.median(x), x.std(ddof=1), robust_sigma(x), q3 - q1, x.min(),
                   x.max(), sk, ku, robust_sigma(np.diff(y[np.isfinite(y)])) / math.sqrt(2), n_effective(y), ns]
            self.rows.append(row)
            parts.append("%-11s %5d %9.4f %9.4f %8.4f %8.4f %8.4f %9.4f %9.4f %6.2f %6.2f %8.5f %6.0f %4d\n" %
                         tuple(row))
        good = [x for x in vals if len(x) > 2]
        if len(good) >= 2:
            parts.append(("\nTests across all %d days together\n" % len(good), "h"))
            F, d1, d2, p = anova_oneway(good)
            parts.append("One-way ANOVA (are the means all the same?): F(%d, %d) = %.2f, %s\n" % (d1, d2, F, p_words(p)))
            F, d1, d2, p = welch_anova(good)
            parts.append("Welch's ANOVA (means, not assuming equal spread): F(%d, %.0f) = %.2f, %s\n" % (d1, d2, F,
                                                                                                    p_words(p)))
            H, df, p = kruskal_wallis(good)
            parts.append("Kruskal-Wallis (are the medians / distributions the same?): H = %.1f, df = %d, %s\n" % (
                H, df, p_words(p)))
            F, d1, d2, p = brown_forsythe(good)
            parts.append("Brown-Forsythe (is the spread the same?): F(%d, %d) = %.2f, %s\n" % (d1, d2, F, p_words(p)))
            # with effective sizes: thin each day to roughly independent values
            thin = []
            for x in good:
                k = max(1, int(round(len(x) / n_effective(x))))
                thin.append(x[::k])
            H2, df2, p2 = kruskal_wallis(thin)
            parts.append("Kruskal-Wallis on thinned values (one value per %s, allowing for the signal's memory): "
                         "%s\n" % ("decorrelation time", p_words(p2)))
        if len(data) >= 2:
            parts.append(("\nPairs of days (p-values Holm-corrected for the number of pairs)\n", "h"))
            pairs = []
            raw = []
            for i in range(len(data)):
                for j in range(i + 1, len(data)):
                    a, b = vals[i], vals[j]
                    t, df, p = welch_t(a, b)
                    te, dfe, pe = welch_t_eff(a, b)
                    U, pu = mann_whitney(a, b)
                    D, pk = ks_2samp(a, b)
                    ya, yb = data[i][2], data[j][2]
                    L = min(len(ya), len(yb))
                    g = np.isfinite(ya[:L]) & np.isfinite(yb[:L])
                    r = np.corrcoef(ya[:L][g], yb[:L][g])[0, 1] if g.sum() > 10 else np.nan
                    rms = float(np.sqrt(np.mean((ya[:L][g] - yb[:L][g]) ** 2))) if g.sum() else np.nan
                    lag, rl = best_lag(ya[:L], yb[:L], int(7200 / step))
                    pairs.append((i, j, a.mean() - b.mean() if len(a) and len(b) else np.nan, t, p, pe, pu, D, pk, r,
                                  rms, lag * step / 60, rl))
                    raw += [p, pe, pu, pk]
            # Holm correction within each kind of test, across the pairs
            raw = np.array(raw).reshape(-1, 4)
            adj = np.column_stack([holm(raw[:, c]) for c in range(4)])
            for k, pr in enumerate(pairs):
                i, j = pr[0], pr[1]
                pa, pea, pua, pka = adj[k]
                parts.append(("%s vs %s\n" % (names[i], names[j]), "b"))
                parts.append("  difference of means %+.4f; Welch t = %.2f, %s; allowing for autocorrelation %s\n" % (
                    pr[2], pr[3], p_words(pa), p_words(pea)))
                parts.append("  Mann-Whitney %s; Kolmogorov-Smirnov D = %.2f, %s\n" % (p_words(pua), pr[7],
                                                                                      p_words(pka)))
                parts.append("  same minutes compared: correlation r = %.2f, RMS difference %.4f; best match when "
                             "the second day is shifted %+.0f min (r = %.2f)\n" % (pr[9], pr[10], pr[11], pr[12]))
                self.rows.append(["pair", names[i], names[j], pr[2], pr[3], pa, pea, pua, pr[7], pka, pr[9], pr[10],
                                  pr[11], pr[12]])
        parts.append(("\nHow to read this\n", "b"))
        parts.append("Neighbouring minutes of a VLF recording are not independent: the signal changes slowly, so "
                     "ordinary tests treat thousands of minutes as thousands of independent measurements and give "
                     "p-values far too small. The 'allowing for autocorrelation' result and the thinned "
                     "Kruskal-Wallis use the effective number of independent values (eff. n) instead and are the "
                     "safer guide. The correlation of the traces measures how alike their shapes are through the day; "
                     "a shift that improves the match points to the sunrise/sunset pattern moving with the season.\n")
        return parts

    def save_csv(self):
        save_rows_csv(self, "Save comparison", ["day / pair", "n or day 1", "mean or day 2", "..."],
                      [[("%.6g" % v) if isinstance(v, float) else v for v in r] for r in self.rows],
                      "VLF compare days %s.csv" % date_tag())


# ---------------------------------------------------------------------------
# Figures from a survey (for reports, poster and presentation)
# ---------------------------------------------------------------------------
def agg_fig(w, h):
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    f = Figure(figsize=(w, h), dpi=110, facecolor="white")
    FigureCanvasAgg(f)
    return f


def png_size(png):
    return struct.unpack(">II", png[16:24])


def best_events(r, n=1):
    s = survey_stats(r)
    ev = sorted(s["good"], key=lambda de: (de[1].flare is not None, de[1].score, abs(de[1].amp)), reverse=True)
    return ev[:n]


def survey_figure_set(app, r):
    """All the survey figures as PNG bytes with captions: dict name -> (png, caption)."""
    out = {}
    s = survey_stats(r)
    dates = r["dates"]
    st = r["settings"]
    # 1 overview
    f = agg_fig(10, 5.5)
    ax = f.add_subplot(111)
    M = np.vstack([r["resid"][d][1] for d in dates])
    fin = M[np.isfinite(M)]
    m = np.percentile(np.abs(fin), 98) if len(fin) else 1
    im = ax.imshow(M, aspect="auto", extent=[0, 24, len(dates), 0], cmap="RdBu_r", vmin=-m, vmax=m,
                   interpolation="nearest")
    f.colorbar(im, ax=ax, label="residual (V)")
    for d, e in s["good"]:
        ax.plot((e.peak - day_start(d)) / 3600, dates.index(d) + 0.5, "o", ms=4, mfc=verdict_colour(e), mec="k",
                mew=0.4)
    k = max(1, len(dates) // 20)
    ax.set_yticks(np.arange(0, len(dates), k) + 0.5)
    ax.set_yticklabels([dates[i].strftime("%d %b %y") for i in range(0, len(dates), k)], fontsize=7)
    ax.set_xlabel("Time of day (UT)")
    ax.set_title("Residual (signal minus quiet-day curve) for every day; dots = SID candidates", fontsize=10)
    f.tight_layout()
    out["overview"] = (fig_png(f), "The VLF residual for each day of the survey; dots mark SID candidates (red: "
                                   "with a GOES flare at the same time, green: likely, orange: possible).")
    # 2 best SID: whole day and zoom
    be = best_events(r, 1)
    if be:
        d, e = be[0]
        dd = analyse_day(app.lib, d, app.geom, st, r["goes"].get(d))
        evs = [x for x in dd.events if x.score >= 45 or x.flare is not None]
        f = agg_fig(12, 6.2)
        ax, a2, a3 = draw_day(f, dd, app.geom, st, {"events": evs})
        out["best_day"] = (fig_png(f), "%s: the whole day. Top: signal and quiet-day curve; middle: residual; "
                                       "bottom: GOES X-rays." % d.strftime("%d %B %Y"))
        a, b = event_span(d, e, 60)
        ax.set_xlim(max(0, a), min(24, b))
        out["best_zoom"] = (fig_png(f), "The SID of %s, %s–%s UT (%s, score %.0f%s)." % (
            d.strftime("%d %B %Y"), fmt_hm(e.start), fmt_hm(e.end), e.verdict, e.score,
            ", " + e.flare["cls"] + " flare" if e.flare else ""))
    if s["have_goes"]:
        f = agg_fig(6.5, 4.2)
        ax = f.add_subplot(111)
        cl = [c for c in ("B", "C", "M", "X") if s["eff"][c][1]]
        ax.bar(cl, [100 * s["eff"][c][2] for c in cl], color=["#95a5a6", "#f39c12", "#e74c3c", "#8e44ad"][:len(cl)],
               yerr=[[100 * (s["eff"][c][2] - s["eff"][c][3]) for c in cl],
                     [100 * (s["eff"][c][4] - s["eff"][c][2]) for c in cl]], capsize=4)
        for i, c in enumerate(cl):
            ax.text(i, 3, "%d/%d" % (s["eff"][c][0], s["eff"][c][1]), ha="center", fontsize=9)
        ax.set_ylim(0, 105)
        ax.set_ylabel("% of flares with a VLF response")
        ax.set_xlabel("GOES flare class")
        ax.set_title("Flares seen while the path was in daylight", fontsize=10)
        f.tight_layout()
        out["efficiency"] = (fig_png(f), "Share of GOES flares of each class that gave a VLF response while the "
                                         "path was in daylight (95% Wilson ranges).")
        if s["pairs"]:
            f = agg_fig(6.5, 4.2)
            ax = f.add_subplot(111)
            x = [p[0] for p in s["pairs"]]
            y = [p[1] for p in s["pairs"]]
            ax.scatter(x, y, color=COL["confirmed"])
            if s.get("fit") is not None and len(x) > 2:
                xx = np.linspace(min(x), max(x), 10)
                ax.plot(xx, np.polyval(s["fit"], xx), "--", color="#555")
            ax.set_xlabel("log10 GOES peak flux (W/m²): -6 = C1, -5 = M1")
            ax.set_ylabel("SID size (%s)" % s.get("amp_measure", "raw change"))
            ttl = "Flare size and SID size"
            if "spearman" in s:
                ttl += " (Spearman r = %.2f)" % s["spearman"][0]
            ax.set_title(ttl, fontsize=10)
            f.tight_layout()
            out["sizes"] = (fig_png(f), "GOES peak X-ray flux against the size of the matched SID.")
            f = agg_fig(6.5, 4.2)
            ax = f.add_subplot(111)
            ax.hist([p[2] for p in s["pairs"]], bins=12, color=COL["res"])
            ax.set_xlabel("SID peak minus X-ray peak (minutes)")
            ax.set_ylabel("number of SIDs")
            ax.set_title("Delay of the SID after the flare", fontsize=10)
            f.tight_layout()
            out["delay"] = (fig_png(f), "Delay of the SID peak after the X-ray peak.")
        ep = survey_epoch(r)
        if ep is not None:
            f = agg_fig(7.5, 4.2)
            ax = f.add_subplot(111)
            L = ep["lags_min"]
            ax.plot(L, ep["mean"], color=COL["confirmed"], lw=1.6, label="mean of %d flares" % ep["n"])
            ax.fill_between(L, ep["mean"] - 2 * ep["se"], ep["mean"] + 2 * ep["se"], color=COL["confirmed"], alpha=0.15)
            if len(ep["random"]):
                lo, hi = np.percentile(ep["random"], [2.5, 97.5])
                ax.axhspan(lo, hi, color="#aaa", alpha=0.3, label="random daytime times (95%)")
            ax.axvline(0, color="k", lw=0.8)
            ax.set_xlabel("minutes from the X-ray peak")
            ax.set_ylabel("size of change (V)")
            ax.legend(fontsize=8)
            ax.set_title("Superposed epoch analysis, %s" % p_words(ep["p"]), fontsize=10)
            f.tight_layout()
            out["epoch"] = (fig_png(f), "Average VLF change around the X-ray peaks of %d daylight flares of class C1 "
                                        "or larger, compared with random daytime times." % ep["n"])
            out["_epoch"] = ep
    return out, s


def survey_epoch(r, mincls="C1"):
    st = r["settings"]
    step = float(st.get("bin_s", 60))
    minf = class_to_flux(mincls)
    epochs, pool = [], []
    rng = np.random.default_rng(7)
    for d in r["dates"]:
        tb, res, dl = r["resid"][d]
        g = r["goes"].get(d)
        for f in (g.flares if g else []):
            i = int((f["peak"] - tb[0]) / step)
            if 0 <= i < len(dl) and dl[i] >= 0.99 and f["flux"] >= minf:
                epochs.append(f["peak"])
        lit = np.where(dl >= 0.99)[0]
        if len(lit):
            pool += list(tb[rng.choice(lit, size=min(20, len(lit)), replace=False)])

    def getter(t, lags_s):
        d = to_date(t)
        if d not in r["resid"]:
            return None
        tb, res, dl = r["resid"][d]
        x = np.interp(t + lags_s, tb, res, left=np.nan, right=np.nan)
        base = np.nanmedian(x[lags_s < 0]) if np.isfinite(x[lags_s < 0]).any() else np.nan
        return np.abs(x - base)
    ep = np.array(epochs)
    pool = [t for t in pool if not len(ep) or np.min(np.abs(ep - t)) > 3600]
    return superposed_epoch(getter, epochs, 30, 120, step, 200, pool, rng)


def survey_facts(app, r, s):
    """Key results as short sentences (for slides, poster and paper)."""
    tx = r["tx"]
    facts = []
    nd = len(r["dates"])
    facts.append("%d days, %s to %s, %s %.1f kHz (%s), path %.0f km" % (
        nd, r["dates"][0].strftime("%d %b %Y"), r["dates"][-1].strftime("%d %b %Y"), tx[0], tx[1], tx[2],
        path_length_km(r["rx"][0], r["rx"][1], tx[3], tx[4])))
    facts.append("%d SID candidates with the path in daylight; %d matched to GOES flares" % (len(s["good"]),
                                                                                              len(s["matched"])))
    if s["have_goes"]:
        for c in ("M", "X", "C"):
            k, n = s["eff"][c][0], s["eff"][c][1]
            if n:
                facts.append("%s-class flares in daylight seen: %d of %d (%.0f%%)" % (c, k, n, 100.0 * k / n))
        if "coinc" in s:
            facts.append("Candidates coincide with flares more than chance: %s" % p_words(s["coinc"][3]))
        if "lag" in s:
            facts.append("SID peak follows the X-ray peak by %.1f min (median)" % s["lag"][0])
        if "spearman" in s:
            facts.append("Bigger flares, bigger SIDs: Spearman r = %.2f, %s" % (s["spearman"][0],
                                                                               p_words(s["spearman"][1])))
    return facts


# ---------------------------------------------------------------------------
# Presentation
# ---------------------------------------------------------------------------
SLIDE_CHOICES = [("title", "Title"), ("what", "What is a SID?"), ("equipment", "Equipment and signal path"),
                 ("method", "How SIDs were found"), ("best_day", "Example day"), ("best_zoom", "Example SID close up"),
                 ("overview", "All the days"), ("table", "Table of SIDs"), ("efficiency", "Flares seen by class"),
                 ("sizes", "Flare size and SID size"), ("delay", "Delay after the flare"),
                 ("epoch", "Superposed epoch analysis"), ("stats", "Statistical tests"), ("quality", "Data quality"),
                 ("conclusions", "Conclusions"), ("thanks", "Acknowledgements")]


def build_presentation(app, r, title, authors, chosen, contact=""):
    figs, s = survey_figure_set(app, r)
    tx = r["tx"]
    facts = survey_facts(app, r, s)
    sl = []
    for key, label in SLIDE_CHOICES:
        if key not in chosen:
            continue
        if key == "title":
            sl.append({"layout": "title", "title": title, "subtitle": authors,
                       "bullets": [_dt.date.today().strftime("%d %B %Y")],
                       "notes": "Introduce the project: recording %s on %.1f kHz to look for solar flares." % (
                           tx[0], tx[1])})
        elif key == "what":
            sl.append({"layout": "bullets", "title": "What is a sudden ionospheric disturbance?", "bullets": [
                "VLF signals (3–30 kHz) travel between the ground and the D region of the ionosphere (~70 km)",
                "A solar flare's X-rays (0.1–0.8 nm) ionise the D region on the sunlit side within minutes",
                "The 'ceiling' of the waveguide drops and the received signal changes: a SID",
                "Starts with the flare, peaks a few minutes after the X-ray peak, recovers over tens of minutes",
                "Only possible while the signal path is in daylight"],
                "notes": "The GOES satellites measure the X-rays; we compare their flares with our recordings."})
        elif key == "equipment":
            sl.append({"layout": "bullets", "title": "Equipment and signal path", "bullets": [
                "Receiver: %s (%.2f°, %.2f°)" % (r["settings"].get("rx_name", "VLF receiver"), r["rx"][0],
                                                        r["rx"][1]),
                "Transmitter: %s, %.2f kHz, %s" % (tx[0], tx[1], tx[2]),
                "Great-circle path %.0f km" % path_length_km(r["rx"][0], r["rx"][1], tx[3], tx[4]),
                "Recorded with Radio-SkyPipe every few seconds",
                "Analysed with %s %s; GOES X-ray data from NOAA" % (PROGRAM, VERSION)]})
        elif key == "method":
            sl.append({"layout": "bullets", "title": "How SIDs were found", "bullets": [
                "1-minute averages; spikes, clipping and transmitter-off periods removed",
                "Quiet-day curve: median of the same minutes on the days either side",
                "Candidate: sudden change of the residual > 4 robust standard deviations over 3 minutes",
                "Score from signal-to-noise, shape, daylight on the path, sunrise/sunset, decay fit",
                "Daily repeats (local interference) rejected; GOES flares matched by time"]})
        elif key in ("best_day", "best_zoom", "overview", "efficiency", "sizes", "delay", "epoch"):
            if key not in figs:
                continue
            png, cap = figs[key]
            sl.append({"layout": "wide" if key in ("best_day", "best_zoom", "overview") else "split",
                       "title": label, "img": (png, png_size(png)),
                       "bullets": [cap] if key in ("best_day", "best_zoom", "overview") else
                       [cap] + ([f for f in facts if ("seen" in f and key == "efficiency") or
                                 ("Spearman" in f and key == "sizes") or ("follows" in f and key == "delay")])[:3],
                       "notes": cap})
        elif key == "table":
            rows = [[d.strftime("%d %b"), fmt_hm(e.start), fmt_hm(e.peak), "%+.3f" % e.amp, "%.0f" % e.score,
                     e.flare["cls"] if e.flare else "-"] for d, e in sorted(s["good"], key=lambda x: (x[0], x[1].start))]
            for k in range(0, max(1, len(rows)), 10):
                sl.append({"layout": "table", "title": "SID candidates" + (" (continued)" if k else ""),
                           "table": (["Date", "Start UT", "Peak UT", "Change V", "Score", "GOES flare"],
                                     rows[k:k + 10] or [["-"] * 6])})
        elif key == "stats":
            b = []
            if "coinc" in s:
                m, n, p, pv = s["coinc"]
                b.append("Coincidence test: %d of %d candidates in a flare window, %.1f expected by chance: %s" % (
                    m, n, n * p, p_words(pv)))
            if "table" in s:
                b.append("Fisher's exact test on half-hour slots: %s" % p_words(s["table"][4]))
            if "spearman" in s:
                b.append("Spearman correlation of flare size and SID size: r = %.2f, %s" % (s["spearman"][0],
                                                                                          p_words(s["spearman"][1])))
            if "_epoch" in figs:
                b.append("Superposed epoch (permutation test): %s" % p_words(figs["_epoch"]["p"]))
            sl.append({"layout": "bullets", "title": "Statistical tests", "bullets": b or ["No GOES data in the survey."]})
        elif key == "quality":
            q = [r["summaries"][d] for d in r["dates"]]
            sl.append({"layout": "bullets", "title": "Data quality", "bullets": [
                "%d days analysed; %d with no usable signal" % (len(q), sum(1 for x in q if x["flat"])),
                "Transmitter off for %.0f hours in total" % (sum(x["tx_off_min"] for x in q) / 60),
                "%d days with samples at the receiver's input limit" % sum(1 for x in q if x["clipped"] > 2),
                "Changes repeating at the same time each day were treated as local interference"]})
        elif key == "conclusions":
            sl.append({"layout": "bullets", "title": "Conclusions", "bullets": facts[1:] + [
                "[Add your own conclusions]"]})
        elif key == "thanks":
            sl.append({"layout": "bullets", "title": "Acknowledgements", "bullets": [
                "GOES X-ray data: NOAA NCEI and Space Weather Prediction Center",
                "UKRAA VLF receiver; Radio-SkyPipe (Radio-Sky Publishing)",
                "Analysis: %s %s (GNU AGPL-3.0)" % (PROGRAM, VERSION)] + ([contact] if contact else [])})
    return {"title": title, "authors": [authors], "footer": "%s – %s" % (title, authors),
            "credit": "Made with %s %s" % (PROGRAM, VERSION), "slides": sl}


def render_slides_pdf(pres, fn):
    """PDF (or PNG pages) of the slides drawn with matplotlib."""
    from matplotlib.backends.backend_pdf import PdfPages
    import matplotlib.image as mpimg
    W, H = SLIDE_W_IN, SLIDE_H_IN
    navy = "#" + SLIDE_NAVY
    with PdfPages(fn) as pdf:
        for k, sl in enumerate(pres["slides"], 1):
            f = agg_fig(W, H)
            ax = f.add_axes([0, 0, 1, 1])
            ax.set_xlim(0, W)
            ax.set_ylim(H, 0)
            ax.axis("off")
            if sl["layout"] == "title":
                ax.add_patch(matplotlib.patches.Rectangle((0, 0), W, H, color=navy))
                ax.text(0.8, 3.4, sl["title"], color="white", fontsize=34, fontweight="bold", va="bottom", wrap=True)
                ax.text(0.8, 4.2, sl.get("subtitle", ""), color="#D9DEE8", fontsize=20, va="top")
                ax.text(0.8, 4.9, "\n".join(sl.get("bullets", [])), color="white", fontsize=16, va="top")
            else:
                ax.add_patch(matplotlib.patches.Rectangle((0, 0), W, 1.2, color=navy))
                ax.text(0.5, 0.65, sl["title"], color="white", fontsize=26, fontweight="bold", va="center")
                bx = _slide_boxes(sl)
                if sl.get("img"):
                    x, y, w, h = _img_fit(bx["img"], sl["img"][1])
                    im = mpimg.imread(io.BytesIO(sl["img"][0]), format="png")
                    ax.imshow(im, extent=[x, x + w, y + h, y])
                if sl.get("table"):
                    hdr, rows = sl["table"]
                    x, y, w, h = bx["table"]
                    rh = min(0.45, h / (len(rows) + 1))
                    for ri, row in enumerate([hdr] + rows):
                        for ci, c in enumerate(row):
                            ax.text(x + ci * w / len(hdr), y + (ri + 0.6) * rh, str(c), fontsize=13,
                                    fontweight="bold" if ri == 0 else "normal")
                if sl.get("bullets"):
                    x, y, w, h = bx["bullets"]
                    pt = _bullet_size(sl)
                    import textwrap
                    yy = y + 0.2
                    cpl = max(20, int(w * 72 / (pt * 0.52)))
                    for t in sl["bullets"]:
                        lines = textwrap.wrap(_btext(t)[0], cpl)
                        for n, ln in enumerate(lines):
                            ax.text(x + (0 if n else 0), yy, ("• " if n == 0 else "   ") + ln, fontsize=pt,
                                    va="top", color="#222")
                            yy += pt * 1.35 / 72
                        yy += pt * 0.5 / 72
                ax.text(W - 0.4, H - 0.25, "%d / %d" % (k, len(pres["slides"])), fontsize=10, color="#777", ha="right")
                ax.text(0.5, H - 0.25, pres.get("footer", ""), fontsize=10, color="#777")
            pdf.savefig(f)


class PresentationDialog(tk.Toplevel):
    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Draft presentation – %s" % PROGRAM)
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        r = app.survey
        ttk.Label(f, text="Makes a draft slide show from the last many-day survey%s." % (
            " (%s to %s)" % (r["dates"][0], r["dates"][-1]) if r else " – run a survey first")).grid(
            row=0, column=0, columnspan=4, sticky="w")
        self.ttl = tk.StringVar(value="Sudden ionospheric disturbances on %s %.1f kHz" % (app.tx()[0], app.tx()[1]))
        self.aut = tk.StringVar(value=AUTHOR)
        self.contact = tk.StringVar(value=app.settings.get("contact", ""))
        ttk.Label(f, text="Title").grid(row=1, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.ttl, width=70).grid(row=1, column=1, columnspan=3, sticky="w")
        ttk.Label(f, text="Authors").grid(row=2, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.aut, width=70).grid(row=2, column=1, columnspan=3, sticky="w")
        ttk.Label(f, text="Contact (last slide)").grid(row=3, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.contact, width=70).grid(row=3, column=1, columnspan=3, sticky="w")
        ttk.Label(f, text="Slides", font=("Segoe UI", 10, "bold")).grid(row=4, column=0, sticky="w", pady=(8, 0))
        self.chk = {}
        for k, (key, lab) in enumerate(SLIDE_CHOICES):
            v = tk.BooleanVar(value=True)
            self.chk[key] = v
            ttk.Checkbutton(f, text=lab, variable=v).grid(row=5 + k // 4, column=k % 4, sticky="w")
        row = 6 + len(SLIDE_CHOICES) // 4
        ttk.Label(f, text="Save as", font=("Segoe UI", 10, "bold")).grid(row=row, column=0, sticky="w", pady=(8, 0))
        self.fm = {}
        for k, (key, lab) in enumerate((("pptx", "PowerPoint (.pptx)"), ("pdf", "PDF slides"),
                                        ("docx", "Handout in Word (.docx)"))):
            v = tk.BooleanVar(value=key != "docx")
            self.fm[key] = v
            ttk.Checkbutton(f, text=lab, variable=v).grid(row=row + 1, column=k, sticky="w")
        ttk.Button(f, text="Make the presentation…", style="Big.TButton", command=self.go).grid(
            row=row + 2, column=0, columnspan=2, sticky="w", pady=8)

    def go(self):
        app = self.app
        if not app.survey:
            messagebox.showinfo(PROGRAM, "Run a many-day survey first (Analyse > Many days: SID survey).", parent=self)
            return
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".pptx",
                                         initialfile="%s %s.pptx" % (self.ttl.get()[:60], date_tag()),
                                         filetypes=[("PowerPoint", "*.pptx")])
        if not p:
            return
        stem = os.path.splitext(p)[0]
        try:
            app.set_setting("contact", self.contact.get().strip())
            pres = build_presentation(app, app.survey, self.ttl.get(), self.aut.get(),
                                      [k for k, v in self.chk.items() if v.get()], self.contact.get().strip())
            made = []
            if self.fm["pptx"].get():
                render_pptx(pres, stem + ".pptx")
                made.append(stem + ".pptx")
            if self.fm["pdf"].get():
                render_slides_pdf(pres, stem + ".pdf")
                made.append(stem + ".pdf")
            if self.fm["docx"].get():
                doc = [("title", pres["title"]), ("sub", self.aut.get())]
                for k, sl in enumerate(pres["slides"], 1):
                    doc.append(("h1", "Slide %d. %s" % (k, sl["title"])))
                    if sl.get("img"):
                        doc.append(("fig", sl["img"][0], sl["img"][1], sl.get("notes", "")))
                    if sl.get("bullets"):
                        doc.append(("bullets", [_btext(b)[0] for b in sl["bullets"]]))
                    if sl.get("table"):
                        doc.append(("table", "", list(sl["table"][0]), [list(x) for x in sl["table"][1]]))
                render_docx(doc, stem + " handout.docx")
                made.append(stem + " handout.docx")
            app.log("Presentation saved: %s" % ", ".join(made))
            if messagebox.askyesno(PROGRAM, "Made:\n%s\n\nOpen the first one now?" % "\n".join(made), parent=self):
                open_path(made[0])
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror(PROGRAM, "Could not make the presentation:\n\n%s" % e, parent=self)


# ---------------------------------------------------------------------------
# Poster
# ---------------------------------------------------------------------------
POSTER_SIZES = {"A0 portrait": (33.11, 46.81), "A1 portrait": (23.39, 33.11), "A2 landscape": (23.39, 16.54),
                "A3 landscape": (16.54, 11.69)}


def make_poster(app, r, fn, title, authors, size="A1 portrait"):
    import matplotlib.image as mpimg
    import textwrap
    figs, s = survey_figure_set(app, r)
    facts = survey_facts(app, r, s)
    W, H = POSTER_SIZES.get(size, POSTER_SIZES["A1 portrait"])
    sc = W / 23.39
    f = agg_fig(W, H)
    f.set_dpi(100)
    portrait = H > W
    navy = "#" + SLIDE_NAVY
    band = f.add_axes([0, 0.9 if portrait else 0.86, 1, 0.1 if portrait else 0.14])
    band.axis("off")
    band.add_patch(matplotlib.patches.Rectangle((0, 0), 1, 1, color=navy, transform=band.transAxes))
    band.text(0.03, 0.62, title, color="white", fontsize=66 * sc, fontweight="bold", transform=band.transAxes,
              va="center")
    band.text(0.03, 0.22, "%s  •  %s  •  astronomy.me.uk" % (authors, _dt.date.today().strftime("%B %Y")),
              color="#D9DEE8", fontsize=32 * sc, transform=band.transAxes, va="center")

    def panel(rect, key, heading):
        ax = f.add_axes(rect)
        ax.axis("off")
        if key in figs:
            ax.imshow(mpimg.imread(io.BytesIO(figs[key][0]), format="png"))
            ax.set_title(heading, fontsize=34 * sc, fontweight="bold", color=navy, loc="left")
        return ax

    def textpanel(rect, heading, lines):
        ax = f.add_axes(rect)
        ax.axis("off")
        ax.text(0, 1, heading, fontsize=34 * sc, fontweight="bold", color=navy, va="top", transform=ax.transAxes)
        pt = 25 * sc
        cpl = int(rect[2] * W * 72 / (pt * 0.5))
        step = pt * 1.45 / 72 / (rect[3] * H)      # one line as a fraction of the panel height
        y = 1 - 34 * sc * 1.9 / 72 / (rect[3] * H)
        for ln in lines:
            for n, w in enumerate(textwrap.wrap(ln, cpl)):
                ax.text(0, y, ("\u2022 " if n == 0 else "   ") + w, fontsize=pt, va="top", transform=ax.transAxes)
                y -= step
            y -= step * 0.4
    if portrait:
        textpanel([0.04, 0.72, 0.43, 0.16], "What we did", [
            "Recorded %s (%.1f kHz) with a VLF receiver and looked for sudden ionospheric disturbances "
            "(SIDs) caused by solar flares" % (r["tx"][0], r["tx"][1]),
            "Compared every candidate with GOES X-ray flares (NOAA)"])
        textpanel([0.53, 0.72, 0.43, 0.16], "Key results", facts[1:5])
        panel([0.03, 0.48, 0.94, 0.21], "best_zoom", "An example SID")
        panel([0.03, 0.26, 0.94, 0.19], "overview", "Every day of the survey")
        panel([0.03, 0.04, 0.31, 0.19], "efficiency", "Flares seen")
        panel([0.35, 0.04, 0.31, 0.19], "epoch", "Average response to flares")
        panel([0.67, 0.04, 0.31, 0.19], "sizes", "Flare size and SID size")
    else:
        textpanel([0.03, 0.62, 0.28, 0.22], "What we did", [
            "Recorded %s (%.1f kHz) and looked for SIDs caused by solar flares" % (r["tx"][0], r["tx"][1]),
            "Compared every candidate with GOES X-ray flares"])
        textpanel([0.03, 0.3, 0.28, 0.3], "Key results", facts[1:6])
        panel([0.33, 0.45, 0.65, 0.35], "best_zoom", "An example SID")
        panel([0.33, 0.04, 0.32, 0.38], "overview", "Every day")
        panel([0.66, 0.04, 0.32, 0.38], "epoch", "Average response to flares")
    f.text(0.5, 0.01, "Made with %s %s • GOES data: NOAA NCEI / SWPC • %s" % (PROGRAM, VERSION, COPYRIGHT),
           ha="center", fontsize=9 * sc, color="#777")
    f.savefig(fn, dpi=150 if fn.lower().endswith(".png") else 100)


class PosterDialog(tk.Toplevel):
    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Draft poster – %s" % PROGRAM)
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="Makes a one-page poster from the last many-day survey: an example SID, every day, flares "
                  "seen, the average response and the key results.").grid(row=0, column=0, columnspan=3, sticky="w")
        self.ttl = tk.StringVar(value="Catching solar flares with %s %.1f kHz" % (app.tx()[0], app.tx()[1]))
        self.aut = tk.StringVar(value=AUTHOR)
        self.size = tk.StringVar(value="A1 portrait")
        ttk.Label(f, text="Title").grid(row=1, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.ttl, width=60).grid(row=1, column=1, sticky="w")
        ttk.Label(f, text="Authors").grid(row=2, column=0, sticky="w")
        ttk.Entry(f, textvariable=self.aut, width=60).grid(row=2, column=1, sticky="w")
        ttk.Label(f, text="Size").grid(row=3, column=0, sticky="w")
        ttk.Combobox(f, textvariable=self.size, values=list(POSTER_SIZES), state="readonly", width=16).grid(
            row=3, column=1, sticky="w")
        ttk.Button(f, text="Make the poster…", style="Big.TButton", command=self.go).grid(row=4, column=1, sticky="w",
                                                                                          pady=8)

    def go(self):
        if not self.app.survey:
            messagebox.showinfo(PROGRAM, "Run a many-day survey first.", parent=self)
            return
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".pdf",
                                         initialfile="VLF poster %s.pdf" % date_tag(),
                                         filetypes=[("PDF", "*.pdf"), ("PNG", "*.png")])
        if not p:
            return
        try:
            make_poster(self.app, self.app.survey, p, self.ttl.get(), self.aut.get(), self.size.get())
            self.app.log("Poster saved: %s" % p)
            if messagebox.askyesno(PROGRAM, "Poster saved:\n%s\n\nOpen it now?" % p, parent=self):
                open_path(p)
        except Exception as e:
            traceback.print_exc()
            messagebox.showerror(PROGRAM, "Could not make the poster:\n\n%s" % e, parent=self)


# ===========================================================================
# V1.3: list of loaded files; several days on one chart
# ===========================================================================
class LoadedFilesWindow(tk.Toplevel):
    """Every file loaded, for one day or all days, with the receiver it comes from."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Loaded files – %s" % PROGRAM)
        self.geometry("1150x640")
        top = ttk.Frame(self, padding=6)
        top.pack(fill="x")
        ttk.Label(top, text="Show files for:").pack(side="left")
        vals = ["All days"] + [d.isoformat() for d in app.dates]
        self.day = tk.StringVar(value=app.cur.isoformat() if app.cur in app.lib.files else "All days")
        cb = ttk.Combobox(top, textvariable=self.day, values=vals, width=12, state="readonly")
        cb.pack(side="left", padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.fill())
        ttk.Button(top, text="This day", command=lambda: (self.day.set(app.cur.isoformat() if app.cur else
                                                                        "All days"), self.fill())).pack(side="left")
        ttk.Button(top, text="All days", command=lambda: (self.day.set("All days"), self.fill())).pack(side="left",
                                                                                                    padx=2)
        self.summary = ttk.Label(top, text="", foreground="#1F3A5F")
        self.summary.pack(side="left", padx=10)
        fr, self.tv = make_table(self, ("Date", "File", "Receiver", "Stations / channels", "Size (kB)",
                                        "Modified", "Folder"), [85, 230, 210, 250, 70, 120, 330], 22)
        fr.pack(fill="both", expand=True, padx=6)
        self.tv.bind("<Double-1>", self.open_day)
        bf = ttk.Frame(self, padding=6)
        bf.pack(fill="x")
        ttk.Label(bf, text="Double-click a row to show that day on the main chart.", foreground="#666").pack(
            side="left")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        ttk.Button(bf, text="Save list (CSV)…", command=self.save).pack(side="right", padx=4)
        ttk.Button(bf, text="Clear all loaded files…", command=lambda: (self.destroy(), app.clear_all())).pack(
            side="right", padx=4)
        self.recv = {}
        self.rows = []
        self.fill()

    def fill(self):
        lib = self.app.lib
        self.tv.delete(*self.tv.get_children())
        self.rows = []
        sel = self.day.get()
        days = sorted(lib.files) if sel == "All days" else [_dt.date.fromisoformat(sel)]
        kinds = {}
        seen = set()
        rxn = {r["key"]: r["name"] for r in lib.receivers()}
        multi = len(rxn) > 1
        for d in days:
            for p in sorted(lib.files.get(d, [])):
                if p not in self.recv:
                    self.recv[p] = lib.receiver_of(p)
                rk = self.recv[p]
                if multi:
                    rk = "%s \u2013 %s" % (rxn.get("%s|%s" % lib.rx_key(p), "?"), rk)
                try:
                    stt = os.stat(p)
                    size = "%.0f" % (stt.st_size / 1024.0)
                    mod = _dt.datetime.fromtimestamp(stt.st_mtime).strftime("%Y-%m-%d %H:%M")
                except OSError:
                    size, mod = "?", "missing"
                names = lib.names.get(p) or []
                row = (d.isoformat(), os.path.basename(p), rk, ", ".join(names[:12]) +
                       (" …" if len(names) > 12 else ""), size, mod, os.path.dirname(p))
                self.rows.append(row)
                self.tv.insert("", "end", values=row)
                if p not in seen:
                    seen.add(p)
                    kinds[rk] = kinds.get(rk, 0) + 1
        self.summary.configure(text="%d file%s (%s)%s" % (
            len(seen), "" if len(seen) == 1 else "s", "; ".join("%s: %d" % kv for kv in sorted(kinds.items())) or
            "none loaded", "" if sel == "All days" else " on " + sel) + self._mem_text())

    def _mem_text(self):
        try:
            used, cap = self.app.lib.memory_used()
            return "   |   in memory: %.0f MB of %.0f MB allowed" % (used / 2 ** 20, cap / 2 ** 20)
        except Exception:
            return ""

    def open_day(self, e=None):
        s = self.tv.selection()
        if s:
            self.app.show_date(_dt.date.fromisoformat(str(self.tv.item(s[0])["values"][0])))

    def save(self):
        save_rows_csv(self, "Save the list of loaded files",
                      ["date", "file", "receiver", "stations", "size_kB", "modified", "folder"], self.rows,
                      "VLF loaded files %s.csv" % date_tag())


class MultiDayWindow(ChartWindow):
    """Several days drawn one after the other on one time axis (zoom in with the magnifier)."""

    VALUES = ["Signal", "Signal and quiet-day curve", "Residual (signal - quiet-day curve)", "z-score",
              "Signal minus the day's median"]

    def __init__(self, app):
        ChartWindow.__init__(self, app, "Multi-day chart", figsize=(12, 6.2))
        c = self.ctrl
        self.rng = date_range_picker(c, app, 7)
        self.rng.pack(side="left")
        names = app.lib.channel_names()
        ttk.Label(c, text="  Station").pack(side="left")
        self.st = tk.StringVar(value=names[min(app.lib.channel, len(names) - 1)] if names else "")
        ttk.Combobox(c, textvariable=self.st, values=names, width=34, state="readonly").pack(side="left", padx=3)
        ttk.Label(c, text="  Show").pack(side="left")
        self.val = tk.StringVar(value=self.VALUES[0])
        ttk.Combobox(c, textvariable=self.val, values=self.VALUES, width=30, state="readonly").pack(side="left",
                                                                                                   padx=3)
        self.ev = tk.BooleanVar(value=True)
        self.fl = tk.BooleanVar(value=True)
        self.gp = tk.BooleanVar(value=True)
        self.gap = tk.BooleanVar(value=True)
        # V2.0: the tick boxes and Work out on a second row, so Work out is never pushed off a narrow window
        c2 = ttk.Frame(c.master)
        c2.pack(side="top", fill="x", after=c)
        ttk.Button(c2, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=(0, 10))
        ttk.Checkbutton(c2, text="SID candidates", variable=self.ev, command=self.draw).pack(side="left", padx=2)
        ttk.Checkbutton(c2, text="GOES flares", variable=self.fl, command=self.draw).pack(side="left", padx=2)
        ttk.Checkbutton(c2, text="GOES panel", variable=self.gp, command=self.draw).pack(side="left", padx=2)
        ttk.Checkbutton(c2, text="Close gaps between days", variable=self.gap, command=self.draw).pack(side="left",
                                                                                                     padx=2)
        ttk.Button(self.btns, text="Save data (CSV)…", command=self.save_csv).pack(side="left", padx=4)
        self.res = None
        self.find.set(["Choose the days (or press week / month) and press Work out. Station: %s (%s).\n" % (
            getattr(app, "channel_name", ""), receiver_kind(app.lib)),
            "Use the magnifier on the toolbar under the chart to zoom in; the house button zooms out again."])

    def run(self):
        days = self.rng.get()
        if not days:
            messagebox.showinfo(PROGRAM, "No recorded days in that range.", parent=self)
            return
        if len(days) > 120 and not messagebox.askyesno(
                PROGRAM, "%d days is a lot for one chart and will take a while to read.\n\nCarry on?" % len(days),
                parent=self):
            return
        app = self.app
        import copy as _copy
        names = app.lib.channel_names()
        name = self.st.get()
        k = names.index(name) if name in names else app.lib.channel
        lib = app.lib.snapshot(k)            # same files and file cache; its own station and day cache
        settings = dict(app.settings)
        if len(names) > 1:
            geom = geom_for_channel(app, name)[0]
        else:
            geom = app.geom
        self.station = name
        goes = {d: goes_known(app, d) for d in days}
        k = int(settings.get("qdc_days", 7))
        near = set()
        for d in days:
            near.update(sorted(lib.files, key=lambda x: abs((x - d).days))[:2 * k + 2])

        def job(say):
            out = []
            for i, d in enumerate(days):
                say("Day %d of %d (%s)." % (i + 1, len(days), d))
                if not lib.has_data(d):
                    continue
                out.append(analyse_day(lib, d, geom, settings, goes[d]))
            return out

        def done(res, err):
            if err == "cancelled":
                self.find.set(["Cancelled."])
                return
            if err:
                self.find.set([("Could not draw the days: %s" % err, "h")])
                return
            if not res:
                self.res = None
                self.fig.clear()
                self.fig.text(0.5, 0.5, "Station %s has no data on these days.\nChoose another station or other "
                              "days." % name, ha="center", va="center", fontsize=12, color="#555")
                self.canvas.draw()
                self.find.set(["Station %s has no data from %s to %s." % (name, days[0], days[-1])])
                return
            self.res = res
            self.draw()
        app.run_busy("Multi-day chart", "Reading and analysing %d days" % len(days), job, done,
                     total=lib.to_read(near))

    def series(self, dd):
        v = self.val.get()
        step = float(self.app.settings.get("bin_s", 60))
        if v.startswith("Residual"):
            y = dd.resid
        elif v == "z-score":
            y = dd.z
        elif v.startswith("Signal minus"):
            y = dd.vb - np.nanmedian(dd.vb) if np.isfinite(dd.vb).any() else dd.vb
        else:
            y = dd.vb
        return smooth_display(np.asarray(y, float), step, self.app.settings)

    def draw(self):
        if not self.res:
            return
        import matplotlib.dates as mdates
        app = self.app
        self.fig.clear()
        has_g = self.gp.get() and any(dd.goes is not None and len(dd.goes.t) for dd in self.res)
        if has_g:
            gs = self.fig.add_gridspec(2, 1, height_ratios=[3, 1], hspace=0.05)
            ax = self.fig.add_subplot(gs[0])
            axg = self.fig.add_subplot(gs[1], sharex=ax)
        else:
            ax = self.fig.add_subplot(111)
            axg = None

        epoch = mdates.date2num(_dt.datetime(1970, 1, 1))
        close = self.gap.get()
        cur = {"i": 0, "t0": 0.0}

        def tdt(t):
            if close:      # day number in the list + fraction of that day: missing days take no room
                return cur["i"] + (np.asarray(t, float) - cur["t0"]) / 86400.0
            return np.asarray(t, float) / 86400.0 + epoch
        nev = 0
        nfl = 0
        allv = []
        for i, dd in enumerate(self.res):
            cur["i"], cur["t0"] = i, day_start(dd.date)
            x = tdt(dd.tb)
            y = self.series(dd)
            allv.append(y[np.isfinite(y)])
            ax.fill_between(x, 0, 1, where=dd.daylight >= 0.999, transform=ax.get_xaxis_transform(),
                            color=COL["day"], lw=0, zorder=0)
            ax.plot(x, y, color=COL["sig"] if not self.val.get().startswith(("Residual", "z")) else COL["res"],
                    lw=0.7, zorder=3)
            if self.val.get() == "Signal and quiet-day curve" and dd.qdc is not None:
                ax.plot(x, dd.qdc, color=COL["qdc"], lw=0.7, ls="--", zorder=2)
            ax.axvline(tdt([day_start(dd.date)])[0], color="#888", lw=0.6, zorder=1)
            if self.ev.get():
                for e in dd.events:
                    if e.score >= 45 or e.flare is not None:
                        nev += 1
                        ax.axvspan(tdt([e.start])[0], tdt([e.end])[0], color=verdict_colour(e), alpha=0.35, lw=0,
                                   zorder=2)
            g = dd.goes
            if g is not None:
                if self.fl.get():
                    t0 = day_start(dd.date)
                    for f in g.flares:
                        if t0 <= f["peak"] < t0 + DAY and class_to_flux(f["cls"]) >= 1e-6:
                            nfl += 1
                            ax.axvline(tdt([f["peak"]])[0], color=COL["xray"], lw=0.7, alpha=0.8, zorder=4)
                if axg is not None and len(g.t):
                    k = (g.t >= cur["t0"]) & (g.t < cur["t0"] + DAY)
                    with np.errstate(divide="ignore", invalid="ignore"):
                        axg.semilogy(tdt(g.t[k]), np.where(g.long[k] > 0, g.long[k], np.nan), color=COL["xray"],
                                     lw=0.7)
        fin = np.concatenate(allv) if allv else np.zeros(0)
        if len(fin):
            lo, hi = np.percentile(fin, [0.5, 99.5])
            ax.set_ylim(lo - 0.08 * (hi - lo + 1e-12), hi + 0.12 * (hi - lo + 1e-12))
        if close:
            labels = [dd.date for dd in self.res]
            n = len(labels)

            def fmt(x, pos=None):
                i = int(np.floor(x + 1e-9))
                if 0 <= i < n:
                    h = (x - i) * 24
                    return labels[i].strftime("%d %b") if abs(h) < 0.01 else "%02d:%02d" % (int(h), int(round(
                        (h % 1) * 60)) % 60)
                return ""
            from matplotlib.ticker import FuncFormatter as _FF, MaxNLocator as _ML
            (axg or ax).xaxis.set_major_locator(_ML(nbins=min(16, n + 1), steps=[1, 2, 5, 10], integer=n > 3))
            (axg or ax).xaxis.set_major_formatter(_FF(fmt))
            ax.set_xlim(0, n)
            gaps = [i for i in range(1, n) if (labels[i] - labels[i - 1]).days > 1]
            for i in gaps:
                ax.axvline(i, color="k", lw=1.6, ls=(0, (2, 2)), zorder=5)
        else:
            loc = mdates.AutoDateLocator()
            (axg or ax).xaxis.set_major_locator(loc)
            (axg or ax).xaxis.set_major_formatter(mdates.ConciseDateFormatter(loc))
        if axg is not None:
            ax.tick_params(labelbottom=False)
            axg.set_ylabel("GOES X-ray\n(W/m²)", fontsize=8)
            axg.grid(True, color="#e3e3e3")
            axg.set_ylim(1e-8, 1e-3)
        ax.grid(True, color="#e3e3e3")
        unit = station_units(app.lib, getattr(self, "station", None)) if not self.val.get().startswith(("Residual", "z")) else ""
        ax.set_ylabel("%s%s" % (self.val.get(), (" (%s)" % unit) if unit and self.val.get() != "z-score" else ""),
                      fontsize=9)
        d0, d1 = self.res[0].date, self.res[-1].date
        sl = smooth_label(app.settings)
        self.fig.suptitle("%s – %s – %s to %s (%d days)%s\nyellow: path in daylight; bands: SID "
                          "candidates; red lines: GOES flares ≥ C1; grey lines: midnight UT%s" % (
                              receiver_kind(app.lib, station=getattr(self, "station", None)),
                              getattr(self, "station", ""), d0.strftime("%d %b %Y"),
                              d1.strftime("%d %b %Y"), len(self.res), (", " + sl) if sl else "",
                              "; black dashed: days missing" if close else ""), fontsize=9)
        self.fig.subplots_adjust(left=0.07, right=0.99, top=0.9, bottom=0.08)
        self.canvas.draw()
        per = ["%s: %d candidate%s" % (dd.date, k, "" if k == 1 else "s") for dd, k in
               ((dd, len([e for e in dd.events if e.score >= 45 or e.flare is not None])) for dd in self.res)]
        self.find.set([("%d days, %s to %s\n" % (len(self.res), d0, d1), "h"),
                       "%d SID candidates and %d GOES flares (C1 or larger) shown.\n" % (nev, nfl),
                       "; ".join(per) + "\n",
                       "Zoom in with the magnifier on the toolbar; the house button shows all the days again."])

    def save_csv(self):
        if not self.res:
            return
        rows = []
        for dd in self.res:
            y = self.series(dd)
            for t, a, b in zip(dd.tb, dd.vb, y):
                rows.append((_dt.datetime.fromtimestamp(t, _dt.timezone.utc).strftime("%Y-%m-%d %H:%M:%S"),
                             "%.6g" % a, "%.6g" % b))
        save_rows_csv(self, "Save the multi-day data", ["time_UT", "signal", self.val.get()], rows,
                      "VLF multi-day %s to %s %s.csv" % (self.res[0].date, self.res[-1].date, date_tag()))


# ===========================================================================
# V2.1: SIDs over time compared with GOES flares over time
# ===========================================================================
TIMELINE_BINS = ("auto", "day", "week", "month", "quarter", "year")


def _bin_start(d, b):
    if b == "day":
        return d
    if b == "week":
        return d - _dt.timedelta(days=d.weekday())
    if b == "month":
        return d.replace(day=1)
    if b == "quarter":
        return d.replace(month=3 * ((d.month - 1) // 3) + 1, day=1)
    return d.replace(month=1, day=1)


def _bin_label(s, b):
    if b == "day":
        return s.isoformat()
    if b == "week":
        return "w/c " + s.isoformat()
    if b == "month":
        return s.strftime("%Y-%m")
    if b == "quarter":
        return "%d Q%d" % (s.year, (s.month - 1) // 3 + 1)
    return str(s.year)


def _next_bin(s, b):
    if b == "day":
        return s + _dt.timedelta(days=1)
    if b == "week":
        return s + _dt.timedelta(days=7)
    if b == "month":
        return (s.replace(day=28) + _dt.timedelta(days=4)).replace(day=1)
    if b == "quarter":
        m = s.month + 3
        return s.replace(year=s.year + (m > 12), month=(m - 1) % 12 + 1, day=1)
    return s.replace(year=s.year + 1)


def auto_bin(dates):
    if not dates:
        return "day"
    span = (max(dates) - min(dates)).days + 1
    if span <= 45:
        return "day"
    if span <= 300:
        return "week"
    if span <= 4 * 365:
        return "month"
    if span <= 10 * 365:
        return "quarter"
    return "year"


def sid_timeline(r, binname="auto", mincls="C1"):
    """Counts per period from a survey: VLF SIDs found (likely, daylight, not recurring), those matched with a
    GOES flare, and GOES flares (all of class >= mincls, and those while the signal path was in daylight with
    VLF data). GOES is counted only on days whose flare list is known; a period with no such day has no GOES
    count (not zero)."""
    st = r["settings"]
    step = float(st.get("bin_s", 60))
    dates = sorted(r["dates"])
    b = auto_bin(dates) if binname == "auto" else binname
    minf = class_to_flux(mincls)
    good = [(d, e) for d, e in r["events"] if getattr(e, "vlf_score", e.score) >= 45 and not getattr(e, "recurring", 0)
            and max(e.daylight, e.daylight_peak) >= 0.5]
    rows = {}

    def row(d):
        s = _bin_start(d, b)
        if s not in rows:
            rows[s] = {"start": s, "days": 0, "goes_days": 0, "sids": 0, "sids_matched": 0, "flares": 0,
                       "flares_lit": 0, "flares_lit_seen": 0, "M+": 0}
        return rows[s]
    for d in dates:
        x = row(d)
        x["days"] += 1
        g = r["goes"].get(d)
        known = g is not None and (g.has_catalogue() if hasattr(g, "has_catalogue") else bool(g.flares))
        if not known:
            continue
        x["goes_days"] += 1
        tb, res, dl = r["resid"][d]
        t0 = day_start(d)
        for f in g.flares:
            if not (t0 <= f["peak"] < t0 + DAY) or class_to_flux(f["cls"]) < minf:
                continue
            x["flares"] += 1
            if class_to_flux(f["cls"]) >= 1e-5:
                x["M+"] += 1
            i = int((f["peak"] - t0) / step)
            if 0 <= i < len(dl) and dl[i] >= 0.5 and np.isfinite(res[i]):
                x["flares_lit"] += 1
    for d, e in good:
        x = row(d)
        x["sids"] += 1
        if e.flare is not None:
            x["sids_matched"] += 1
            if class_to_flux(e.flare["cls"]) >= minf:
                x["flares_lit_seen"] += 1
    # fill empty periods between first and last so the time axis is honest
    out = []
    if rows:
        s = min(rows)
        while s <= max(rows):
            out.append(rows.get(s, {"start": s, "days": 0, "goes_days": 0, "sids": 0, "sids_matched": 0,
                                    "flares": 0, "flares_lit": 0, "flares_lit_seen": 0, "M+": 0}))
            s = _next_bin(s, b)
    for x in out:
        x["label"] = _bin_label(x["start"], b)
        x["end"] = _next_bin(x["start"], b) - _dt.timedelta(days=1)
    return {"bin": b, "mincls": mincls, "rows": out, "n_sids": len(good),
            "n_matched": sum(1 for d, e in good if e.flare is not None)}


def timeline_stats(tl):
    """Correlation between SIDs per day of data and GOES flares per day, over periods that have both."""
    xs, ys = [], []
    for x in tl["rows"]:
        if x["days"] and x["goes_days"]:
            xs.append(x["flares"] / x["goes_days"])
            ys.append(x["sids"] / x["days"])
    out = {"n": len(xs)}
    if len(xs) >= 4 and np.std(xs) > 0 and np.std(ys) > 0:
        out["pearson"] = float(np.corrcoef(xs, ys)[0, 1])
        rx = np.argsort(np.argsort(xs))
        ry = np.argsort(np.argsort(ys))
        rho = float(np.corrcoef(rx, ry)[0, 1])
        n = len(xs)
        out["spearman"] = rho
        out["p"] = float(math.erfc(abs(rho) * math.sqrt(n - 1) / math.sqrt(2)))     # normal approximation
    return out


def draw_timeline(fig, tl, per_day=False, title_extra=""):
    fig.clear()
    rows = tl["rows"]
    ax1 = fig.add_subplot(211)
    ax2 = fig.add_subplot(212, sharex=ax1)
    if not rows:
        ax1.text(0.5, 0.5, "No survey results yet", ha="center", transform=ax1.transAxes)
        return
    x = [_dt.datetime.combine(r["start"], _dt.time()) for r in rows]
    w = [max(0.8, ((r["end"] - r["start"]).days + 1) * 0.85) for r in rows]

    def v(r, k, nd):
        if per_day:
            return r[k] / r[nd] if r[nd] else np.nan
        return r[k] if r[nd] else np.nan
    s_all = [v(r, "sids", "days") for r in rows]
    s_m = [v(r, "sids_matched", "days") for r in rows]
    g_all = [v(r, "flares", "goes_days") for r in rows]
    g_lit = [v(r, "flares_lit", "goes_days") for r in rows]
    ax1.bar(x, s_all, width=w, align="edge", color="#2e86c1", label="SIDs found in the VLF data")
    ax1.bar(x, s_m, width=w, align="edge", color="#c0392b", label="of which matched to a GOES flare")
    ax2.bar(x, g_all, width=w, align="edge", color="#f0b27a",
            label="GOES flares %s or larger (all)" % tl["mincls"])
    ax2.bar(x, g_lit, width=w, align="edge", color="#d35400",
            label="of which while the signal path was in daylight")
    nodata = [r for r in rows if not r["days"]]
    for r in nodata:
        for a in (ax1, ax2):
            a.axvspan(_dt.datetime.combine(r["start"], _dt.time()),
                      _dt.datetime.combine(r["end"] + _dt.timedelta(days=1), _dt.time()), color="#eeeeee", lw=0)
    unit = "per day of data" if per_day else "per %s" % tl["bin"]
    ax1.set_ylabel("VLF SIDs %s" % unit)
    ax2.set_ylabel("GOES flares %s" % unit)
    ax1.legend(fontsize=8, loc="upper left")
    ax2.legend(fontsize=8, loc="upper left")
    ax1.set_title("SIDs found by VLF Analyser compared with GOES X-ray flares, by %s%s" % (tl["bin"], title_extra),
                  fontsize=10)
    ax2.set_xlabel("date (grey: no VLF data)")
    for a in (ax1, ax2):
        a.grid(axis="y", alpha=0.3)
    fig.autofmt_xdate()
    fig.tight_layout()


def timeline_rows_csv(tl):
    head = ["period", "from", "to", "days_with_VLF_data", "days_with_GOES_flare_list", "VLF_SIDs",
            "VLF_SIDs_matched_to_GOES", "GOES_flares_%s+" % tl["mincls"], "GOES_flares_M+",
            "GOES_flares_in_path_daylight", "VLF_SIDs_per_day", "GOES_flares_per_day"]
    rows = []
    for x in tl["rows"]:
        rows.append([x["label"], x["start"].isoformat(), x["end"].isoformat(), x["days"], x["goes_days"], x["sids"],
                     x["sids_matched"], x["flares"] if x["goes_days"] else "", x["M+"] if x["goes_days"] else "",
                     x["flares_lit"] if x["goes_days"] else "",
                     "%.3f" % (x["sids"] / x["days"]) if x["days"] else "",
                     "%.3f" % (x["flares"] / x["goes_days"]) if x["goes_days"] else ""])
    return head, rows


class SidTimelineWindow(ChartWindow):
    """Number of SIDs over time from a survey, with the number of GOES flares over the same time (V2.1)."""

    def __init__(self, app):
        ChartWindow.__init__(self, app, "SIDs over time and GOES flares", figsize=(11, 6.5))
        c = self.ctrl
        ttk.Label(c, text="Group by:").pack(side="left")
        self.bin = tk.StringVar(value="auto")
        cb = ttk.Combobox(c, textvariable=self.bin, values=TIMELINE_BINS, width=8, state="readonly")
        cb.pack(side="left", padx=4)
        cb.bind("<<ComboboxSelected>>", lambda e: self.draw())
        ttk.Label(c, text="GOES flares from class:").pack(side="left", padx=(10, 0))
        self.cls = tk.StringVar(value="C1")
        cb2 = ttk.Combobox(c, textvariable=self.cls, values=("B1", "C1", "M1", "X1"), width=5, state="readonly")
        cb2.pack(side="left", padx=4)
        cb2.bind("<<ComboboxSelected>>", lambda e: self.draw())
        self.per_day = tk.BooleanVar(value=False)
        ttk.Checkbutton(c, text="per day of data (fair when periods have different numbers of days)",
                        variable=self.per_day, command=self.draw).pack(side="left", padx=10)
        ttk.Button(self.btns, text="Save counts (CSV)\u2026", command=self.save_csv).pack(side="left")
        ttk.Button(self.btns, text="Save everything (CSV files + pictures) to a folder\u2026",
                   command=self.save_all).pack(side="left", padx=6)
        ttk.Button(self.btns, text="Run a survey\u2026", command=lambda: SurveyWindow(app)).pack(side="left")
        self.draw()

    def tl(self):
        r = self.app.survey
        return sid_timeline(r, self.bin.get(), self.cls.get()) if r else None

    def draw(self):
        try:
            r = self.app.survey
            if not r or not r.get("dates"):
                self.fig.clear()
                ax = self.fig.add_subplot(111)
                ax.axis("off")
                ax.text(0.5, 0.5, "No survey yet.\n\nRun a survey (Analysis > Many days: SID survey) over the "
                                  "dates you want,\nwith 'get GOES data for each day' ticked, then open this "
                                  "window again.", ha="center", va="center")
                self.canvas.draw_idle()
                self.find.set([("Run a survey first.\n", "h")])
                return
            tl = self.tl()
            draw_timeline(self.fig, tl, self.per_day.get(), " - %s" % station_label_for(self.app))
            self.canvas.draw_idle()
            self.find.set(timeline_findings(self.app, r, tl))
        except Exception as e:
            self.error(e)

    def save_csv(self):
        tl = self.tl()
        if not tl:
            return
        head, rows = timeline_rows_csv(tl)
        save_rows_csv(self, "Save counts", head, rows, "VLF SIDs and GOES flares by %s %s.csv" % (tl["bin"], date_tag()))

    def save_all(self):
        r = self.app.survey
        if not r:
            messagebox.showinfo(PROGRAM, "Run a survey first.", parent=self)
            return
        folder = filedialog.askdirectory(parent=self, title="Folder for the SID results")
        if not folder:
            return
        try:
            paths = save_sid_results(self.app, r, folder, self.bin.get(), self.cls.get(), self.per_day.get())
            messagebox.showinfo(PROGRAM, "Saved %d files in\n%s:\n\n%s" % (
                len(paths), folder, "\n".join(os.path.basename(p) for p in paths)), parent=self)
        except Exception as e:
            self.error(e)


def station_label_for(app):
    try:
        return str(getattr(app, "channel_name", "") or "")
    except Exception:
        return ""


def timeline_findings(app, r, tl):
    st = timeline_stats(tl)
    rows = tl["rows"]
    nd = sum(x["days"] for x in rows)
    ng = sum(x["goes_days"] for x in rows)
    nf = sum(x["flares"] for x in rows)
    nl = sum(x["flares_lit"] for x in rows)
    parts = [("SIDs over time\n", "h"),
             ("%d days with VLF data (%s to %s), grouped by %s. %d SIDs found, %d of them at the time of a GOES "
              "flare.\n" % (nd, rows[0]["start"], rows[-1]["end"], tl["bin"], tl["n_sids"], tl["n_matched"]), ""),
             ("GOES: flare lists for %d of these days: %d flares of class %s or larger, %d of them while the signal "
              "path was in daylight (only those can give a SID).\n" % (ng, nf, tl["mincls"], nl), "")]
    if ng == 0:
        parts.append(("No GOES flare lists in this survey, so there is nothing to compare with. Run the survey again "
                      "with 'get GOES data for each day' ticked (needs the internet), or load a GOES flare list "
                      "(GOES menu).\n", "h"))
        return parts
    if "spearman" in st:
        rho = st["spearman"]
        words = ("strong" if abs(rho) >= 0.6 else "moderate" if abs(rho) >= 0.35 else "weak")
        ptxt = (", %s" % p_words(st["p"])) if st.get("p") is not None else ""
        dirn = ("periods with more GOES flares tend to have more SIDs" if rho > 0 else
                "periods with more GOES flares tend to have FEWER SIDs")
        parts.append(("GOES flares per day against SIDs per day: Spearman rho = %.2f over %d periods - a %s "
                      "relation (%s; %s).\n" % (rho, st["n"], words, dirn, ptxt.lstrip(", ") or "p not available"), ""))
        if rho <= 0 or (st.get("p") or 1) >= 0.05:
            parts.append(("A weak or missing relation is common over short surveys: most GOES flares are C class and "
                          "too small to give a SID, SIDs also depend on the time of day and season, and noise or "
                          "interference adds false SIDs. Longer surveys grouped by month show the solar cycle more "
                          "clearly.\n", ""))
    else:
        parts.append(("Too few periods with both VLF data and a GOES flare list to compare the two series "
                      "(at least 4 are needed). Choose a shorter grouping or a longer survey.\n", ""))
    if ng < nd:
        parts.append(("Note: %d days had no GOES flare list; their periods count only the days that had one.\n"
                      % (nd - ng), ""))
    parts.append(("The GOES counts cover only the days of the survey (days with VLF data), so that the two series "
                  "are comparable. Most SIDs come from M and X flares; many C flares are too small to be seen.\n",
                  ""))
    return parts


def save_sid_results(app, r, folder, binname="auto", mincls="C1", per_day=False):
    """V2.1: save the survey's SID list, the days, the counts over time and the timeline picture to a folder."""
    import csv
    tag = date_tag()
    stn = re.sub(r"[^A-Za-z0-9 ._-]+", "_", station_label_for(app)).strip() or "station"
    paths = []

    def w(name, head, rows):
        p = os.path.join(folder, name)
        with open(p, "w", newline="", encoding="utf-8") as f:
            cw = csv.writer(f)
            cw.writerow(head)
            for x in rows:
                cw.writerow(x)
        paths.append(p)
        try:
            import types
            write_provenance_for(types.SimpleNamespace(app=app), p, name)
        except Exception:
            pass
    rows = []
    for d, e in r["events"]:
        rows.append([d.isoformat()] + e.as_row() + ["%.1f" % e.tau_min if np.isfinite(e.tau_min) else "",
                     "yes" if (getattr(e, "vlf_score", e.score) >= 45 and not getattr(e, "recurring", 0) and
                               max(e.daylight, e.daylight_peak) >= 0.5) else "no"])
    w("VLF SID candidates %s %s.csv" % (stn, tag),
      ["date", "start_UT", "peak", "end", "rise_min", "fall_min", "change_V", "change_dB", "S/N", "score", "verdict",
       "importance", "definiteness", "GOES", "decay_time_min", "counted_as_SID"], rows)
    rows = []
    for d in r["dates"]:
        s = r["summaries"][d]
        rows.append([d.isoformat(), "%.3f" % s["coverage"], s["day_med"], s["night_med"], s["ratio"], s["noise"],
                     s["tx_off_min"], s.get("flares", ""), s.get("flares_lit", ""), s.get("seen", ""),
                     s["n_likely"], s.get("quality", "")])
    w("VLF survey days %s %s.csv" % (stn, tag),
      ["date", "coverage", "day_median_V", "night_median_V", "day_night_ratio", "noise_V", "tx_off_min", "flares",
       "flares_lit", "responses_seen", "likely_SIDs", "quality"], rows)
    tl = sid_timeline(r, binname, mincls)
    head, rows = timeline_rows_csv(tl)
    w("VLF SIDs and GOES flares by %s %s %s.csv" % (tl["bin"], stn, tag), head, rows)
    for pd_, nm in ((False, "counts"), (True, "per day")):
        f = agg_fig(11, 6.5)
        draw_timeline(f, tl, pd_, " - %s" % station_label_for(app))
        p = os.path.join(folder, "VLF SIDs and GOES flares over time (%s) %s %s.png" % (nm, stn, tag))
        f.savefig(p, dpi=150)
        paths.append(p)
    return paths



# ===========================================================================
# Multi-station receivers (LRO 134 cm loop antenna with sound card, SuperSID) and screenshots
# ===========================================================================
def geom_for_channel(app, name):
    geom = station_geom(app.lib, name, app.settings)
    tx = tx_for_channel(app.lib.station_base(name)) if app.settings.get("tx_auto", True) else None
    return geom, tx


def analyse_channel(app, d, ch, name, goes=None):
    """Analyse one day of one station with that station's own signal path and receiver position."""
    dd, geom = analyse_station(app.lib, d, ch, app.settings, goes)
    return dd, geom


def live_channels(app, d):
    """Stations (of every receiver loaded) with data on a day: list of (index, name)."""
    return stations_on_day(app.lib, d)


STATION_SCALES = ["Normalised (0\u20131)", "Change from the day's median (%)", "z-score (robust)",
                  "As recorded"]


def plt_cmap(name):
    import matplotlib.cm as _cm
    try:
        return matplotlib.colormaps[name]
    except Exception:
        return _cm.get_cmap(name)


def scale_station(y, how):
    """Put stations with very different levels on one scale."""
    y = np.asarray(y, float)
    f = y[np.isfinite(y)]
    if not len(f) or how == "As recorded":
        return y
    if how.startswith("Normalised"):
        lo, hi = np.percentile(f, [1, 99])
        return (y - lo) / (hi - lo if hi > lo else 1.0)
    med = np.median(f)
    if how.startswith("Change"):
        return 100.0 * (y / med - 1.0) if med != 0 else y - med
    mad = 1.4826 * np.median(np.abs(f - med))
    return (y - med) / (mad if mad > 0 else (np.std(f) or 1.0))


def group_events(per_channel, window_min=10):
    """SIDs of several stations at the same time: list of groups, each a list of (channel name, event)."""
    allev = sorted([(e.start, name, e) for name, evs in per_channel.items() for e in evs], key=lambda x: x[0])
    groups = []
    for t, name, e in allev:
        if groups and t - groups[-1][-1][1].start <= window_min * 60 and name not in [n for n, _ in groups[-1]]:
            groups[-1].append((name, e))
        else:
            groups.append([(name, e)])
    return groups


class AllChannelsWindow(ChartWindow):
    """Every station of a multi-frequency receiver for one day, and SIDs seen on several stations."""

    def __init__(self, app, layout=None):
        ChartWindow.__init__(self, app, "All stations", figsize=(12, 5.2))
        c = self.ctrl
        self.mode = tk.StringVar(value="This day")
        ttk.Radiobutton(c, text="This day (%s)" % (app.cur or "-"), variable=self.mode, value="This day").pack(side="left")
        ttk.Radiobutton(c, text="Search days for SIDs on several stations:", variable=self.mode,
                        value="Range").pack(side="left", padx=(10, 0))
        self.rng = date_range_picker(c, app, 31)
        self.rng.pack(side="left", padx=4)
        self.val = tk.StringVar(value="Signal")
        ttk.Combobox(c, textvariable=self.val, values=["Signal", "Residual"], width=10, state="readonly").pack(
            side="left", padx=4)
        ttk.Button(c, text="Work out", style="Big.TButton", command=self.run).pack(side="left", padx=6)
        self.prog = ttk.Progressbar(c, length=160)
        self.prog.pack(side="left")
        # --- which stations, and how to draw them
        r2 = ttk.Frame(self, padding=(6, 0, 6, 4))
        r2.pack(side="top", fill="x", after=self.ctrl)
        ttk.Label(r2, text="Stations:").pack(side="left")
        self.st_vars = {}
        chosen = app.settings.get("show_stations") or []
        names = app.lib.channel_names()
        stf = ttk.Frame(r2)
        stf.pack(side="left", padx=4)
        for j, nm in enumerate(names):
            v = tk.BooleanVar(value=(nm in chosen) if chosen else True)
            self.st_vars[nm] = v
            ttk.Checkbutton(stf, text=nm, variable=v, command=self.stations_changed).grid(
                row=j // 6, column=j % 6, sticky="w", padx=3)
        ttk.Button(r2, text="All", width=4, command=lambda: self.set_all(True)).pack(side="left", padx=(6, 1))
        ttk.Button(r2, text="None", width=5, command=lambda: self.set_all(False)).pack(side="left", padx=1)
        ttk.Label(r2, text="   Layout:").pack(side="left")
        self.layout = tk.StringVar(value=layout or app.settings.get("stations_layout", "Separate panels"))
        cb = ttk.Combobox(r2, textvariable=self.layout, values=["Separate panels", "One plot"], width=15,
                          state="readonly")
        cb.pack(side="left", padx=3)
        cb.bind("<<ComboboxSelected>>", lambda e: self.stations_changed())
        ttk.Label(r2, text="Scale (one plot):").pack(side="left", padx=(6, 0))
        self.scale = tk.StringVar(value=app.settings.get("stations_scale", "Normalised (0\u20131)"))
        cb = ttk.Combobox(r2, textvariable=self.scale, values=STATION_SCALES, width=26, state="readonly")
        cb.pack(side="left", padx=3)
        cb.bind("<<ComboboxSelected>>", lambda e: self.stations_changed())
        self.val_box_bind = None
        tf = ttk.Frame(self.pw)
        ttk.Label(tf, text="SID candidates found by the search (click a column heading to sort; double-click a row "
                           "to show that day with the candidate marked):", foreground="#1F3A5F").pack(anchor="w")
        fr, self.tv = make_table(tf, ("Date", "Start UT", "Stations", "Seen on", "Best score", "GOES flare",
                                      "Verdict"), [90, 65, 60, 330, 70, 210, 260], 8)
        fr.pack(fill="both", expand=True)
        self.pw.add(tf, weight=2)
        self.tv.bind("<Double-1>", self.open_row)
        self.tv.bind("<Return>", self.open_row)
        self.mark_t = None
        ttk.Button(self.btns, text="Show candidates chart", command=self.candidates_chart).pack(side="left", padx=4)
        ttk.Button(self.btns, text="Save list (CSV)…", command=self.save).pack(side="left")
        self.rows = []
        self.after(100, self.run)

    def run(self):
        if self.mode.get() == "This day":
            self.one_day()
        else:
            self.todo = list(self.rng.get())
            self.rows = []
            self.tv.delete(*self.tv.get_children())
            self.prog.configure(maximum=max(1, len(self.todo)), value=0)
            self.found = []
            self.step_()

    def chosen(self):
        return [n for n, v in self.st_vars.items() if v.get()]

    def set_all(self, on):
        for v in self.st_vars.values():
            v.set(on)
        self.stations_changed()

    def stations_changed(self):
        ch = self.chosen()
        self.app.settings["show_stations"] = [] if len(ch) == len(self.st_vars) else ch
        self.app.settings["stations_layout"] = self.layout.get()
        self.app.settings["stations_scale"] = self.scale.get()
        save_settings(self.app.settings)
        if self.mode.get() == "This day":
            self.one_day(keep_table=bool(self.rows))

    def day_events(self, d):
        app = self.app
        g = goes_known(app, d)
        per, dds = {}, {}
        want = set(self.chosen()) if hasattr(self, "st_vars") else None
        for k, name in live_channels(app, d):
            if want is not None and name not in want:
                continue
            dd, geom = analyse_channel(app, d, k, name, g)
            dds[name] = (dd, geom)
            per[name] = [e for e in dd.events if (e.score >= 45 or e.flare is not None) and
                         not getattr(e, "recurring", 0) and max(e.daylight, e.daylight_peak) >= 0.5]
        return per, dds, g

    def one_day(self, keep_table=False):
        """V2.0: the stations are analysed in the background (with a progress window), so the program never
        stops responding while a day with many stations is read; ticking stations or changing the layout
        afterwards redraws at once from what was worked out."""
        app = self.app
        d = app.cur
        if d is None:
            return
        cache = self.__dict__.setdefault("_day_cache", {})
        key = (d, getattr(app, "lib_gen", 0))
        if key in cache:
            self._draw_day(d, cache[key], keep_table)
            return
        if self.__dict__.get("_working"):
            return

        def job(say):
            g = goes_known(app, d)
            per, dds = {}, {}
            chans = live_channels(app, d)
            for i, (k, name) in enumerate(chans):
                say("Station %d of %d: %s" % (i + 1, len(chans), name))
                dd, geom = analyse_channel(app, d, k, name, g)
                dds[name] = (dd, geom)
                per[name] = [e for e in dd.events if (e.score >= 45 or e.flare is not None) and
                             not getattr(e, "recurring", 0) and max(e.daylight, e.daylight_peak) >= 0.5]
            return per, dds, g

        def done(res, err):
            self._working = False
            try:
                if not self.winfo_exists():
                    return
            except Exception:
                return
            if err:
                self.find.set(["Stopped: %s" % err] if err == "cancelled" else ["Could not analyse %s: %s" % (d, err)])
                return
            cache.clear()
            cache[key] = res
            self._draw_day(d, res, keep_table)
        self._working = True
        self.find.set(["Analysing every station on %s – please wait…" % d])
        if not app.run_busy("All stations", "Analysing every station on %s" % d.strftime("%d %B %Y"), job, done):
            self._working = False
            self.find.set(["Another job is still running – press Work out again when it has finished."])

    def _draw_day(self, d, res, keep_table=False):
        app = self.app
        want = set(self.chosen())
        per = {n: v for n, v in res[0].items() if n in want}
        dds = {n: v for n, v in res[1].items() if n in want}
        g = res[2]
        try:
            self.fig.clear()
            n = len(dds)
            if not n:
                self.find.set(["No station chosen has data on %s (tick the stations above)." % d])
                self.fig.text(0.5, 0.5, "None of the stations ticked has data on %s.\nTick other stations above, "
                              "or press All." % d.strftime("%d %B %Y"), ha="center", va="center", fontsize=12,
                              color="#555")
                self.canvas.draw()
                return
            t0 = day_start(d)
            axs = []
            if self.layout.get() == "One plot":
                axs = self.one_plot(d, per, dds, g)
                n = 0
            for i, (name, (dd, geom)) in enumerate(dds.items() if n else []):
                ax = self.fig.add_subplot(n, 1, i + 1, sharex=axs[0] if axs else None)
                axs.append(ax)
                h = (dd.tb - t0) / 3600
                ax.fill_between(h, 0, 1, where=dd.daylight >= 0.999, transform=ax.get_xaxis_transform(),
                                color=COL["day"], lw=0)
                y = dd.resid if self.val.get() == "Residual" else dd.vb
                ax.plot(h, smooth_display(y, float(app.settings.get("bin_s", 60)), app.settings),
                        color=COL["res"] if self.val.get() == "Residual" else COL["sig"], lw=0.8)
                if self.val.get() != "Residual" and dd.qdc is not None:
                    ax.plot(h, dd.qdc, color=COL["qdc"], lw=0.8, ls="--")
                for e in per[name]:
                    ax.axvspan((e.start - t0) / 3600, (e.end - t0) / 3600, color=verdict_colour(e), alpha=0.3, lw=0)
                if g is not None:
                    for f in g.flares:
                        if class_to_flux(f["cls"]) >= 1e-6:
                            ax.axvline((f["peak"] - t0) / 3600, color=COL["xray"], lw=0.6, alpha=0.7)
                tx = geom.tx
                ax.text(0.003, 0.92, "%s  (%s %.2f kHz, %s, %.0f km)" % (name, tx[0], tx[1], tx[2], geom.length_km),
                        transform=ax.transAxes, fontsize=8, va="top", fontweight="bold",
                        bbox=dict(facecolor="white", alpha=0.7, lw=0))
                ax.tick_params(labelsize=7)
                fin = y[np.isfinite(y)]
                if len(fin):
                    lo, hi = np.percentile(fin, [1, 99])
                    ax.set_ylim(lo - 0.1 * (hi - lo + 1e-9), hi + 0.25 * (hi - lo + 1e-9))
                if i < n - 1:
                    ax.tick_params(labelbottom=False)
            n = len(dds)
            axs[-1].xaxis.set_major_formatter(FuncFormatter(hm_formatter))
            axs[-1].set_xlim(0, 24)
            if self.layout.get() != "One plot":
                self.fig.suptitle("%s – %s – %d station%s (yellow: that path in daylight; bands: SID candidates; red: "
                                  "GOES flares ≥ C1)" % (receiver_kind(app.lib, d, station=""), d.strftime("%d %B %Y"), n,
                                                         "" if n == 1 else "s"), fontsize=10)
            if self.mark_t is not None:
                for ax in axs:
                    ax.axvline(self.mark_t, color="k", lw=1.6, ls="--", zorder=6)
                axs[0].annotate("selected candidate %s UT" % fmt_hm(day_start(d) + self.mark_t * 3600),
                                xy=(self.mark_t, 1.0), xycoords=axs[0].get_xaxis_transform(), xytext=(4, -12),
                                textcoords="offset points", fontsize=9, fontweight="bold")
                self.mark_t = None
            self.fig.subplots_adjust(left=0.06, right=0.99, top=0.9 if self.layout.get() == "One plot" else 0.93,
                                     bottom=0.07, hspace=0.12)
            self.canvas.draw()
            groups = group_events(per)
            if not keep_table:
                self.rows = []
                self.tv.delete(*self.tv.get_children())
            parts = [("SIDs on %s across %d stations\n" % (d, n), "h")]
            for gr in groups:
                if not keep_table:
                    self.add_row(d, gr)
            multi = [gr for gr in groups if len(gr) >= 2]
            parts.append("%d SID candidates in daylight; %d time%s when 2 or more stations changed together.\n" % (
                sum(len(v) for v in per.values()), len(multi), "" if len(multi) == 1 else "s"))
            parts.append("A change seen at the same moment on several stations, over different paths, is much more "
                         "likely to be solar than one seen on a single station, which may be the transmitter or "
                         "local interference.\n")
            for name, (dd_, geom_) in dds.items():
                ws = [w for w in getattr(dd_, "warnings", []) if w[0] in ("high", "medium")]
                good = [e for e in dd_.events if e.score >= 45 and not getattr(e, "artefact", "")]
                parts.append(("%s: " % name, "b"))
                parts.append("%d SID candidate%s; %s\n" % (len(good), "" if len(good) == 1 else "s",
                                                            "; ".join("%s%s" % ("\u26a0 " if w[0] == "high" else "",
                                                                                w[1]) for w in ws) or
                                                            "no data warnings"))
            self.find.set(parts)
        except Exception as e:
            self.error(e)

    def one_plot(self, d, per, dds, g):
        """The chosen stations drawn together on one plot (each scaled as chosen), GOES below."""
        app = self.app
        t0 = day_start(d)
        has_g = g is not None and len(g.t) > 0
        if has_g:
            gs = self.fig.add_gridspec(2, 1, height_ratios=[3.2, 1.1], hspace=0.06)
            ax = self.fig.add_subplot(gs[0])
            axg = self.fig.add_subplot(gs[1], sharex=ax)
        else:
            ax = self.fig.add_subplot(111)
            axg = None
        cmap = plt_cmap("tab10")
        lit = None
        lit_h = None
        sc = self.scale.get()
        step = float(app.settings.get("bin_s", 60))
        for i, (name, (dd, geom)) in enumerate(dds.items()):
            h = (dd.tb - t0) / 3600
            y = dd.resid if self.val.get() == "Residual" else dd.vb
            y = scale_station(smooth_display(y, step, app.settings), sc)
            c = cmap(i % 10)
            tx = geom.tx
            ax.plot(h, y, color=c, lw=1.0, label="%s (%s %.2f kHz, %.0f km)" % (name, tx[0], tx[1], geom.length_km))
            for e in per[name]:
                ax.axvspan((e.start - t0) / 3600, (e.end - t0) / 3600, color=c, alpha=0.15, lw=0)
                ax.axvline((e.peak - t0) / 3600, color=c, lw=1.0, ls=":")
            if lit is None:
                lit_h, lit = h, dd.daylight.copy()
            else:
                lit = np.minimum(lit, np.interp(lit_h, h, dd.daylight, left=0, right=0))
        if lit is not None:
            ax.fill_between(lit_h, 0, 1, where=lit >= 0.999, transform=ax.get_xaxis_transform(), color=COL["day"],
                            lw=0, zorder=0)
        if g is not None:
            for f in g.flares:
                if class_to_flux(f["cls"]) >= 1e-6:
                    ax.axvline((f["peak"] - t0) / 3600, color=COL["xray"], lw=0.7, alpha=0.8)
        ax.set_ylabel({"As recorded": "Signal (%s)" % app.lib.units}.get(sc, sc), fontsize=9)
        ax.grid(True, color="#e3e3e3")
        ax.legend(loc="upper left", fontsize=8, ncol=2, framealpha=0.8)
        if axg is not None:
            gh = (g.t - t0) / 3600
            with np.errstate(divide="ignore", invalid="ignore"):
                axg.semilogy(gh, np.where(g.long > 0, g.long, np.nan), color=COL["xray"], lw=0.9)
            axg.set_ylabel("GOES X-ray\n(W/m\u00b2)", fontsize=8)
            axg.grid(True, color="#e3e3e3")
            ax.tick_params(labelbottom=False)
        sl = smooth_label(app.settings)
        self.fig.suptitle("%s \u2013 %s \u2013 %d station%s on one plot, %s%s\nyellow: every chosen path in "
                          "daylight; shaded and dotted: SID candidates in the station's colour; red: GOES flares "
                          "\u2265 C1" % (receiver_kind(app.lib, d, station=""), d.strftime("%d %B %Y"), len(dds),
                                          "" if len(dds) == 1 else "s", sc.lower(), (", " + sl) if sl else ""),
                          fontsize=9)
        return [ax] + ([axg] if axg is not None else [])

    def add_row(self, d, gr):
        e0 = min((e for _, e in gr), key=lambda e: e.start)
        best = max((e for _, e in gr), key=lambda e: e.score)
        fl = next((e.flare for _, e in gr if e.flare is not None), None)
        verdict = ("Seen on %d stations" % len(gr)) if len(gr) >= 2 else best.verdict
        if fl and len(gr) >= 2:
            verdict = "SID on %d stations, with a GOES flare" % len(gr)
        row = (d.isoformat(), fmt_hm(e0.start), len(gr), ", ".join(n for n, _ in gr), "%.0f" % best.score,
               ("%s, peak %s" % (fl["cls"], fmt_hm(fl["peak"]))) if fl else "", verdict)
        self.rows.append(row)
        self.tv.insert("", "end", values=row)

    def step_(self):
        if not self.todo:
            multi = [r for r in self.rows if r[2] >= 2]
            parts = [("Search finished\n", "h"),
                     "%d candidate times; %d seen on 2 or more stations (%d of those with a GOES flare).\n" % (
                         len(self.rows), len(multi), sum(1 for r in multi if r[5])),
                     "They are listed in the table below and drawn on the chart above (Show candidates chart). "
                     "Double-click a row to see that day's stations with the candidate marked.\n\n"]
            for r in sorted(self.rows, key=lambda r: (-int(r[2] or 0), r[0], r[1])):
                parts.append("%s %s UT  %d station%s (%s)  score %s  %s  %s\n" % (
                    r[0], r[1], int(r[2] or 0), "" if r[2] == 1 else "s", r[3], r[4], r[5] or "no GOES flare", r[6]))
            self.find.set(parts)
            self.candidates_chart()
            return
        d = self.todo.pop(0)
        try:
            per, dds, g = self.day_events(d)
            for gr in group_events(per):
                self.add_row(d, gr)
        except Exception as e:
            self.rows.append((d.isoformat(), "", 0, "error: %s" % e, "", "", ""))
        self.prog.step(1)
        self.after(1, self.step_)

    def open_row(self, e=None):
        sel = self.tv.selection()
        if sel:
            vals = self.tv.item(sel[0])["values"]
            d = _dt.date.fromisoformat(str(vals[0]))
            try:
                hh, mm = str(vals[1]).split(":")[:2]
                self.mark_t = int(hh) + int(mm) / 60.0
            except (ValueError, IndexError):
                self.mark_t = None
            self.app.show_date(d, then=lambda: (self.mode.set("This day"), self.one_day(keep_table=True)))

    def candidates_chart(self):
        """All the candidates of the search: date against time of day; size = number of stations."""
        if not self.rows:
            return
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        xs, ys, ss, cs = [], [], [], []
        for r in self.rows:
            try:
                d = _dt.date.fromisoformat(str(r[0]))
                hh, mm = str(r[1]).split(":")[:2]
            except (ValueError, IndexError):
                continue
            xs.append(_dt.datetime(d.year, d.month, d.day))
            ys.append(int(hh) + int(mm) / 60.0)
            n = int(r[2] or 1)
            ss.append(25 + 45 * (n - 1))
            cs.append(COL["confirmed"] if r[5] else ("#e67e22" if n >= 2 else "#7f8c8d"))
        ax.scatter(xs, ys, s=ss, c=cs, edgecolors="k", linewidths=0.5, zorder=3)
        ax.set_ylim(0, 24)
        ax.set_yticks(range(0, 25, 3))
        ax.set_ylabel("Start time (UT, hours)")
        ax.grid(True, color="#e3e3e3")
        from matplotlib.lines import Line2D
        hd = [Line2D([], [], marker="o", ls="", mfc=c, mec="k", ms=8, label=l) for c, l in (
            (COL["confirmed"], "with a GOES flare"), ("#e67e22", "seen on 2 or more stations"),
            ("#7f8c8d", "one station only"))]
        ax.legend(handles=hd, loc="upper right", fontsize=8)
        self.fig.autofmt_xdate()
        self.fig.suptitle("%s – %d SID candidates found by the search (bigger dot = more stations); "
                          "double-click a row in the table to see that day" % (receiver_kind(self.app.lib, station=""),
                                                                               len(self.rows)), fontsize=10)
        self.canvas.draw()

    def save(self):
        save_rows_csv(self, "Save", ["date", "start_UT", "stations", "seen_on", "best_score", "GOES", "verdict"],
                      self.rows, "VLF multi-station SIDs %s.csv" % date_tag())


# ---------------------------------------------------------------------------
class MosaicWindow(tk.Toplevel):
    """The hourly screenshots of a day joined into one full-day picture."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Day mosaic of screenshots – %s" % PROGRAM)
        self.geometry("1350x620")
        c = ttk.Frame(self, padding=4)
        c.pack(fill="x")
        ttk.Button(c, text="◀ Day", command=lambda: self.step(-1)).pack(side="left")
        self.lbl = ttk.Label(c, text="", font=("Segoe UI", 10, "bold"))
        self.lbl.pack(side="left", padx=8)
        ttk.Button(c, text="Day ▶", command=lambda: self.step(1)).pack(side="left")
        ttk.Button(c, text="Whole day", command=lambda: self.setx(0, 24)).pack(side="left", padx=8)
        ttk.Button(c, text="Save full-size picture…", command=self.save).pack(side="left")
        ttk.Label(c, text="Mouse wheel: zoom; double-click: whole day. Each hour comes from the screenshot saved at "
                  "the end of it.", foreground="#555").pack(side="left", padx=10)
        self.fig = Figure(figsize=(13, 5), dpi=96, facecolor="white")
        self.canvas = FigureCanvasTkAgg(self.fig, master=self)
        nt = NavigationToolbar2Tk(self.canvas, self, pack_toolbar=False)
        nt.update()
        nt.pack(side="bottom", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)
        self.canvas.mpl_connect("scroll_event", self.scroll)
        self.canvas.mpl_connect("button_press_event", lambda e: self.setx(0, 24) if e.dblclick else None)
        self.d = app.cur
        self.draw()

    def paths(self, d):
        return [p for p in self.app.lib.files.get(d, []) + self.app.lib.files.get(d + _dt.timedelta(days=1), [])
                if p.lower().endswith(SHOT_EXT_E)]

    def draw(self):
        if self.d is None:
            return
        cfg = _SHOT_CFG["cfg"]
        img, pxh = day_mosaic(self.paths(self.d), self.d, cfg)
        self.img = img
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        self.ax = ax
        if img is None:
            ax.text(0.5, 0.5, "No screenshots for %s" % self.d, ha="center", transform=ax.transAxes)
        else:
            ax.imshow(img, aspect="auto", extent=[0, 24, cfg["v_bottom"], cfg["v_top"]], interpolation="nearest")
            ax.xaxis.set_major_formatter(FuncFormatter(hm_formatter))
            ax.xaxis.set_major_locator(MaxNLocator(nbins=13, steps=[1, 2, 3, 6]))
            ax.set_xlabel("Time (UT)")
            ax.set_ylabel("Signal level")
            for tt, lab in terminator_times(self.app.geom, self.d):
                ax.axvline((tt - day_start(self.d)) / 3600, color=COL["term"], lw=0.6, ls=":")
            g = goes_known(self.app, self.d)
            if g is not None:
                for f in g.flares:
                    if class_to_flux(f["cls"]) >= 1e-6:
                        x = (f["peak"] - day_start(self.d)) / 3600
                        ax.axvline(x, color="red", lw=0.8)
                        ax.text(x, cfg["v_top"], f["cls"], color="red", fontsize=7, ha="center", va="bottom")
        self.lbl.configure(text=self.d.strftime("%A %d %B %Y"))
        ax.set_xlim(0, 24)
        self.fig.tight_layout()
        self.canvas.draw()

    def step(self, k):
        ds = [d for d in self.app.dates if self.paths(d)]
        if not ds:
            return
        if self.d not in ds:
            self.d = ds[-1]
        else:
            i = ds.index(self.d) + k
            if 0 <= i < len(ds):
                self.d = ds[i]
        self.draw()

    def setx(self, a, b):
        self.ax.set_xlim(max(0, a), min(24, b))
        self.canvas.draw()

    def scroll(self, e):
        if e.inaxes is None or e.xdata is None:
            return
        a, b = self.ax.get_xlim()
        f = 0.7 if e.button == "up" else 1 / 0.7
        w = min(24, max(0.1, (b - a) * f))
        c = e.xdata
        a = c - (c - a) * w / (b - a)
        self.setx(min(max(0, a), 24 - w), min(max(0, a), 24 - w) + w)

    def save(self):
        if getattr(self, "img", None) is None:
            return
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".png",
                                         initialfile="Screenshot mosaic %s %s.png" % (self.d.isoformat(), date_tag()),
                                         filetypes=[("PNG", "*.png")])
        if p:
            import matplotlib.image as mpimg
            mpimg.imsave(p, self.img.astype(np.uint8))


# ---------------------------------------------------------------------------
class ShotSettingsDialog(tk.Toplevel):
    """How screenshots are read: plot area, scale, time from the file name, trace colours."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Screenshot settings – %s" % PROGRAM)
        self.transient(app.root)
        cfg = shot_settings(app.settings)
        f = ttk.Frame(self, padding=10)
        f.pack(fill="both", expand=True)
        ttk.Label(f, text="For screenshots of strip charts (e.g. the LRO 134 cm loop antenna with a sound card). The traces are "
                  "read back from the picture by colour.", wraplength=640).grid(row=0, column=0, columnspan=4, sticky="w")
        self.v = {}
        items = [("pattern", "File name pattern (regular expression)", 40), ("order", "Groups in order (D M Y H N)", 8),
                 ("x0", "Plot area: left pixel", 6), ("x1", "right pixel (= time in the file name)", 6),
                 ("y_top", "top pixel", 6), ("y_bottom", "bottom pixel", 6), ("v_top", "Value at the top", 8),
                 ("v_bottom", "Value at the bottom", 8), ("sec_per_px", "Seconds per pixel", 8),
                 ("time_offset_h", "Hours to subtract from file-name times to get UT", 6),
                 ("colour_tol", "Colour tolerance", 6)]
        for i, (k, lab, w) in enumerate(items):
            ttk.Label(f, text=lab).grid(row=1 + i, column=0, sticky="w")
            var = tk.StringVar(value=str(cfg[k]))
            ttk.Entry(f, textvariable=var, width=w).grid(row=1 + i, column=1, sticky="w")
            self.v[k] = var
        self.bst = tk.BooleanVar(value=bool(app.settings.get("shot_bst", False)))
        ttk.Checkbutton(f, text="File-name times are UK clock time (BST in summer)", variable=self.bst).grid(
            row=13, column=0, columnspan=2, sticky="w")
        ttk.Label(f, text="Stations and trace colours (one per line:  name: R,G,B; R,G,B  – a second colour for "
                  "thin or faded lines)").grid(row=14, column=0, columnspan=4, sticky="w", pady=(8, 0))
        self.col = tk.Text(f, width=70, height=9, font=("Consolas", 9))
        self.col.grid(row=15, column=0, columnspan=4, sticky="w")
        for name, rgbs in cfg["colours"]:
            if rgbs and not isinstance(rgbs[0], (list, tuple)):
                rgbs = [rgbs]
            self.col.insert("end", "%s: %s\n" % (name, "; ".join(",".join(str(int(x)) for x in c) for c in rgbs)))
        b = ttk.Frame(f)
        b.grid(row=16, column=0, columnspan=4, sticky="w", pady=8)
        ttk.Button(b, text="Find the plot area in a picture…", command=self.detect).pack(side="left")
        ttk.Button(b, text="Check the time scale (line up overlapping screenshots)", command=self.check).pack(
            side="left", padx=6)
        ttk.Button(b, text="Back to the LRO 134 cm loop antenna layout", command=self.defaults).pack(side="left")
        ttk.Button(b, text="How are the pictures combined?",
                   command=lambda: TextWindow(self.app if hasattr(self, "app") else self.master,
                                              "How screenshots are combined", SCREENSHOT_HOWTO)).pack(side="left",
                                                                                                       padx=4)
        bb = ttk.Frame(f)
        bb.grid(row=17, column=0, columnspan=4, sticky="e")
        ttk.Button(bb, text="Save", command=self.ok).pack(side="right")
        ttk.Button(bb, text="Cancel", command=self.destroy).pack(side="right", padx=6)
        self.msg = ttk.Label(f, text="", foreground="#1f4e9c", wraplength=640)
        self.msg.grid(row=18, column=0, columnspan=4, sticky="w")

    def cfg_now(self):
        cfg = shot_settings(self.app.settings)
        for k, var in self.v.items():
            x = var.get().strip()
            cfg[k] = x if k in ("pattern", "order") else (int(float(x)) if k in ("x0", "x1", "y_top", "y_bottom")
                                                          else float(x))
        cols = []
        for line in self.col.get("1.0", "end").splitlines():
            if ":" not in line:
                continue
            name, rest = line.split(":", 1)
            rgbs = []
            for part in rest.split(";"):
                nums = [int(float(x)) for x in re.findall(r"[\d.]+", part)]
                if len(nums) == 3:
                    rgbs.append(nums)
            if rgbs:
                cols.append([name.strip(), rgbs])
        cfg["colours"] = cols
        return cfg

    def detect(self):
        p = filedialog.askopenfilename(parent=self, title="A screenshot", filetypes=[("Pictures", "*.jpg *.png *.bmp")])
        if not p:
            return
        a = load_image(p)
        x0, x1, yt, yb = detect_plot_area(a, dict(self.cfg_now(), auto_area=True))
        for k, v in (("x0", x0), ("x1", x1), ("y_top", yt), ("y_bottom", yb)):
            self.v[k].set(str(v))
        self.msg.configure(text="Plot area found: x %d to %d, y %d to %d. Check that the top and bottom lines are the "
                                "top and bottom values of the scale." % (x0, x1, yt, yb))

    def check(self):
        try:
            cfg = self.cfg_now()
            d = self.app.cur
            ps = [p for p in self.app.lib.files.get(d, []) if p.lower().endswith(SHOT_EXT_E)] if d else []
            if len(ps) < 2:
                self.msg.configure(text="Open a folder of screenshots and show a day first.")
                return
            r = check_time_scale(ps, cfg)
            if r is None:
                self.msg.configure(text="No overlapping screenshots could be lined up.")
                return
            self.v["sec_per_px"].set("%.2f" % r[0])
            self.msg.configure(text="Overlapping screenshots line up at %.2f seconds per pixel (median difference "
                                    "%.2f, %d pairs). Saved when you press Save." % r)
        except Exception as e:
            self.msg.configure(text=str(e))

    def defaults(self):
        for k, var in self.v.items():
            var.set(str(DEFAULT_SHOT[k]))
        self.col.delete("1.0", "end")
        for name, rgbs in DEFAULT_SHOT["colours"]:
            self.col.insert("end", "%s: %s\n" % (name, "; ".join(",".join(str(x) for x in c) for c in rgbs)))

    def ok(self):
        try:
            cfg = self.cfg_now()
        except ValueError as e:
            messagebox.showerror(PROGRAM, "Please check the numbers: %s" % e, parent=self)
            return
        cfg.pop("bst", None)
        self.app.settings["shot"] = cfg
        self.app.settings["shot_bst"] = self.bst.get()
        save_settings(self.app.settings)
        set_shot_config(self.app.settings)
        self.destroy()
        if self.app.lib.root:
            self.app.open_folder(self.app.lib.root)


# ===========================================================================
# V1.8: several receivers - their names and positions; SIDs matching GOES flares on every station
# ===========================================================================
class ReceiversWindow(tk.Toplevel):
    """Every receiver loaded, with a name and (if it is somewhere else) its own position."""

    def __init__(self, app):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Receivers loaded – %s" % PROGRAM)
        self.geometry("1100x520")
        ttk.Label(self, text="Every folder you open (File > Add another receiver's folder) is a receiver of its own, "
                  "and so is each kind of recording inside a folder. With more than one receiver, the receiver's "
                  "name is added to each station's name, e.g. 'NAA [SuperSID]'. Give a receiver its own position if "
                  "it is not at the position in Settings: its signal paths and daylight are then worked out from "
                  "there.", wraplength=1060, padding=8, foreground="#1F3A5F").pack(fill="x")
        fr, self.tv = make_table(self, ("Name", "Kind", "Folder", "Files", "First day", "Last day", "Stations",
                                        "Position"), [150, 80, 300, 55, 85, 85, 220, 120], 8)
        fr.pack(fill="both", expand=True, padx=6)
        self.tv.bind("<<TreeviewSelect>>", self.pick)
        ed = ttk.Frame(self, padding=6)
        ed.pack(fill="x")
        self.nm, self.lat, self.lon = tk.StringVar(), tk.StringVar(), tk.StringVar()
        ttk.Label(ed, text="Name").pack(side="left")
        ttk.Entry(ed, textvariable=self.nm, width=22).pack(side="left", padx=4)
        ttk.Label(ed, text="Latitude").pack(side="left", padx=(10, 0))
        ttk.Entry(ed, textvariable=self.lat, width=9).pack(side="left", padx=4)
        ttk.Label(ed, text="Longitude (west negative)").pack(side="left")
        ttk.Entry(ed, textvariable=self.lon, width=9).pack(side="left", padx=4)
        ttk.Label(ed, text="(leave the position empty to use Settings)", foreground="#666").pack(side="left")
        ttk.Button(ed, text="Apply to this receiver", command=self.apply).pack(side="left", padx=8)
        bf = ttk.Frame(self, padding=6)
        bf.pack(fill="x")
        ttk.Button(bf, text="Add another receiver's folder…",
                   command=lambda: (self.destroy(), app.ask_folder(add=True))).pack(side="left")
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        self.items = {}
        self.fill()

    def fill(self):
        self.tv.delete(*self.tv.get_children())
        self.items = {}
        pos = self.app.settings.get("rx_positions") or {}
        for r in self.app.lib.receivers():
            p = pos.get(r["name"])
            iid = self.tv.insert("", "end", values=(
                r["name"], r["kind"], r["folder"], r["files"], r["first"], r["last"],
                ", ".join(self.app.lib.station_base(x) for x in r["stations"][:10]) +
                (" …" if len(r["stations"]) > 10 else ""),
                ("%.3f, %.3f" % tuple(p)) if p else "as in Settings"))
            self.items[iid] = r

    def pick(self, e=None):
        sel = self.tv.selection()
        if not sel:
            return
        r = self.items[sel[0]]
        self.nm.set(r["name"])
        p = (self.app.settings.get("rx_positions") or {}).get(r["name"])
        self.lat.set("%.4f" % p[0] if p else "")
        self.lon.set("%.4f" % p[1] if p else "")

    def apply(self):
        sel = self.tv.selection()
        if not sel:
            messagebox.showinfo(PROGRAM, "Choose a receiver in the list first.", parent=self)
            return
        r = self.items[sel[0]]
        app = self.app
        new = self.nm.get().strip()[:40] or r["name"]
        if new != r["name"] and new in [x["name"] for x in app.lib.receivers()]:
            # two folders of one receiver (e.g. one per year): the same name joins them into one receiver
            if not messagebox.askyesno(PROGRAM, "Another receiver is already called %s.\n\nJoin them into one "
                                       "receiver? Do this only if both folders hold recordings of the same receiver "
                                       "(stations of the same name are then joined)." % new, parent=self):
                return
        pos = dict(app.settings.get("rx_positions") or {})
        la, lo = self.lat.get().strip(), self.lon.get().strip()
        if la or lo:
            try:
                la, lo = float(la), float(lo)
                if not (-90 <= la <= 90 and -180 <= lo <= 180):
                    raise ValueError
            except ValueError:
                messagebox.showerror(PROGRAM, "Latitude -90 to 90 and longitude -180 to 180, please.", parent=self)
                return
            pos.pop(r["name"], None)
            pos[new] = [la, lo]
        else:
            pos.pop(r["name"], None)
            pos.pop(new, None)
        names = dict(app.settings.get("rx_names") or {})
        names[r["key"]] = new
        app.settings["rx_names"] = names
        app.settings["rx_positions"] = pos
        save_settings(app.settings)
        app.lib.rx_user_names = dict(names)
        app.lib._kind()
        app.lib.cache = {}
        app.lib.cache_order = []
        app.goes_cache = dict(app.goes_cache)
        app.after_open("Receiver %s: name and position saved" % new, prefer=app.cur)
        self.fill()


def _station_index(lib, row):
    """Index of a station of a row in the current station list (names may have changed since)."""
    names = lib.channel_names()
    if row.get("channel") in names:
        return names.index(row["channel"])
    for k, n in enumerate(names):
        if lib.station_base(n) == row.get("station") and lib.station_receiver(n) == row.get("receiver"):
            return k
    for k, n in enumerate(names):
        if lib.station_base(n) == row.get("station"):
            return k
    return None


RX_COLOURS = ["#1f4e9c", "#c0392b", "#2e8b57", "#8e44ad", "#d35400", "#16a085", "#7f8c8d", "#b7950b"]


class GoesMatchWindow(ChartWindow):
    """SIDs found by every receiver and every station that match a GOES flare: a table with the receiver
    and station of each; click 'show' (or double-click a row) for the trace with the SID marked."""

    def __init__(self, app):
        ChartWindow.__init__(self, app, "SIDs matching GOES flares (all receivers)", size="1350x900",
                             figsize=(12, 3.6))
        c = self.ctrl
        self.rng = date_range_picker(c, app, 31)
        self.rng.pack(side="left")
        ttk.Label(c, text="  Smallest flare").pack(side="left")
        self.minc = tk.StringVar(value="any")
        ttk.Combobox(c, textvariable=self.minc, values=["any", "B1", "C1", "M1", "X1"], width=5,
                     state="readonly").pack(side="left", padx=3)
        self.unmatched = tk.BooleanVar(value=False)
        ttk.Checkbutton(c, text="also SID candidates with no flare", variable=self.unmatched).pack(side="left",
                                                                                                  padx=6)
        self.dl = tk.BooleanVar(value=True)
        ttk.Checkbutton(c, text="get GOES data", variable=self.dl).pack(side="left")
        ttk.Button(c, text="Work out", style="Big.TButton", command=self.start).pack(side="left", padx=8)
        ttk.Button(c, text="Stop", command=self.stop).pack(side="left")
        self.prog = ttk.Progressbar(c, length=170)
        self.prog.pack(side="left", padx=6)
        self.lbl = ttk.Label(c, text="")
        self.lbl.pack(side="left")
        # receivers and stations to use
        r2 = ttk.Frame(self, padding=(6, 0, 6, 4))
        r2.pack(side="top", fill="x", after=self.ctrl)
        ttk.Label(r2, text="Receivers:").pack(side="left")
        self.rx_vars = {}
        for r in app.lib.receivers():
            v = tk.BooleanVar(value=True)
            self.rx_vars[r["name"]] = v
            ttk.Checkbutton(r2, text="%s (%d station%s)" % (r["name"], len(r["stations"]),
                                                           "" if len(r["stations"]) == 1 else "s"),
                            variable=v).pack(side="left", padx=4)
        ttk.Label(r2, text="   List:").pack(side="left")
        self.view = tk.StringVar(value="each SID")
        cb = ttk.Combobox(r2, textvariable=self.view, values=["each SID", "each flare"], width=10, state="readonly")
        cb.pack(side="left", padx=3)
        cb.bind("<<ComboboxSelected>>", lambda e: self.fill())
        # table
        tf = ttk.Frame(self.pw)
        ttk.Label(tf, text="Click ▶ show (or double-click a row) to see the trace with the SID marked. Click a "
                  "column heading to sort.", foreground="#1F3A5F").pack(anchor="w")
        self.tf = tf
        self.cols_sid = ("Trace", "Date", "SID start", "SID peak", "Receiver", "Station", "Transmitter",
                         "GOES flare", "Flare peak", "Lag (min)", "Change", "Score", "Also seen on", "Verdict",
                         "Data warning")
        self.cols_fl = ("Trace", "Date", "GOES flare", "Flare peak", "Receivers", "Stations", "Detected on")
        self.tbl = None
        self.pw.add(tf, weight=3)
        self.make_tbl(self.cols_sid, [62, 85, 62, 62, 110, 90, 120, 80, 70, 65, 80, 50, 200, 230, 260])
        ttk.Button(self.btns, text="Save list (CSV)…", command=self.save).pack(side="left")
        ttk.Button(self.btns, text="Show the trace of the selected row", command=self.open_sel).pack(side="left",
                                                                                                    padx=4)
        self.rows, self.items, self.goes = [], {}, {}
        self.per_station = {}
        self.running = False
        self.canvas.mpl_connect("pick_event", self.on_pick)
        self.find.set([("SIDs matching GOES flares\n", "h"),
                       "Choose the days and press Work out. Every station of every receiver ticked is analysed "
                       "with its own signal path, and every SID candidate that falls at the time of a GOES X-ray "
                       "flare is listed with the receiver and station that saw it.\n"])

    def make_tbl(self, cols, widths):
        if self.tbl is not None:
            self.tbl.destroy()
        fr, self.tv = make_table(self.tf, cols, widths, 12)
        fr.pack(fill="both", expand=True)
        self.tbl = fr
        self.tv.tag_configure("link", foreground="#0b5cad")
        self.tv.tag_configure("multi", background="#eef6ee")
        self.tv.tag_configure("warn", background="#fdecea")
        self.tv.bind("<Double-1>", lambda e: self.open_sel())
        self.tv.bind("<Return>", lambda e: self.open_sel())
        self.tv.bind("<ButtonRelease-1>", self.click)

    # ------------------------------------------------------------ the search
    def start(self):
        if self.running:
            return
        app = self.app
        days = list(self.rng.get())
        if not days:
            messagebox.showinfo(PROGRAM, "Choose the first and last day.", parent=self)
            return
        want_rx = {n for n, v in self.rx_vars.items() if v.get()}
        if not want_rx:
            messagebox.showinfo(PROGRAM, "Tick at least one receiver.", parent=self)
            return
        lib = app.lib.snapshot()
        wanted = {n for n in lib.channel_names() if not lib.station_receiver(n) or lib.station_receiver(n) in want_rx}
        settings = dict(app.settings)
        known = {}
        for d in days:
            try:
                g = goes_known(app, d)
            except Exception:
                g = None
            if g is not None:
                known[d] = g
        minf = {"any": 0.0, "B1": 1e-7, "C1": 1e-6, "M1": 1e-5, "X1": 1e-4}[self.minc.get()]
        unmatched, dl = self.unmatched.get(), self.dl.get()
        self.rows, self.items, self.goes, self.per_station = [], {}, {}, {}
        self.tv.delete(*self.tv.get_children())
        self.prog.configure(maximum=len(days), value=0)
        self.running = True
        self._stopped = False
        self.gen = getattr(app, "lib_gen", 0)
        app.bg_jobs = getattr(app, "bg_jobs", {})
        app.bg_jobs[id(self)] = "GOES-matched SIDs on %d days" % len(days)
        q = queue.Queue()
        self.q = q

        def work():
            for i, d in enumerate(days):
                if not self.running:
                    break
                try:
                    g = known.get(d)
                    if g is None and dl:
                        try:
                            g = get_goes_day(d, settings)
                        except Exception:
                            g = None
                    out, frs = [], {}
                    for k, name in stations_on_day(lib, d, wanted):
                        if not self.running:
                            break
                        dd, geom = analyse_station(lib, d, k, settings, g)
                        out += goes_matched_rows(d, dd, geom, unmatched, minf)
                        frs[(dd.receiver_name, dd.station_base)] = list(dd.flare_response)
                    q.put(("day", i, d, g, out, frs, None))
                except Exception as e:
                    q.put(("day", i, d, None, [], {}, str(e)))
            q.put(("done",))
        if getattr(app, "THREADED", True):
            threading.Thread(target=work, daemon=True).start()
        else:
            work()
        self.poll()

    def stop(self):
        self._stopped = True
        self.running = False

    def destroy(self):
        self.running = False
        getattr(self.app, "bg_jobs", {}).pop(id(self), None)
        tk.Toplevel.destroy(self)

    def poll(self):
        try:
            while True:
                m = self.q.get_nowait()
                if m[0] == "done":
                    self.finish()
                    return
                _, i, d, g, out, frs, err = m
                self.prog.configure(value=i + 1)
                self.lbl.configure(text="%s: %s" % (d, err) if err else "%s – %d found so far" % (
                    d, len(self.rows) + len(out)))
                if g is not None:
                    self.goes[d] = g
                    if self.gen == getattr(self.app, "lib_gen", 0):
                        self.app.goes_cache.setdefault(d, g)
                for kst, v in frs.items():
                    self.per_station.setdefault(kst, []).extend(v)
                self.rows.extend(out)
                if self.view.get() == "each SID":
                    for r in out:
                        self.add_sid_row(r)
        except queue.Empty:
            pass
        try:
            self.after(200, self.poll)
        except tk.TclError:
            pass

    def finish(self):
        self.running = False
        getattr(self.app, "bg_jobs", {}).pop(id(self), None)
        if self.gen != getattr(self.app, "lib_gen", 0):
            self.lbl.configure(text="Dropped: the loaded files changed while it ran.")
            return
        self.lbl.configure(text=("Stopped – PARTIAL: " if self._stopped else "Finished: ") +
                           "%d SID%s listed" % (len(self.rows), "" if len(self.rows) == 1 else "s"))
        mark_shared_flares(self.rows)
        self.fill()
        self.chart()
        self.summary()

    # ------------------------------------------------------------ the table
    def add_sid_row(self, r):
        f = r["flare"]
        tx = r["tx"]
        vals = ("▶ show", r["date"].isoformat(), fmt_hm(r["start"]), fmt_hm(r["peak"]), r["receiver"],
                r["station"], "%s %.1f kHz" % (tx[0], tx[1]), f["cls"] if f else "none",
                fmt_hm(f["peak"]) if f else "", ("%+.0f" % r["lag"]) if f and np.isfinite(r["lag"]) else "",
                ("%+.4f %s" % (r["amp"], r["units"])) if r["units"] == "V" else "%+.3g" % r["amp"],
                "%.0f" % r["score"], "; ".join(r.get("others", [])), r["verdict"], r.get("data_warn", ""))
        tags = ("link",) + (("warn",) if r.get("artefact") or r.get("data_warn") else
                            ("multi",) if r.get("others") else ())
        iid = self.tv.insert("", "end", values=vals, tags=tags)
        self.items[iid] = [r]

    def fill(self):
        if self.view.get() == "each SID":
            self.make_tbl(self.cols_sid, [62, 85, 62, 62, 110, 90, 120, 80, 70, 65, 80, 50, 200, 230, 260])
            self.items = {}
            for r in sorted(self.rows, key=lambda r: r["start"]):
                self.add_sid_row(r)
        else:
            self.make_tbl(self.cols_fl, [62, 85, 80, 70, 70, 70, 700])
            self.items = {}
            by = mark_shared_flares(self.rows)
            for k in sorted(by, key=lambda k: by[k][0]["flare"]["peak"]):
                grp = sorted(by[k], key=lambda r: (r["receiver"], r["station"]))
                f = grp[0]["flare"]
                rx = sorted({r["receiver"] for r in grp})
                det = "; ".join("%s on %s (peak %s, %+.0f min)" % (r["station"], r["receiver"] or "-", fmt_hm(r["peak"]),
                                                                    r["lag"] if np.isfinite(r["lag"]) else 0)
                                for r in grp)
                iid = self.tv.insert("", "end", values=("▶ show", k[0].isoformat(), f["cls"], fmt_hm(f["peak"]),
                                                       len(rx), len(grp), det),
                                     tags=("link",) + (("multi",) if len(grp) > 1 else ()))
                self.items[iid] = grp

    def click(self, e):
        if self.tv.identify_region(e.x, e.y) != "cell" or self.tv.identify_column(e.x) != "#1":
            return
        iid = self.tv.identify_row(e.y)
        if iid:
            self.tv.selection_set(iid)
            self.open_rows(self.items.get(iid))

    def open_sel(self):
        sel = self.tv.selection()
        if sel:
            self.open_rows(self.items.get(sel[0]))

    def open_rows(self, rows):
        if not rows:
            return
        d = rows[0]["date"]
        # a click on '▶ show' followed by a double-click must not open the same trace twice (V2.0)
        key = id(rows[0])
        opened = self.__dict__.setdefault("_opened", {})
        w = opened.get(key)
        try:
            if w is not None and w.winfo_exists():
                w.lift()
                w.focus_force()
                return
        except Exception:
            pass
        opened[key] = EventTraceWindow(self.app, d, rows, self.goes.get(d) or goes_known(self.app, d))

    # ------------------------------------------------------------ chart and summary
    def chart(self):
        self.fig.clear()
        rows = [r for r in self.rows if r["flare"] is not None]
        if not self.rows:
            self.fig.text(0.5, 0.5, "No SIDs matching GOES flares on these days.", ha="center", va="center")
            self.canvas.draw()
            return
        ax = self.fig.add_subplot(1, 2, 1)
        ax2 = self.fig.add_subplot(1, 2, 2)
        rxs = sorted({r["receiver"] for r in self.rows})
        col = {x: RX_COLOURS[i % len(RX_COLOURS)] for i, x in enumerate(rxs)}
        self._pick_rows = {}
        for x in rxs:
            rr = [r for r in self.rows if r["receiver"] == x]
            xs = [_dt.datetime.combine(r["date"], _dt.time()) for r in rr]
            ys = [(r["peak"] - day_start(r["date"])) / 3600 for r in rr]
            ss = [18 + 14 * max(0, math.log10(r["flare"]["flux"] / 1e-7)) if r["flare"] is not None and
                  np.isfinite(r["flare"].get("flux", np.nan)) else 12 for r in rr]
            sc = ax.scatter(xs, ys, s=ss, color=col[x], edgecolors="k", linewidths=0.4, label=x or "receiver",
                            picker=5, zorder=3)
            self._pick_rows[sc] = rr
        ax.set_ylim(0, 24)
        ax.set_yticks(range(0, 25, 3))
        ax.set_ylabel("SID peak (UT, hours)", fontsize=8)
        ax.grid(True, color="#e3e3e3")
        ax.legend(fontsize=7, loc="upper right")
        ax.tick_params(labelsize=7)
        ax.set_title("Each SID (bigger = brighter flare) – click a dot to see its trace", fontsize=9)
        for lab in ax.get_xticklabels():
            lab.set_rotation(30)
        st = {}
        for r in rows:
            st[(r["receiver"], r["station"])] = st.get((r["receiver"], r["station"]), 0) + 1
        keys = sorted(st, key=lambda k: (k[0], -st[k]))
        ax2.barh(range(len(keys)), [st[k] for k in keys], color=[col[k[0]] for k in keys])
        ax2.set_yticks(range(len(keys)))
        ax2.set_yticklabels(["%s – %s" % (k[0], k[1]) if k[0] else k[1] for k in keys], fontsize=7)
        ax2.invert_yaxis()
        ax2.set_xlabel("SIDs matching a GOES flare", fontsize=8)
        ax2.tick_params(labelsize=7)
        ax2.set_title("By receiver and station", fontsize=9)
        self.fig.subplots_adjust(left=0.05, right=0.99, bottom=0.2, top=0.88, wspace=0.45)
        self.canvas.draw()

    def on_pick(self, e):
        rr = getattr(self, "_pick_rows", {}).get(e.artist)
        if rr and len(e.ind):
            self.open_rows([rr[int(e.ind[0])]])

    def summary(self):
        rows = [r for r in self.rows if r["flare"] is not None]
        by = mark_shared_flares(self.rows)
        multi = [k for k, v in by.items() if len({r["receiver"] for r in v}) > 1]
        parts = [("SIDs matching GOES flares%s\n" % (" (PARTIAL - stopped)" if self._stopped else ""), "h"),
                 "%d SID%s at the time of %d GOES flare%s; %d flare%s seen by more than one receiver.\n" % (
                     len(rows), "" if len(rows) == 1 else "s", len(by), "" if len(by) == 1 else "s", len(multi),
                     "" if len(multi) == 1 else "s")]
        for rx, stn, n, hit, byc in sorted(detection_rates(self.per_station)):
            if not n:
                continue
            cls = ", ".join("%s %d of %d" % (c, byc[c][1], byc[c][0]) for c in ("M/X", "C", "B or less") if c in byc)
            parts.append("%s – %s: found a SID at %d of the %d flares while its path was in daylight and it "
                         "was recording (%s).\n" % (rx or "receiver", stn, hit, n, cls))
        parts.append("\nA SID at the time of a flare is not proof that the flare caused it: with many flares a day "
                     "some coincide by chance (about 1 in 6 on the UKRAA calibration days). A flare seen by "
                     "several receivers or stations over different paths is much stronger evidence. Rows seen on "
                     "more than one station are shaded green; rows shaded red are next to a dropout or step, or on a day with "
                     "serious data warnings - look at their trace before counting them.\n")
        self.find.set(parts)

    def save(self):
        out = []
        for r in sorted(self.rows, key=lambda r: r["start"]):
            f = r["flare"]
            out.append((r["date"].isoformat(), fmt_hm(r["start"]), fmt_hm(r["peak"]), fmt_hm(r["end"]), r["receiver"],
                        r["station"], r["tx"][0], "%.2f" % r["tx"][1], "%.0f" % r["path_km"],
                        f["cls"] if f else "", fmt_hm(f["peak"]) if f else "",
                        ("%.0f" % r["lag"]) if f and np.isfinite(r["lag"]) else "", "%.5g" % r["amp"], r["units"],
                        "%.0f" % r["score"], "%.0f" % r["vlf_score"], "; ".join(r.get("others", [])), r["verdict"]))
        save_rows_csv(self, "Save", ["date", "SID_start_UT", "SID_peak_UT", "SID_end_UT", "receiver", "station",
                                     "transmitter", "kHz", "path_km", "GOES_class", "flare_peak_UT", "lag_min",
                                     "change", "units", "score", "VLF_only_score", "also_seen_on", "verdict"],
                      out, "VLF SIDs matching GOES flares %s.csv" % date_tag())


class EventTraceWindow(ChartWindow):
    """The trace of one or more stations around a SID matched to a GOES flare, with the SID marked."""

    def __init__(self, app, d, rows, goes=None):
        r0 = rows[0]
        f = r0["flare"]
        ChartWindow.__init__(self, app, "SID %s %s" % (d.isoformat(), fmt_hm(r0["peak"])), size="1250x880",
                             figsize=(12, 6.5))
        self.d, self.rows, self.g = d, rows, goes
        c = self.ctrl
        for lab, w in (("±1 h", 1), ("±3 h", 3), ("±6 h", 6), ("Whole day", 12)):
            ttk.Button(c, text=lab, command=lambda w=w: self.setx(w)).pack(side="left", padx=1)
        self.val = tk.StringVar(value="Signal")
        cb = ttk.Combobox(c, textvariable=self.val, values=["Signal", "Residual", "z-score"], width=9,
                          state="readonly")
        cb.pack(side="left", padx=8)
        cb.bind("<<ComboboxSelected>>", lambda e: self.draw())
        ttk.Button(c, text="Open in the main window", command=self.to_main).pack(side="left", padx=4)
        if f is not None:
            ttk.Button(c, text="Add every station with data at this time", command=self.add_all).pack(side="left")
        self.lbl = ttk.Label(c, text="")
        self.lbl.pack(side="left", padx=8)
        self.centre = (f["peak"] if f is not None else r0["peak"])
        self.half = 3
        self.dds = []
        self.after(50, self.load)

    def load(self, extra=False):
        app = self.app
        self.configure(cursor="watch")
        self.update_idletasks()
        try:
            have = {x[0]["channel"] for x in self.dds}
            for r in self.rows:
                if r["channel"] in have:
                    continue
                k = _station_index(app.lib, r)
                if k is None:
                    self.lbl.configure(text="%s on %s is no longer loaded" % (r["station"], r["receiver"]))
                    continue
                dd, geom = analyse_station(app.lib, self.d, k, app.settings, self.g)
                ev = None
                if r.get("start") is not None:
                    near = [e for e in dd.events if abs(e.start - r["start"]) <= 600]
                    ev = min(near, key=lambda e: abs(e.start - r["start"])) if near else None
                self.dds.append((r, dd, geom, ev))
                have.add(r["channel"])
        except Exception as e:
            self.error(e) if hasattr(self, "error") else self.lbl.configure(text=str(e))
        finally:
            self.configure(cursor="")
        self.draw()

    def add_all(self):
        """Every other station (any receiver) with data on this day, around the same flare."""
        app = self.app
        have = {x[0]["channel"] for x in self.dds}
        for k, n in stations_on_day(app.lib, self.d):
            if n in have:
                continue
            self.rows.append({"date": self.d, "channel": n, "station": app.lib.station_base(n),
                              "receiver": app.lib.station_receiver(n), "flare": self.rows[0]["flare"],
                              "start": None, "peak": self.centre, "end": None, "added": True})
        self.load()

    def setx(self, w):
        self.half = w
        self.draw()

    def draw(self):
        app = self.app
        self.fig.clear()
        if not self.dds:
            self.fig.text(0.5, 0.5, "Reading …", ha="center")
            self.canvas.draw()
            return
        t0 = day_start(self.d)
        f = self.rows[0]["flare"]
        g = self.g
        has_g = g is not None and (len(getattr(g, "t", [])) > 0 or len(getattr(g, "flares", [])) > 0)
        n = len(self.dds)
        gs = self.fig.add_gridspec(n + (1 if has_g else 0), 1, height_ratios=[2.2] * n + ([1.4] if has_g else []),
                                   hspace=0.1, left=0.07, right=0.985, top=0.93, bottom=0.07)
        axs = []
        step = float(app.settings.get("bin_s", 60))
        a = max(0, (self.centre - t0) / 3600 - self.half) if self.half < 12 else 0
        b = min(24, a + 2 * self.half) if self.half < 12 else 24
        for i, (r, dd, geom, ev) in enumerate(self.dds):
            ax = self.fig.add_subplot(gs[i], sharex=axs[0] if axs else None)
            axs.append(ax)
            h = (dd.tb - t0) / 3600
            ax.fill_between(h, 0, 1, where=dd.daylight >= 0.999, transform=ax.get_xaxis_transform(),
                            color=COL["day"], lw=0, zorder=0)
            mode = self.val.get()
            y = dd.vb if mode == "Signal" else dd.resid if mode == "Residual" else dd.z
            if y is None:
                y = dd.vb
            ys = smooth_display(y, step, app.settings)
            ax.plot(h, ys, color=COL["sig"] if mode == "Signal" else COL["res"], lw=1.1)
            if mode == "Signal" and dd.qdc is not None:
                ax.plot(h, dd.qdc, color=COL["qdc"], lw=1.0, ls="--", label="quiet-day curve")
            if mode != "Signal":
                ax.axhline(0, color="#777", lw=0.6)
            for a0, b0 in list(getattr(dd, "dropouts", [])) + list(dd.tx_off):
                ax.axvspan((a0 - t0) / 3600, (b0 - t0) / 3600, color="#7f8c8d", alpha=0.3, hatch="xx", lw=0, zorder=1)
            for ts in getattr(dd, "steps", []):
                ax.axvline((ts - t0) / 3600, color="#7f8c8d", lw=0.8, ls=(0, (2, 2)))
            if any(w[0] == "high" for w in getattr(dd, "warnings", [])):
                ax.text(0.5, 0.97, "\u26a0 data warning: %s" % [w for w in dd.warnings if w[0] == "high"][0][1],
                        transform=ax.transAxes, ha="center", va="top", fontsize=8, color="#8e1b0e",
                        fontweight="bold", bbox=dict(facecolor="#fdecea", edgecolor="#c0392b"), zorder=8)
            # the SID: shaded from start to end, a thick line at its peak and a label
            if ev is not None:
                xs, xe, xp = (ev.start - t0) / 3600, (ev.end - t0) / 3600, (ev.peak - t0) / 3600
                bad = bool(getattr(ev, "artefact", ""))
                ax.axvspan(xs, xe, color="#e67e22" if bad else "#27ae60", alpha=0.28, lw=0, zorder=1)
                ax.axvline(xp, color="#a04000" if bad else "#1e8449", lw=2.2, zorder=4)
                ax.annotate(("DOUBTFUL (equipment)  " if bad else "SID  ") + "%s–%s UT, peak %s\n%s, score %.0f" % (
                    fmt_hm(ev.start), fmt_hm(ev.end), fmt_hm(ev.peak),
                    ("change %+.4f V" % ev.amp) if dd.units == "V" else "change %+.3g" % ev.amp, ev.score),
                    xy=(xp, 0.97), xycoords=ax.get_xaxis_transform(), xytext=(8, -4), textcoords="offset points",
                    fontsize=8, va="top", color="#145a32", fontweight="bold",
                    bbox=dict(facecolor="white", edgecolor="#27ae60", alpha=0.9))
            elif r.get("added"):
                ax.text(0.99, 0.95, "no SID candidate found here", transform=ax.transAxes, ha="right", va="top",
                        fontsize=8, color="#777")
            if f is not None:
                fb = (f["begin"] - t0) / 3600 if np.isfinite(f.get("begin", np.nan)) else (f["peak"] - t0) / 3600 - 0.1
                fe = (f["end"] - t0) / 3600 if np.isfinite(f.get("end", np.nan)) else (f["peak"] - t0) / 3600 + 0.1
                ax.axvspan(fb, fe, color=COL["xray"], alpha=0.08, lw=0, zorder=0.5)
                ax.axvline((f["peak"] - t0) / 3600, color=COL["xray"], lw=1.4, ls="--", zorder=4)
            tx = geom.tx
            ax.text(0.004, 0.95, "%s%s – %s %.2f kHz, %.0f km path" % (
                (r["receiver"] + " – ") if r["receiver"] else "", r["station"], tx[0], tx[1], geom.length_km),
                transform=ax.transAxes, fontsize=8.5, va="top", fontweight="bold",
                bbox=dict(facecolor="white", alpha=0.8, lw=0))
            ax.set_ylabel({"Signal": "Signal (%s)" % dd.units, "Residual": "Residual", "z-score": "z"}[mode],
                          fontsize=8)
            ax.grid(True, color="#e3e3e3")
            ax.tick_params(labelsize=7, labelbottom=False)
            hh = (h >= a) & (h <= b) & np.isfinite(ys)
            if hh.any():
                lo, hi = np.percentile(ys[hh], [0.5, 99.5])
                pad = 0.12 * (hi - lo + 1e-9)
                ax.set_ylim(lo - pad, hi + 3 * pad)
        if has_g:
            axg = self.fig.add_subplot(gs[n], sharex=axs[0])
            if len(g.t):
                with np.errstate(divide="ignore", invalid="ignore"):
                    axg.semilogy((g.t - t0) / 3600, np.where(g.long > 0, g.long, np.nan), color=COL["xray"], lw=1.0)
            else:                                   # flare list only: each flare as a marker at its peak flux
                for fl in g.flares:
                    fx = fl["flux"] if np.isfinite(fl.get("flux", np.nan)) else 1e-6
                    axg.semilogy([(fl["peak"] - t0) / 3600] * 2, [1e-9, fx], color=COL["xray"], lw=1.0, alpha=0.6)
                    axg.plot([(fl["peak"] - t0) / 3600], [fx], marker="v", color=COL["xray"], ms=5)
                axg.text(0.995, 0.06, "flare list only (no X-ray curve for this day)", transform=axg.transAxes,
                         ha="right", fontsize=7, color="#666")
            axg.set_yscale("log")
            axg.set_ylim(1e-9, 1e-3)
            for lev, lab in ((1e-7, "B"), (1e-6, "C"), (1e-5, "M"), (1e-4, "X")):
                axg.axhline(lev, color="#ccc", lw=0.6)
                axg.text(1.002, lev * 2.2, lab, transform=axg.get_yaxis_transform(), fontsize=7, color="#888")
            if f is not None:
                fx = f["flux"] if np.isfinite(f.get("flux", np.nan)) else 1e-6
                axg.axvline((f["peak"] - t0) / 3600, color=COL["xray"], lw=1.4, ls="--")
                axg.annotate("%s flare, peak %s UT" % (f["cls"], fmt_hm(f["peak"])), xy=((f["peak"] - t0) / 3600, fx),
                             xytext=(8, 6), textcoords="offset points", fontsize=8, color=COL["xray"],
                             fontweight="bold")
            axg.set_ylabel("GOES X-rays\n(W/m²)", fontsize=8)
            axg.grid(True, color="#e3e3e3")
            axg.tick_params(labelsize=7)
            last = axg
        else:
            last = axs[-1]
            last.tick_params(labelbottom=True)
        last.xaxis.set_major_formatter(FuncFormatter(hm_formatter))
        last.set_xlim(a, b)
        last.set_xlabel("Time (UT)", fontsize=8)
        ttl = "%s – " % self.d.strftime("%d %B %Y")
        ttl += ("SID matched to a GOES %s flare (peak %s UT, red dashed line); green: the SID found" % (
            f["cls"], fmt_hm(f["peak"])) if f is not None else "SID candidate (no GOES flare); green: the SID found")
        self.fig.suptitle(ttl, fontsize=10)
        self.canvas.draw()
        parts = [("%s\n" % ttl, "h")]
        seen_on = ["%s on %s" % (r["station"], r["receiver"]) if r["receiver"] else r["station"]
                   for r, dd, geom, ev in self.dds if ev is not None]
        for r, dd, geom, ev in self.dds:
            parts.append(("%s \u2013 %s (%s %.2f kHz)\n" % (r["receiver"] or "receiver", r["station"], geom.tx[0],
                                                            geom.tx[1]), "b"))
            if ev is None:
                parts.append("No SID candidate at this time.\n")
            else:
                parts.append("%s\u2013%s UT, peak %s; %s; score %.0f (VLF only %.0f). %s\n" % (
                    fmt_hm(ev.start), fmt_hm(ev.end), fmt_hm(ev.peak), ev.verdict, ev.score,
                    getattr(ev, "vlf_score", ev.base_score), ev.goes_text))
                me = "%s on %s" % (r["station"], r["receiver"]) if r["receiver"] else r["station"]
                parts.append(("Interpretation: ", "b"))
                parts.append(interpret_event(dd, ev, geom, [x for x in seen_on if x != me]) + "\n")
            for sev, ti, tx_ in getattr(dd, "warnings", []):
                if sev in ("high", "medium"):
                    parts.append(("%s \u2013 %s. " % (SEV_WORD.get(sev, sev), ti), "b"))
                    parts.append(tx_ + "\n")
            note = get_note(r["receiver"], self.d)
            if note:
                parts.append(("Logbook: ", "b"))
                parts.append(note + "\n")
            parts.append("\n")
        self.find.set(parts)
        if not getattr(self, "_popped", False) and getattr(self.app, "warn_popup", None) is not None and \
                self.app.warn_popup.get():
            hi = [(r, dd) for r, dd, geom, ev in self.dds if any(w[0] == "high" for w in getattr(dd, "warnings", []))]
            if hi:
                self._popped = True
                r, dd = hi[0]
                self.after(200, lambda: DataWarningWindow(self.app, "%s \u2013 %s %s" % (
                    self.d.strftime("%d %B %Y"), r["receiver"], r["station"]), dd.warnings))

    def to_main(self):
        r, dd, geom, ev = self.dds[0] if self.dds else (self.rows[0], None, None, None)
        self.app.show_station_event(self.d, r["channel"], ev.start if ev is not None else self.centre)


# ===========================================================================
# V1.9: interpretation of traces, data-warning pop-up, feedback form, diagnostics
# ===========================================================================
SEV_WORD = {"high": "SERIOUS", "medium": "Note", "low": "Minor"}


def interp_parts(paras, warnings=()):
    """(heading, text) paragraphs from interpret_day as ScrolledText parts."""
    out = []
    for h, t in paras:
        if not t:
            continue
        if h == "Cautions" and warnings:
            out.append(("Cautions\n", "h"))
            for sev, ti, tx in warnings:
                out.append(("%s – %s. " % (SEV_WORD.get(sev, sev), ti), "b"))
                out.append(tx + "\n")
            out.append("\n")
            continue
        out.append((h + "\n", "h"))
        out.append(t.strip() + "\n\n")
    return out


class DataWarningWindow(tk.Toplevel):
    """Pops up by itself when a day shown has serious data problems (dropouts, steps, dead receiver),
    so a 'SID' made by the equipment is not mistaken for a solar one."""

    def __init__(self, app, what, warnings):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Data warning – %s – %s" % (what, PROGRAM))
        self.geometry("760x440")
        try:
            self.attributes("-topmost", True)
            self.after(1500, lambda: self.attributes("-topmost", False))
        except tk.TclError:
            pass
        ttk.Label(self, text="⚠  Check this trace before trusting its SIDs: %s" % what,
                  font=("Segoe UI", 11, "bold"), foreground="#8e1b0e", padding=8).pack(anchor="w")
        st = ScrolledText(self, 14)
        st.pack(fill="both", expand=True, padx=8)
        parts = []
        for sev, ti, tx in warnings:
            parts.append(("%s – %s\n" % (SEV_WORD.get(sev, sev), ti), "h" if sev == "high" else "b"))
            parts.append(tx + "\n\n")
        parts.append(("The grey cross-hatched bands on the chart are the dropouts (left out of the analysis); grey "
                      "dashed lines are sudden steps. The Interpretation tab under the chart explains the whole day.",
                      "grey"))
        st.set(parts)
        bf = ttk.Frame(self, padding=6)
        bf.pack(fill="x")
        ttk.Button(bf, text="OK", command=self.destroy).pack(side="right")
        ttk.Button(bf, text="Don't pop up warnings again", command=self.never).pack(side="right", padx=6)
        ttk.Label(bf, text="(switch back on: Tools > Pop up data warnings)", foreground="#666").pack(side="left")

    def never(self):
        try:
            self.app.warn_popup.set(False)
        except Exception:
            pass
        self.app.set_setting("warn_popup", False)
        self.destroy()


class FeedbackDialog(tk.Toplevel):
    """Send feedback - the same form as 1420MHz Drift Scan Studio: type, three 0-10 ratings that start as
    'Not rated', the feedback, optional name and email, optional session log; Preview shows exactly what is
    sent. Sent by the user's own email program, copied, saved, or (once set up) sent directly."""

    def __init__(self, app, kind="problem", with_log=False):
        tk.Toplevel.__init__(self, app.root)
        self.app = app
        self.title("Send feedback – %s %s" % (PROGRAM, VERSION))
        self.geometry("760x760")
        top = ttk.Frame(self, padding=8)
        top.pack(fill="both", expand=True)
        ttk.Label(top, text="Tell the author what works, what does not, and what you would like. Nothing is sent "
                  "until you press a Send button.", wraplength=720, foreground="#1F3A5F").pack(anchor="w")
        tf = ttk.LabelFrame(top, text="What is it about?", padding=6)
        tf.pack(fill="x", pady=4)
        self.kind = tk.StringVar(value=kind)
        for k, lab in FEEDBACK_TYPES:
            ttk.Radiobutton(tf, text=lab, variable=self.kind, value=k).pack(side="left", padx=4)
        rf = ttk.LabelFrame(top, text="Ratings (optional: move a slider to rate; Clear puts it back to Not rated)",
                            padding=6)
        rf.pack(fill="x", pady=4)
        self.rate = {}
        for i, (k, title, lo, hi) in enumerate(FEEDBACK_SLIDERS):
            ttk.Label(rf, text=title, width=12).grid(row=i, column=0, sticky="w")
            ttk.Label(rf, text=lo, foreground="#666").grid(row=i, column=1, sticky="e")
            v = tk.IntVar(value=5)
            lab = ttk.Label(rf, text="Not rated", foreground="#888", width=10)
            sc = tk.Scale(rf, from_=0, to=10, orient="horizontal", variable=v, showvalue=False, length=260,
                          command=lambda _x, k=k: self.moved(k))
            sc.grid(row=i, column=2, padx=4)
            ttk.Label(rf, text=hi, foreground="#666").grid(row=i, column=3, sticky="w")
            lab.grid(row=i, column=4, padx=6)
            ttk.Button(rf, text="Clear", width=6, command=lambda k=k: self.clear(k)).grid(row=i, column=5)
            self.rate[k] = {"var": v, "lab": lab, "set": False}
        ttk.Label(top, text="Your feedback:").pack(anchor="w", pady=(6, 0))
        self.text = tk.Text(top, height=9, wrap="word", font=("Segoe UI", 10))
        self.text.pack(fill="both", expand=True)
        nf = ttk.Frame(top)
        nf.pack(fill="x", pady=4)
        self.name, self.email = tk.StringVar(), tk.StringVar()
        ttk.Label(nf, text="Name (optional)").pack(side="left")
        ttk.Entry(nf, textvariable=self.name, width=22).pack(side="left", padx=4)
        ttk.Label(nf, text="Email for a reply (optional)").pack(side="left", padx=(10, 0))
        ttk.Entry(nf, textvariable=self.email, width=28).pack(side="left", padx=4)
        self.with_log = tk.BooleanVar(value=with_log)
        ttk.Checkbutton(top, text="Include the session log (what the program did; your home folder is shown as ~)",
                        variable=self.with_log).pack(anchor="w")
        self.to, src = feedback_address()
        self.url = feedback_send_url()
        ttk.Label(top, text=("Feedback goes to %s%s." % (self.to, "" if src == "built in" else " (address from %s)" %
                                                           (os.path.basename(src) or src)))
                  if self.to else "No feedback address is set up on this computer yet, so Send by email is off: "
                  "use Copy or Save as file and send it to the author through astronomy.me.uk. (To set it up, put "
                  "the address on one line of a file feedback_address.txt beside the program or in the folder of "
                  "the download.)", wraplength=720, foreground="#555").pack(anchor="w", pady=4)
        bf = ttk.Frame(self, padding=8)
        bf.pack(fill="x")
        ttk.Button(bf, text="Preview…", command=self.preview).pack(side="left")
        b = ttk.Button(bf, text="Send by email", command=self.send_email)
        b.pack(side="left", padx=4)
        if not self.to:
            b.state(["disabled"])
        if self.url:
            ttk.Button(bf, text="Send directly", command=self.send_direct).pack(side="left", padx=4)
        ttk.Button(bf, text="Copy to clipboard", command=self.copy).pack(side="left", padx=4)
        ttk.Button(bf, text="Save as file…", command=self.save).pack(side="left", padx=4)
        ttk.Button(bf, text="Close", command=self.destroy).pack(side="right")
        self.msg = ttk.Label(self, text="", foreground="#1e8449", padding=(8, 0, 8, 6))
        self.msg.pack(anchor="w")

    def moved(self, k):
        r = self.rate[k]
        r["set"] = True
        r["lab"].configure(text="%d / 10" % r["var"].get(), foreground="#000")

    def clear(self, k):
        r = self.rate[k]
        r["set"] = False
        r["var"].set(5)
        r["lab"].configure(text="Not rated", foreground="#888")

    def data(self):
        tab = ""
        try:
            tab = self.app.nb.tab(self.app.nb.select(), "text")
        except Exception:
            pass
        extra = [("Day shown", str(getattr(self.app, "cur", "") or "-")),
                 ("Receivers loaded", ", ".join(r["name"] for r in self.app.lib.receivers()) or "none")]
        if tab:
            extra.append(("Tab open", tab))
        return {"type": self.kind.get(), "ratings": {k: (r["var"].get() if r["set"] else None)
                                                     for k, r in self.rate.items()},
                "text": self.text.get("1.0", "end"), "name": self.name.get(), "email": self.email.get(),
                "details": feedback_details(extra=extra), "log": session_log_tail() if self.with_log.get() else "",
                "form": "VLF-Analyser-feedback-1"}

    def preview(self):
        TextWindow(self.app, "Feedback that will be sent", "## Exactly what will be sent\n" +
                   feedback_report(self.data()))

    def _clip(self, txt):
        try:
            self.clipboard_clear()
            self.clipboard_append(txt)
            return True
        except Exception:
            return False

    def send_email(self):
        d = self.data()
        full = feedback_report(d)
        url, cut = feedback_mailto(self.to, d, full)
        self._clip(full)
        import webbrowser
        try:
            webbrowser.open(url)
        except Exception as e:
            messagebox.showerror(PROGRAM, "The email program could not be opened (%s). The feedback is on the "
                                 "clipboard: paste it into an email to %s." % (e, self.to), parent=self)
            return
        session_log("feedback: email program opened (%s)" % d["type"])
        self.msg.configure(text="Your email program should open with the feedback filled in - press Send there. "
                           "The full text is also on the clipboard%s." % (" (the email was too long and has been "
                                                                          "shortened: paste the rest)" if cut else ""))

    def send_direct(self):
        d = self.data()
        ok, m = feedback_post(self.url, {"form": d["form"], "subject": feedback_subject(d),
                                         "text": feedback_report(d), "reply_to": d["email"]})
        session_log("feedback sent directly: %s" % m)
        if ok:
            self.msg.configure(text="Sent - thank you.")
        else:
            messagebox.showerror(PROGRAM, "Not sent: %s. Try Send by email, Copy or Save as file." % m, parent=self)

    def copy(self):
        if self._clip(feedback_report(self.data())):
            self.msg.configure(text="Copied - paste it into an email or a message to the author.")

    def save(self):
        p = filedialog.asksaveasfilename(parent=self, defaultextension=".txt",
                                         initialfile="VLF_Analyser_feedback_%s.txt" % date_tag(),
                                         filetypes=[("Text", "*.txt"), ("All files", "*.*")])
        if p:
            with open(p, "w", encoding="utf-8") as f:
                f.write(feedback_report(self.data()))
            self.msg.configure(text="Saved: %s" % p)


class DiagnosticsWindow(TextWindow):
    """Everything about this computer and this run that helps to find a problem (as in Drift Scan Studio)."""

    def __init__(self, app):
        import platform
        L = ["## Program", "%s %s %s (%s)" % (PROGRAM, VERSION, STATUS, VERSION_DATE),
             "Edition: %s" % ("GNU Radio Companion" if os.environ.get("VLF_ANALYSER_HOME") else "Standalone"),
             "Program folder (settings, GOES downloads, logbook, logs): %s" % app_folder(),
             "", "## Computer", "Operating system: %s" % platform.platform(), "Python: %s (%s)" % (
                 platform.python_version(), sys.executable)]
        ram = total_ram_bytes()
        L.append("Memory: %s; files held in memory: %.0f MB of %.0f MB allowed" % (
            ("%.1f GB" % (ram / 2 ** 30)) if ram else "unknown", app.lib.memory_used()[0] / 2 ** 20,
            app.lib.memory_used()[1] / 2 ** 20))
        L += ["", "## Packages (tested versions)"]
        for k, v, sp, st in package_report():
            L.append("%s %s (tested %s)%s" % (k, v or "not installed", sp, {"outside": " - OUTSIDE the tested range",
                                                                           "missing": " - MISSING"}.get(st, "")))
        try:
            from gnuradio import gr
            L.append("GNU Radio %s" % gr.version())
        except Exception:
            L.append("GNU Radio: not found (fine for the Standalone edition)")
        L += ["", "## Receivers loaded"]
        for r in app.lib.receivers() or []:
            L.append("%s (%s): %d files, %s to %s, %d stations; folder %s" % (
                r["name"], r["kind"], r["files"], r["first"], r["last"], len(r["stations"]), r["folder"]))
        if not app.lib.files:
            L.append("none")
        gc_ = os.path.join(app_folder(), "goes_cache")
        try:
            n = len(os.listdir(gc_))
            sz = sum(os.path.getsize(os.path.join(gc_, f)) for f in os.listdir(gc_))
            L += ["", "## GOES downloads", "%d files, %.1f MB in %s" % (n, sz / 2 ** 20, gc_)]
        except OSError:
            pass
        a, src = feedback_address()
        L += ["", "## Feedback", ("Feedback address set (from %s)" % os.path.basename(src)) if a else
              "No feedback address set up (Send by email is off)",
              "Send directly: %s" % ("set up" if feedback_send_url() else "not set up yet"),
              "Last run ended normally: %s" % ("NO - " + SESSION["prev_abnormal"] if SESSION.get("prev_abnormal")
                                               else "yes")]
        L += ["", "## Session log (last 40 lines)", session_log_tail(40) or "(empty)"]
        TextWindow.__init__(self, app, "Diagnostics – %s" % PROGRAM, "\n".join(L))



def film_maker(window):
    """Adds the button 'Make a film...' (LRO Film Maker, V2.4). The two sources - the engine and the words and measurements of
    this program's films - are at the end of this file; in the small-blocks edition they are two Python Module blocks of
    the flowgraph, which the launcher saves beside this file. A fault here never stops the program."""
    try:
        import types
        mods = []
        for name in ("lro_film", "film_pack"):
            src = globals().get("_%s_SOURCE" % name.upper())
            if src is None:
                with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "vlf_analyser_%s.py" % name),
                          encoding="utf-8") as f:
                    src = f.read()
            m = types.ModuleType(name)
            m.__dict__["_SOURCE"] = src
            exec(compile(src, name + ".py", "exec"), m.__dict__)
            mods.append(m)
        window._film_modules = mods
        mods[0].attach(window, mods[1])
    except Exception as e:
        print("LRO Film Maker could not start: %s" % e)


def main():
    args = [a for a in sys.argv[1:] if a != "--main"]
    if "--selftest" in args:
        r = self_test()
        print(self_test_text(r))
        return 0 if all(x[1] for x in r) else 1
    if "--make-offline" in args:
        root = tk.Tk()
        root.withdraw()
        d = OfflineDialog(root=root)
        d.protocol("WM_DELETE_WINDOW", root.destroy)
        root.mainloop()
        return
    if "--manual" in args:
        root = tk.Tk()
        root.withdraw()
        open_manual("pdf", root)
        root.after(3000, root.destroy)
        root.mainloop()
        return
    root = tk.Tk()
    try:
        root.film_app = App(root, args)
        film_maker(root)
    except Exception:
        traceback.print_exc()
        raise
    root.mainloop()


# ---------------------------------------------------------------------------
# LRO Film Maker and the film pack of this program (V2.4), readable below; film_maker(window) starts them
# ---------------------------------------------------------------------------
_LRO_FILM_SOURCE = r'''# -*- coding: utf-8 -*-
# LRO Film Maker - Copyright (C) 2026 Andrew Thornett, Lichfield Radio Observatory (astronomy.me.uk).
# Licence: GNU GPL-3.0-or-later or GNU AGPL-3.0-or-later, whichever the program that contains this file uses.
"""LRO Film Maker V1.1 (251226): makes narrated films inside a program: (1) a tour of the program, (2) the results of the
data that is loaded, (3) both together. The user chooses the length. Two synthesised voices, one female and one male.

A program supplies a "film pack" (the words, pictures and measurements); this file does the rest: the window, the
fitting of the words to the chosen length, the voices, the captions, the moving pictures (2D, 3D, and 3D with time or
colour as the fourth quantity) and the film file. The film is made in a second process: the program stays usable.
Needs numpy and Pillow. The voices are those of Windows (offline); espeak-ng or macOS 'say' elsewhere; without any
voice the film has captions only. ffmpeg writes the .mp4; without it Windows' own encoder is used.

Permanent BETA, amateur-produced: no guarantees, no liability, use at your own risk. Problems: contact@astronomy.me.uk"""
import json, math, os, pickle, re, shutil, struct, subprocess, sys, tempfile, threading, time, traceback, wave
import numpy as np

VERSION, DATE = 'V1.1', '251226'
LENGTHS = (2, 5, 10, 15)                                   # minutes offered in the window
KINDS = (('tour', 'Tour of the program'), ('results', 'Results from the data that is loaded'), ('both', 'Both: the tour, then the results'))
W0, H0, FPS = 1920, 1080, 25
BOX = (40, 116, 1880, 912)                                 # the picture area, in units of a 1920 x 1080 picture
BW, BH = BOX[2] - BOX[0], BOX[3] - BOX[1]
BG, PANEL, INK, ACC, DIM, GRID = (8, 22, 51), (16, 38, 82), (232, 236, 246), (255, 207, 90), (150, 170, 205), (39, 64, 111)
COL = [(127, 208, 255), (255, 207, 90), (123, 224, 160), (255, 138, 92), (192, 139, 255), (255, 127, 174)]
WHO = {'f': (255, 150, 185), 'm': (120, 190, 255)}
BADGES = {'REAL': ('REAL DATA', (46, 160, 90)), 'DATA': ('LOADED DATA', (46, 160, 90)), 'SIM': ('SIMULATED DATA', (150, 90, 200)),
          'ILL': ('ILLUSTRATION', (226, 120, 40)), 'PROG': ('THE PROGRAM', (60, 120, 200))}


class NoData(Exception):
    """raised by a pack's results function when there is nothing loaded to talk about; the text tells the user what to do"""


# ============================================================================================ what a pack is made of
def scene(title, badge, show, say, rank=1):
    """One scene. badge: ('REAL'|'DATA'|'SIM'|'ILL'|'PROG', small text). show: the picture at its start. say: a list of
    (depth, words[, picture]): depth 1 is in every film, 2 from about 5 minutes, 3 only in long films; a picture given
    with a line appears when that line is spoken. Words that start with '+' need the line before them.
    rank: scenes with a higher rank are left out first when the film is short."""
    return dict(title=title, badge=badge, show=show, say=[tuple(x) for x in say], rank=rank)


def _a(x): return None if x is None else np.asarray(x, dtype=float)
def Shot(img, focus=None, caption='', mark=None):
    """a picture (RGB array, PIL image or file name). focus: (x0, y0, x1, y1) as fractions, the part the camera moves to.
    mark: (x0, y0, x1, y1) as fractions, a frame drawn round something."""
    return dict(kind='shot', img=_rgb(img), focus=focus, caption=caption, mark=mark)
def Live(tab=None, widget=None, focus=None, caption='', mark=None, do=None):
    """a picture of the program's own window, taken when the film is made. tab: name of a tab ('Main/Sub' for tabs in tabs),
    widget: a function(window) that returns the widget to show, do: a function(window) called before the picture is taken
    (it may return a function that puts everything back)."""
    return dict(kind='live', tab=tab, widget=widget, focus=focus, caption=caption, mark=mark, do=do)
def Line(x, ys, xlabel='', ylabel='', caption='', marks=(), logx=False, logy=False, dots=False, xfmt=None, fill=False, band=None, yrange=None, vlines=()):
    """curves that draw themselves. ys: one curve, or a list of (values, name). marks: [(x, y, 'text')]. band: (low, high) curves.
    xfmt: None, 'date', 'time' or 'datetime' (x = seconds since 1970, UTC). vlines: [(x, 'text')]"""
    if not (isinstance(ys, (list, tuple)) and len(ys) and isinstance(ys[0], tuple)): ys = [(ys, '')]
    return dict(kind='line', x=_a(x), ys=[(_a(y), n) for y, n in ys], xlabel=xlabel, ylabel=ylabel, caption=caption, marks=[tuple(m) for m in marks], logx=logx,
                logy=logy, dots=dots, xfmt=xfmt, fill=fill, band=None if band is None else (_a(band[0]), _a(band[1])), yrange=yrange, vlines=[tuple(v) for v in vlines])
def Heat(Z, xr=(0, 1), yr=(0, 1), xlabel='', ylabel='', zlabel='', caption='', cmap='turbo', lim=None, xfmt=None, yfmt=None, down=True):
    """a map: Z[row, column], columns along x, rows along y. down: row 0 (yr[0]) is at the top, as in a waterfall"""
    return dict(kind='heat', Z=_shrink(Z, 1400, 700), xr=tuple(xr), yr=tuple(yr), xlabel=xlabel, ylabel=ylabel, zlabel=zlabel, caption=caption, cmap=cmap, lim=lim, xfmt=xfmt, yfmt=yfmt, down=down)
def Surface(Z, xr=(0, 1), yr=(0, 1), xlabel='', ylabel='', zlabel='', C=None, clabel='', caption='', cmap='turbo', lim=None, zlim=None, spin=(-60, 10), el=32, xfmt=None, yfmt=None, how='mean'):
    """a turning 3D landscape: height Z, colour C (the fourth quantity; default the height). how: 'mean' or 'max' when Z is made smaller"""
    return dict(kind='surface', Z=_shrink(Z, 66, 46, how), C=None if C is None else _shrink(C, 66, 46, how), xr=tuple(xr), yr=tuple(yr), xlabel=xlabel, ylabel=ylabel, zlabel=zlabel,
                clabel=clabel, caption=caption, cmap=cmap, lim=lim, zlim=zlim, spin=spin, el=el, xfmt=xfmt, yfmt=yfmt)
def Cloud(x, y, z, c=None, t=None, tlabels=None, xlabel='', ylabel='', zlabel='', clabel='', caption='', cmap='turbo', lim=None, size=5, spin=(-60, 60), el=24, joined=False, equal=False, star=None, xfmt=None, yfmt=None, nmax=3500):
    """turning 3D points; colour c is the fourth quantity. t: the points appear in this order (time), tlabels: [(value of t, 'text')]
    shown as a clock. joined: draw them as a line. equal: same scale on the three axes. star: [(x, y, z, 'name')] fixed labels."""
    x, y, z = _a(x), _a(y), _a(z); k = np.isfinite(x) & np.isfinite(y) & np.isfinite(z); ix = np.flatnonzero(k)
    if len(ix) > nmax: ix = ix[np.linspace(0, len(ix) - 1, nmax).astype(int)] if joined or t is not None else np.sort(np.random.default_rng(1).choice(ix, nmax, replace=False))
    g = lambda q: None if q is None else _a(q)[ix]
    return dict(kind='cloud', x=x[ix], y=y[ix], z=z[ix], c=g(c), t=g(t), tlabels=tlabels, xlabel=xlabel, ylabel=ylabel, zlabel=zlabel, clabel=clabel, caption=caption, cmap=cmap, lim=lim, size=size,
                spin=spin, el=el, joined=joined, equal=equal, star=star, xfmt=xfmt, yfmt=yfmt)
def Bars(names, values, err=None, ylabel='', caption='', series=None, fmt='{:.3g}', hline=None):
    """bars that grow. values: one list, or a list of lists with series=[names]. hline: (value, 'text')"""
    v = np.atleast_2d(np.asarray(values, float)); return dict(kind='bars', names=[str(n) for n in names], v=v, err=None if err is None else np.atleast_2d(np.asarray(err, float)), ylabel=ylabel, caption=caption, series=series, fmt=fmt, hline=hline)
def Facts(items, caption=''):
    """big numbers: [('1,420 MHz', 'where hydrogen radiates')], 1 to 6 of them"""
    return dict(kind='facts', items=[(str(a), str(b)) for a, b in items], caption=caption)
def Cards(items, caption=''):
    """panels: [('Heading', ['line', 'line'])], 1 to 4 of them"""
    return dict(kind='cards', items=[(str(a), [str(q) for q in b]) for a, b in items], caption=caption)
def Art(name, caption='', **data):
    """a moving drawing from the pack: the function art_<name>(L, c, u, t, d) draws on canvas c; u runs 0..1, t in seconds, d = data"""
    return dict(kind='art', name=name, caption=caption, data=data)


def _rgb(img):
    from PIL import Image
    if isinstance(img, str): img = Image.open(img)
    if hasattr(img, 'convert'): img = np.asarray(img.convert('RGB'))
    a = np.asarray(img)
    if a.dtype != np.uint8: a = (np.clip(a, 0, 1)*255).astype(np.uint8) if a.dtype.kind == 'f' else a.astype(np.uint8)
    if a.ndim == 2: a = np.repeat(a[:, :, None], 3, 2)
    return a[:, :, :3].copy()
def _shrink(Z, nx, ny, how='mean'):
    """a smaller grid; each new cell is the mean (or maximum) of the old ones; gaps stay gaps"""
    Z = np.asarray(Z, float); Z = np.where(np.isfinite(Z), Z, np.nan)
    if Z.ndim != 2 or not Z.size: raise ValueError('a map needs a 2D table of numbers')
    import warnings
    for ax, n in ((0, ny), (1, nx)):
        m = Z.shape[ax]
        if m > n:
            e = np.linspace(0, m, n + 1).astype(int); f = np.nanmax if how == 'max' else np.nanmean
            with warnings.catch_warnings():
                warnings.simplefilter('ignore'); Z = np.stack([f(np.take(Z, range(a, b), ax), axis=ax) for a, b in zip(e, e[1:])], ax)
    return Z


# ============================================================================================ measuring, and saying numbers
def num(x, sig=3):
    """a number as it should be read: 11063 -> 11,100; 0.0423 -> 0.0423; 5.00 -> 5"""
    try: x = float(x)
    except Exception: return str(x)
    if not math.isfinite(x): return 'unknown'
    if x == 0: return '0'
    d = sig - 1 - int(math.floor(math.log10(abs(x)))); y = round(x, d)
    if abs(y) >= 1e15 or abs(y) < 1e-5:
        m, e = ('%.*e' % (sig - 1, x)).split('e'); return '%s times 10 to the %s%d' % (m.rstrip('0').rstrip('.') if '.' in m else m, 'minus ' if int(e) < 0 else '', abs(int(e)))
    s = '{:,.{p}f}'.format(y, p=max(0, d)).replace('-', '−'); return s.rstrip('0').rstrip('.') if '.' in s else s
def count(n, one, many=None):
    """count(1, 'spectrum', 'spectra') -> '1 spectrum'; whole numbers are given exactly"""
    n = int(round(n)); return '%s %s' % ('{:,}'.format(n), one if n == 1 else (many or one + 's'))
def share(a, b):
    """a out of b, in words: 'about 1 in 4', 'nearly all' ..."""
    f = a/float(b) if b else 0.
    for lo, hi, w in ((0, 0, 'none'), (0, .02, 'very few'), (.98, 1, 'nearly all')):
        if (lo < f <= hi) or (lo == hi == f): return 'all' if f == 1 else w
    return '%s%%' % num(100*f, 2)
def span(seconds):
    """a length of time in words: '3 hours', '2.5 minutes'"""
    s = abs(float(seconds))
    for lim, q, w in ((90, 1, 'second'), (5400, 60, 'minute'), (172800, 3600, 'hour'), (86400*700, 86400, 'day'), (1e99, 86400*365.25, 'year')):
        if s < lim: n = num(s/q, 2); return '%s %s' % (n, w if n == '1' else w + 's')
def day(ts, year=True):
    """seconds since 1970 (UTC) -> '3 October 2024'"""
    q = time.gmtime(float(ts)); return '%d %s' % (q.tm_mday, time.strftime('%B %Y' if year else '%B', q))
def clock(ts): return time.strftime('%H:%M', time.gmtime(float(ts)))
def peak(x, y, low=False):
    """(x, y, index) of the highest (or lowest) point; None if there is none"""
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel(); k = np.isfinite(x) & np.isfinite(y)
    if not k.any(): return None
    q = np.where(k, y, np.inf if low else -np.inf); i = int(np.argmin(q) if low else np.argmax(q)); return x[i], y[i], i
def trend(x, y):
    """straight-line fit: dict(slope, err, t, r, n). t above about 3 (either sign) is more than chance for independent points"""
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel(); k = np.isfinite(x) & np.isfinite(y); x, y = x[k], y[k]; n = len(x)
    if n < 4 or np.ptp(x) == 0: return None
    X, Y = x - x.mean(), y - y.mean(); b = (X*Y).sum()/(X*X).sum(); r = Y - b*X; e = math.sqrt(max((r*r).sum()/(n - 2)/(X*X).sum(), 0))
    c = (X*Y).sum()/math.sqrt(max((X*X).sum()*(Y*Y).sum(), 1e-300)); return dict(slope=b, err=e, t=b/e if e else float('inf'), r=c, n=n, a=y.mean() - b*x.mean())
def width(x, y, base=None):
    """full width at half height round the highest point; None when it is not enclosed"""
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel(); b = np.nanmedian(y) if base is None else base; p = peak(x, y)
    if p is None: return None
    h = b + (p[1] - b)/2; i = j = p[2]
    while i > 0 and y[i] > h: i -= 1
    while j < len(y) - 1 and y[j] > h: j += 1
    return abs(x[j] - x[i]) if y[i] <= h and y[j] <= h else None


# ============================================================================================ looking into the program
def _qt():
    for q in ('PyQt5', 'PyQt6', 'PySide6', 'PySide2'):
        if q + '.QtWidgets' in sys.modules:
            import importlib
            return [importlib.import_module(q + '.' + m) for m in ('QtCore', 'QtGui', 'QtWidgets')]
    return None
def is_tk(w): return hasattr(w, 'winfo_toplevel') and hasattr(w, 'tk')
def children(w, kind=None):
    """all widgets inside w (Qt or Tk); kind: a class name such as 'QTabWidget' or 'Notebook'"""
    if is_tk(w):
        out, todo = [], [w]
        while todo:
            q = todo.pop(0)
            for c in q.winfo_children(): out.append(c); todo.append(c)
    else: out = w.findChildren(_qt()[2].QWidget)
    return [c for c in out if kind is None or kind in [k.__name__ for k in type(c).__mro__]]
def figures(w):
    """matplotlib figures shown in the window, in order: [(figure, canvas widget)]"""
    out = []
    if is_tk(w):
        import gc
        try:
            from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg as T
            top = str(w.winfo_toplevel()); names = [str(c) for c in children(w)]
            for o in gc.get_objects():
                try:
                    if isinstance(o, T) and str(o.get_tk_widget()) in names: out.append((o.figure, o.get_tk_widget()))
                except Exception: pass
            out.sort(key=lambda q: names.index(str(q[1])))
        except Exception: pass
        return out
    return [(c.figure, c) for c in children(w) if hasattr(c, 'figure') and hasattr(c, 'draw_idle')]
def fig_shot(fig, focus=None, caption='', mark=None, dpi=130):
    """a matplotlib figure as a sharp picture"""
    import io
    b = io.BytesIO(); fig.savefig(b, format='png', dpi=dpi, facecolor=fig.get_facecolor()); b.seek(0); from PIL import Image
    return Shot(Image.open(b), focus, caption, mark)
def curves(ax):
    """the curves in a matplotlib axes: [(x, y, name)], only those with more than 3 finite points"""
    out = []
    for l in ax.get_lines():
        try: x, y = np.asarray(l.get_xdata(orig=False), float), np.asarray(l.get_ydata(orig=False), float)
        except Exception: continue
        if len(x) == len(y) and (np.isfinite(x) & np.isfinite(y)).sum() > 3: n = str(l.get_label()); out.append((x, y, '' if n.startswith('_') else n))
    return out
def maps(ax):
    """the pictures and colour meshes in a matplotlib axes: [(Z, (x0, x1), (y0, y1))], row 0 at y0"""
    out = []
    for im in ax.get_images():
        Z = np.ma.filled(np.ma.asarray(im.get_array()).astype(float), np.nan)
        if Z.ndim == 2 and min(Z.shape) > 2: e = im.get_extent(); y = (e[2], e[3]) if im.origin == 'lower' else (e[3], e[2]); out.append((Z, (e[0], e[1]), y))
    for q in ax.collections:
        c = getattr(q, '_coordinates', None)
        if c is not None and q.get_array() is not None:
            Z = np.ma.filled(np.ma.asarray(q.get_array()).astype(float), np.nan)
            if Z.ndim == 1:
                for d in (1, 0):
                    if Z.size == (c.shape[0] - d)*(c.shape[1] - d): Z = Z.reshape(c.shape[0] - d, c.shape[1] - d); break
            if Z.ndim == 2 and min(Z.shape) > 2: out.append((Z, (c[0, 0, 0], c[0, -1, 0]), (c[0, 0, 1], c[-1, 0, 1])))
    return out
def _tabs(w):
    """[(tab widget, index, text)]"""
    out = []
    if is_tk(w):
        for n in children(w, 'Notebook'): out += [(n, i, str(n.tab(t, 'text')).strip()) for i, t in enumerate(n.tabs())]
    else:
        for n in ([w] if hasattr(w, 'tabText') else []) + children(w, 'QTabWidget'): out += [(n, i, str(n.tabText(i)).replace('&', '').strip()) for i in range(n.count())]
    return out
def tab_names(w): return [t for _, _, t in _tabs(w)]
def _pump(w, n=4):
    for _ in range(n):
        if is_tk(w): w.update_idletasks(); w.update()
        else: _qt()[2].QApplication.processEvents()
        time.sleep(.02)
def open_tab(w, name):
    """shows a tab (exact name, else a name that starts with or contains it); returns a function that goes back, or None if there is no such tab"""
    back = []; here = w
    for part in name.split('/'):
        L = _tabs(here); p = part.strip().lower(); m = [q for q in L if q[2].lower() == p] or [q for q in L if q[2].lower().startswith(p)] or [q for q in L if p in q[2].lower()]
        if not m: [b() for b in reversed(back)]; return None
        n, i, _ = m[0]
        if is_tk(w): old = n.select(); n.select(i); back.append(lambda n=n, old=old: n.select(old)); here = n.nametowidget(n.tabs()[i])
        else: old = n.currentIndex(); n.setCurrentIndex(i); back.append(lambda n=n, old=old: n.setCurrentIndex(old)); here = n.widget(i)
        _pump(w)
    return lambda: [b() for b in reversed(back)]
def grab(w):
    """a picture of a widget or window as an RGB array"""
    for f, c in figures(w):
        try:
            if (c.winfo_ismapped() if is_tk(w) else c.isVisible()): (f.canvas if is_tk(w) else c).draw()
        except Exception: pass
    _pump(w)
    if is_tk(w): return _grab_tk(w)
    G = _qt()[1]; im = w.grab().toImage(); F = getattr(G.QImage, 'Format_RGB888', None) or G.QImage.Format.Format_RGB888; im = im.convertToFormat(F)
    p = im.constBits(); n = im.bytesPerLine()*im.height()
    if hasattr(p, 'setsize'): p.setsize(n)
    return np.frombuffer(bytes(p), np.uint8)[:n].reshape(im.height(), im.bytesPerLine())[:, :im.width()*3].reshape(im.height(), im.width(), 3).copy()
def _grab_tk(w):
    from PIL import Image
    try:
        import ctypes; from ctypes import wintypes as T
        u, g = ctypes.windll.user32, ctypes.windll.gdi32
        for f, a in ((u.GetWindowRect, (T.HWND, ctypes.c_void_p)), (u.GetWindowDC, (T.HWND,)), (u.ReleaseDC, (T.HWND, T.HDC)), (u.PrintWindow, (T.HWND, T.HDC, T.UINT)), (g.CreateCompatibleDC, (T.HDC,)),
                     (g.CreateCompatibleBitmap, (T.HDC, ctypes.c_int, ctypes.c_int)), (g.SelectObject, (T.HDC, T.HANDLE)), (g.GetDIBits, (T.HDC, T.HANDLE, T.UINT, T.UINT, ctypes.c_void_p, ctypes.c_void_p, T.UINT)),
                     (g.DeleteObject, (T.HANDLE,)), (g.DeleteDC, (T.HDC,))): f.argtypes = a
        for f in (u.GetWindowDC, g.CreateCompatibleDC, g.CreateCompatibleBitmap, g.SelectObject): f.restype = T.HANDLE
        h = int(w.winfo_toplevel().wm_frame(), 16); r = T.RECT(); u.GetWindowRect(h, ctypes.byref(r)); W, H = r.right - r.left, r.bottom - r.top
        dc = u.GetWindowDC(h); m = g.CreateCompatibleDC(dc); b = g.CreateCompatibleBitmap(dc, W, H); old = g.SelectObject(m, b); ok = u.PrintWindow(h, m, 2)
        hd = struct.pack('<IiiHHIIiiII', 40, W, -H, 1, 32, 0, 0, 0, 0, 0, 0); buf = ctypes.create_string_buffer(W*H*4); g.SelectObject(m, old); g.GetDIBits(m, b, 0, H, buf, ctypes.create_string_buffer(hd, 44), 0)
        g.DeleteObject(b); g.DeleteDC(m); u.ReleaseDC(h, dc); a = np.frombuffer(buf.raw, np.uint8).reshape(H, W, 4)[:, :, 2::-1]
        x, y = w.winfo_rootx() - r.left, w.winfo_rooty() - r.top; a = a[max(0, y):y + w.winfo_height(), max(0, x):x + w.winfo_width()]
        if ok and a.size and a.std() > 1: return a.copy()
    except Exception: pass
    from PIL import ImageGrab
    w.winfo_toplevel().lift(); _pump(w); x, y = w.winfo_rootx(), w.winfo_rooty(); return np.asarray(ImageGrab.grab((x, y, x + w.winfo_width(), y + w.winfo_height())).convert('RGB')).copy()
def _roomy(win, w=1280, h=800):
    """makes a small window large enough for good pictures; returns the function that puts it back"""
    try:
        if is_tk(win):
            t = win.winfo_toplevel(); a, b = t.winfo_width(), t.winfo_height(); g = t.geometry(); W, H = min(max(a, w), t.winfo_screenwidth() - 40), min(max(b, h), t.winfo_screenheight() - 90)
            if t.state() != 'normal' or (W <= a and H <= b): return lambda: None
            t.geometry('%dx%d' % (W, H)); _pump(win, 12); return lambda: t.geometry(g)
        t = win.window(); q = _qt()[2].QApplication.primaryScreen().availableGeometry(); a, b = t.width(), t.height(); W, H = min(max(a, w), q.width() - 20), min(max(b, h), q.height() - 50)
        if t.isMaximized() or t.isFullScreen() or (W <= a and H <= b): return lambda: None
        t.resize(W, H); _pump(win, 12); return lambda: t.resize(a, b)
    except Exception: return lambda: None
def _settle(win):
    """a running flowgraph needs a moment to fill a tab that has just been opened"""
    if hasattr(win, 'start') and hasattr(win, 'wait') and hasattr(win, 'connect') and not is_tk(win):
        t = time.time()
        while time.time() - t < 1.2: _pump(win, 2)
def _resolve(v, win, log):
    """Live pictures are taken here, in the program's own window; everything else passes through"""
    if v is None or v['kind'] != 'live': return v
    back = undo = None
    try:
        if v['do']: undo = v['do'](win); _pump(win)
        if v['tab']:
            back = open_tab(win, v['tab'])
            if back is None: log('no tab called %r' % v['tab'])
            else: _settle(win)
        w = v['widget'](win) if v['widget'] else win; return Shot(grab(w if w is not None else win), v['focus'], v['caption'], v['mark'])
    except Exception as e: log('picture of the window: %s' % e); return None
    finally:
        for f in (back, undo):
            try:
                if callable(f): f()
            except Exception: pass


# ============================================================================================ the words
_L = r'(?<![A-Za-z])'
_UNITS = [(r'km/s\b', 'kilometres per second'), (r'm/s\b', 'metres per second'), (r'mph\b', 'miles per hour'), (r'g/cm(?:2|²)', 'grams per square centimetre'), (r'W/m(?:2|²)', 'watts per square metre'),
          (r'(?:/|per )cm(?:3|³)', 'per cubic centimetre'), (r'GHz\b', 'gigahertz'), (r'MHz\b', 'megahertz'), (r'kHz\b', 'kilohertz'), (r'Hz\b', 'hertz'), (r'dBm\b', 'dBm'), (r'dBi\b', 'dBi'), (r'dB\b', 'decibels'),
          (r'°C\b', ' degrees Celsius'), (r'°', ' degrees'), (r'kpc\b', 'kiloparsecs'), (r'hPa\b', 'hectopascals'), (r'nT\b', 'nanotesla'), (r'(?:µ|μ)s\b', 'microseconds'), (r'ms\b', 'milliseconds'), (r'ns\b', 'nanoseconds'),
          (r'(?:µ|μ)V\b', 'microvolts'), (r'mV\b', 'millivolts'), (r'nm\b', 'nanometres'), (r'mm\b', 'millimetres'), (r'cm\b', 'centimetres'), (r'km\b', 'kilometres'), (r'MeV\b', 'mega electron volts'), (r'GeV\b', 'giga electron volts'), (r'kyr\b', 'thousand years')]
_LETTERS = 'FFT FFTs SDR SDRs RDS VNA VNAs SWR VSWR LSR UTC GRC CSV RFI VLF ELF FITS USB GPS FWHM RMS SNR AGC ADC HF VHF UHF AM FM CW LO ML AI PC UK USA US CPU GUI NVIS MPX QRSS PNG'.split()
_IPA = [(r"\bEinstein's\b", 'ˈaɪnstaɪnz'), (r'\bEinstein\b', 'ˈaɪnstaɪn'), (r'\bSIDs\b', 'sɪdz'), (r'\bSID\b', 'sɪd'), (r'\bPtarmigan\b', 'ˈtɑːmɪɡən'), (r'\bPerseids\b', 'ˈpɜːsiːɪdz'), (r'\bdipoles\b', 'ˈdaɪpəʊlz'),
  (r'\b[Mm]egahertz\b', 'ˈmɛɡəhɜːts'), (r'\b[Kk]ilohertz\b', 'ˈkɪləʊhɜːts'), (r'\bGNU\b', 'ɡnuː'), (r'\b[Ff]lowgraph\b', 'ˈfləʊɡɹɑːf'), (r'\b[Ff]lowgraphs\b', 'ˈfləʊɡɹɑːfs'), (r'\b[Mm]uon\b', 'ˈmjuːɒn'), (r'\b[Mm]uons\b', 'ˈmjuːɒnz'),
  (r'\bPicoMuon\b', 'ˈpiːkəʊmjuːɒn'), (r'\bPico\b', 'ˈpiːkəʊ'), (r'\bUKRAA\b', 'ˌjuː.keɪ.ɑːɹ.eɪ.ˈeɪ'), (r'\b[Pp]ions\b', 'ˈpaɪɒnz'), (r'\b[Dd]ipole\b', 'ˈdaɪpəʊl'), (r'\b[Uu]sed\b(?! to (?:be|have)\b)', 'juːzd'), (r'\b[Ll]earned\b', 'lɜːnd'),
  (r'\b[Rr]ow\b', 'ɹəʊ'), (r'\b[Uu]ses\b', 'ˈjuːzɪz'), (r'\b[Ii]nterferometry\b', 'ˌɪntəfəˈɹɒmɪtɹɪ'), (r'\b[Rr]eflectometry\b', 'ˌɹiːflɛkˈtɒmɪtɹɪ'), (r'\b[Rr]adiometer\b', 'ˌɹeɪdɪˈɒmɪtə'), (r'\b[Mm]agnetometer\b', 'ˌmæɡnɪˈtɒmɪtə'),
  (r'\b[Pp]eriodogram\b', 'ˌpɪəɹɪˈɒdəɡɹæm'), (r'\b[Hh]ectopascals\b', 'ˈhɛktəʊpæskəlz'), (r'\b[Hh]ectopascal\b', 'ˈhɛktəʊpæskəl'), (r'\b[Mm]illiseconds\b', 'ˈmɪlɪsɛkəndz'), (r'\b[Mm]icroseconds\b', 'ˈmaɪkɹəʊsɛkəndz'), (r'\b[Nn]anometres\b', 'ˈnænəʊmiːtəz'),
  (r'\b[Kk]iloparsecs\b', 'ˈkɪləʊpɑːsɛks'), (r'\b[Kk]iloparsec\b', 'ˈkɪləʊpɑːsɛk'), (r'\b[Pp]arsecs\b', 'ˈpɑːsɛks'), (r'\bFourier\b', 'ˈfʊɹɪeɪ'), (r'\bPoisson\b', 'ˈpwɑːsɒn'), (r'\bLandau\b', 'ˈlændaʊ'), (r'\bGumbel\b', 'ˈɡʌmbəl'), (r'\bDicke\b', 'ˈdɪkɪ'),
  (r'\bNançay\b', 'ˈnɒnseɪ'), (r'\bCassiopeia\b', 'ˌkæsɪəˈpiːə'), (r'\bSagittarius\b', 'ˌsædʒɪˈtɛəɹɪəs'), (r'\bStellarium\b', 'stɛˈlɛəɹɪəm'), (r'\b[Aa]stropy\b', 'ˈæstɹəʊpaɪ'), (r'\bPyTorch\b', 'ˈpaɪtɔːtʃ'), (r"\bNOAA's\b", 'ˈnəʊəz'), (r"\bNOAA\b(?!')", 'ˈnəʊə'),
  (r'\bSuperSID\b', 'ˈsuːpəsɪd'), (r'\b[Gg]eostationary\b', 'ˌdʒiːəʊˈsteɪʃənɹɪ'), (r'\b[Ll]aboratory\b', 'ləˈbɒɹətɹɪ'), (r'\b[Pp]lugin\b', 'ˈplʌɡɪn'), (r'\b[Pp]assband\b', 'ˈpɑːsbænd'), (r'\b[Bb]andpass\b', 'ˈbændpɑːs'), (r'\b[Dd]emodulate\b', 'diːˈmɒdjʊleɪt'),
  (r'\b[Rr]ecombine\b', 'ˌɹiːkəmˈbaɪn'), (r'\b[Rr]ecombination\b', 'ˌɹiːkɒmbɪˈneɪʃən'), (r'\b[Mm]asers\b', 'ˈmeɪzəz'), (r'\bH ?I\b', 'ˌeɪtʃˈwʌn'), (r'\bIF\b', 'aɪˈɛf'), (r'\bezRA\b', 'ˌiːzɪɑːɹˈeɪ'), (r"\bezCon\b(?!')", 'ˈiːzɪkɒn'), (r'\bezCol\b', 'ˈiːzɪkɒl'),
  (r'\bezSky\b', 'ˈiːzɪskaɪ'), (r'\bezGal\b', 'ˈiːzɪɡæl'), (r'\bezGLon\b', 'ˌiːzɪdʒiːˈlɒn'), (r'\bezPlot\b', 'ˈiːzɪplɒt'), (r'\bezFix\b', 'ˈiːzɪfɪks'), (r'\bSun(?=\.)', 'sʌn'), (r'\b[Vv]ersion\b', 'ˈvɜːʃən'),
  (r'\b(?<!first )(?<!the )(?<!The )(?<!of )(?<!in )(?<!no )(?<!its )[Uu]se\b', 'juːz'), (r'\bseparate\b(?! (?:nearby|gas|them|close|the))', 'ˈsɛpɹət'), (r'\b[Ss]urvey\b', 'ˈsɜːveɪ'), (r'\b[Ss]urveys\b', 'ˈsɜːveɪz'), (r'\b[Ss]egments\b', 'ˈsɛɡmənts'),
  (r'\b[Cc]ontrast\b', 'ˈkɒntɹɑːst'), (r'\b[Cc]onvert\b', 'kənˈvɜːt'), (r'\b[Aa]pproximate\b', 'əˈpɹɒksɪmət'), (r'\b[Pp]ixels\b', 'ˈpɪk.səlz'), (r'\b[Pp]ixel\b', 'ˈpɪk.səl'), (r'\b[Rr]eanalysis\b', 'ˌɹiː.ə.ˈnæl.ə.sɪs'), (r'\b[Uu]nderstood\b', 'ˌʌn.də.ˈstʊd'),
  (r'\b[Dd]eclination\b', 'ˌdɛk.lɪ.ˈneɪ.ʃən'), (r'\b[Aa]bsent\b', 'ˈæb.sənt'), (r'\b[Ww]avelengths\b', 'ˈweɪv.lɛŋθs'), (r'\b[Ww]avelength\b', 'ˈweɪv.lɛŋθ'), (r'\b[Ss]idebands\b', 'ˈsaɪd.bændz'), (r'\b[Ss]ideband\b', 'ˈsaɪd.bænd'),
  (r'\b[Nn]arrowband\b', 'ˈnæ.ɹəʊ.bænd'), (r'\b[Oo]utliers\b', 'ˈaʊt.laɪ.əz'), (r'\b[Ss]teerable\b', 'ˈstɪə.ɹə.bəl'), (r'\bforty\b', 'ˈfɔːtiː'),
  (r'\blives\b(?= (?:in|up|on|near|at|for|only|there|among)\b)', 'lɪvz'), (r'\bclose\b(?= to\b| together\b| by\b|,|\.)', 'kləʊs')]
def spoken(text):
    """caption text -> the words for the voice (plain text)"""
    s = text.replace('−', '-').replace('±', ' plus or minus ').replace('×', ' times ').replace('·', ' ').replace('≈', ' about ').replace('σ', ' sigma').replace('λ', 'lambda').replace('’', "'")
    s = re.sub(r'(?<=\d)\s*[–]\s*(?=\d)', ' to ', s); s = re.sub(r'(^|[\s(])-(?=\d)', r'\1minus ', s); s = re.sub(r'\bV(\d+\.\d+)\b', r'version \1', s)
    for a, b in _UNITS: s = re.sub((r'(?<=\d)\s?' if a[0] != '(' or a.startswith('(?:µ') else r'\s?') + a, ' ' + b, s) if not a.startswith('°') else re.sub(r'\s?' + a, b, s)
    s = re.sub(r'(?<=\d) K\b(?!\w)', ' kelvin', s)
    s = re.sub(r'\b1 (kilometre|metre|megahertz|kilohertz|hertz|gigahertz|decibel|degree|microsecond|millisecond|nanosecond|kiloparsec|hectopascal|millimetre|centimetre|nanometre)s\b', r'1 \1', s)
    for q in _LETTERS: s = re.sub(r'\b%s\b' % q, ' '.join(q) if not q.endswith('s') else ' '.join(q[:-1]) + 's', s)
    s = re.sub(r'\bIQ\b', 'I Q', s); s = re.sub(r'\b4(\d),(\d{3})\b', lambda m: 'forty %s thousand%s' % ('' if m.group(1) == '0' else m.group(1), '' if m.group(2) == '000' else (' and ' if m.group(2)[0] == '0' else ' ') + str(int(m.group(2)))), s)
    return re.sub(r'\s+', ' ', s).strip()
def ssml(text, rate):
    from xml.sax.saxutils import escape
    x = escape(spoken(text))
    for a, p in _IPA: x = re.sub(a, lambda m, p=p: "<phoneme alphabet='ipa' ph='%s'>%s</phoneme>" % (p, m.group(0)), x) if '<' not in x else ''.join(q if q.startswith('<') else re.sub(a, lambda m, p=p: "<phoneme alphabet='ipa' ph='%s'>%s</phoneme>" % (p, m.group(0)), q) for q in re.split(r'(<phoneme.*?</phoneme>)', x))
    return "<prosody rate='%s'>%s</prosody>" % (rate, x)
def sentences(t): return [q.strip() for q in re.split(r'(?<=[.?!])\s+(?=[A-Z0-9"\'‘“(])', t.strip()) if q.strip()]
def seconds(text):
    """how long the words take, before they are spoken"""
    s = spoken(text); return .32*len(sentences(text)) + sum(len(w) + 1 + 6*sum(c.isdigit() for c in w)*.6 for w in s.split())/14.6

PAUSE_SCENE, PAUSE_TURN, PAUSE_LINE, LEAD, TAIL = 1.25, .55, .30, 1.8, 3.2
def _cost(sc, js, dur=seconds): return PAUSE_SCENE + sum(dur(sc['say'][j][1].lstrip('+')) + .25 for j in js) if js else 0.
def choose(scenes, target, dur=seconds):
    """which lines fit into 'target' seconds: depth 1 of every scene first, then depth 2, then 3; scenes keep their order. -> [[line numbers]]"""
    pick = [set() for _ in scenes]; tot = LEAD + TAIL
    first = lambda s, j: 0 if s.get('must') and s['say'][j][0] == 1 else 1            # the shortest opening and closing are always there
    units = sorted((first(s, j), s['say'][j][0], s['rank'], i, j) for i, s in enumerate(scenes) for j in range(len(s['say'])))
    for must, d, r, i, j in units:
        s = scenes[i]
        if s['say'][j][1].startswith('+') and (j - 1) not in pick[i]: continue
        new = pick[i] | {j}; extra = _cost(s, new, dur) - _cost(s, pick[i], dur)
        if not must or target is None or tot + extra <= target: pick[i] = new; tot += extra
    return [sorted(p) for p in pick], tot


# ============================================================================================ the voices
_PS = r"""param([string]$Dir)
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Runtime.WindowsRuntime
$null = [Windows.Media.SpeechSynthesis.SpeechSynthesizer, Windows.Media.SpeechSynthesis, ContentType = WindowsRuntime]
$null = [Windows.Storage.Streams.DataReader, Windows.Storage.Streams, ContentType = WindowsRuntime]
$asTask = ([System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object { $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation`1' })[0]
function Await($op, [Type]$t) { $k = $asTask.MakeGenericMethod($t).Invoke($null, @($op)); $k.Wait() | Out-Null; $k.Result }
$syn = New-Object Windows.Media.SpeechSynthesis.SpeechSynthesizer
$all = @([Windows.Media.SpeechSynthesis.SpeechSynthesizer]::AllVoices)
function Pick([string]$gender, [string[]]$names) {
  foreach ($n in $names) { $v = $all | Where-Object { $_.DisplayName -eq $n } | Select-Object -First 1; if ($v) { return $v } }
  foreach ($l in 'en-GB*', 'en-IE*', 'en-AU*', 'en*', '*') { $v = $all | Where-Object { "$($_.Gender)" -eq $gender -and $_.Language -like $l } | Select-Object -First 1; if ($v) { return $v } }
  return $syn.Voice }
$voice = @{ f = (Pick 'Female' @('Microsoft Hazel', 'Microsoft Susan')); m = (Pick 'Male' @('Microsoft George', 'Microsoft Ryan')) }
[IO.File]::WriteAllText((Join-Path $Dir 'voices.txt'), $voice.f.DisplayName + '|' + $voice.m.DisplayName)
$items = Get-Content -Raw -Encoding UTF8 (Join-Path $Dir 'say.json') | ConvertFrom-Json
foreach ($i in $items) {
  $syn.Voice = $voice[$i.who]; $s = $i.ssml; if ($syn.Voice.Language -notlike 'en*') { $s = $s -replace '</?phoneme[^>]*>', '' }
  $x = "<speak version='1.0' xmlns='http://www.w3.org/2001/10/synthesis' xml:lang='$($syn.Voice.Language)'>" + $s + '</speak>'
  $st = Await ($syn.SynthesizeSsmlToStreamAsync($x)) ([Windows.Media.SpeechSynthesis.SpeechSynthesisStream]); $n = [uint32]$st.Size
  $rd = New-Object Windows.Storage.Streams.DataReader($st.GetInputStreamAt(0)); Await ($rd.LoadAsync($n)) ([uint32]) | Out-Null
  $b = New-Object byte[] $n; $rd.ReadBytes($b); [IO.File]::WriteAllBytes((Join-Path $Dir ($i.id + '.wav')), $b); $rd.Dispose(); $st.Dispose()
  [Console]::Out.WriteLine('said'); [Console]::Out.Flush() }
"""
RATE = {'f': '-1%', 'm': '-6%'}
_NOWIN = dict(creationflags=getattr(subprocess, 'CREATE_NO_WINDOW', 0)) if os.name == 'nt' else {}
def speak(items, work, tick=lambda k, n: None):
    """items: [(id, 'f'|'m', words)] -> work/<id>.wav for each. Returns the names of the two voices, or None when there is no voice"""
    todo = [q for q in items if not os.path.isfile(os.path.join(work, q[0] + '.wav'))]
    if not todo: return tuple(open(os.path.join(work, 'voices.txt'), encoding='utf-8-sig').read().split('|'))
    if os.name == 'nt':
        json.dump([dict(id=a, who=b, ssml=ssml(c, RATE[b])) for a, b, c in todo], open(os.path.join(work, 'say.json'), 'w', encoding='utf-8')); f = os.path.join(work, 'say.ps1'); open(f, 'w', encoding='utf-8-sig').write(_PS)
        ps = os.path.join(os.environ.get('SystemRoot', r'C:\Windows'), 'System32', 'WindowsPowerShell', 'v1.0', 'powershell.exe'); k = 0
        p = subprocess.Popen([ps, '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', f, '-Dir', work], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=open(os.path.join(work, 'say.err'), 'w'), text=True, **_NOWIN)
        for l in p.stdout: k += 1; tick(k, len(todo))
        if p.wait() == 0 and all(os.path.isfile(os.path.join(work, q[0] + '.wav')) for q in todo): return tuple(open(os.path.join(work, 'voices.txt'), encoding='utf-8-sig').read().split('|'))
        print('voices: ' + open(os.path.join(work, 'say.err'), errors='replace').read()[-600:]); return None
    es, mac = shutil.which('espeak-ng') or shutil.which('espeak'), shutil.which('say') if sys.platform == 'darwin' else None
    if not (es or mac): return None
    for k, (a, b, c) in enumerate(todo):
        f = os.path.join(work, a + '.wav')
        cmd = [mac, '-v', 'Kate' if b == 'f' else 'Daniel', '--data-format=LEI16@22050', '-o', f, spoken(c)] if mac else [es, '-v', 'en-gb+f3' if b == 'f' else 'en-gb+m3', '-s', '150', '-w', f, spoken(c)]
        if subprocess.run(cmd, stdin=subprocess.DEVNULL).returncode: return None
        tick(k + 1, len(todo))
    names = ('Kate', 'Daniel') if mac else ('espeak female', 'espeak male'); open(os.path.join(work, 'voices.txt'), 'w').write('|'.join(names)); return names
def _wav(f, rate):
    with wave.open(f) as w: sr, ch = w.getframerate(), w.getnchannels(); a = np.frombuffer(w.readframes(w.getnframes()), '<i2').astype(np.float32)/32768
    if ch > 1: a = a.reshape(-1, ch).mean(1)
    if sr != rate: a = np.interp(np.arange(int(len(a)*rate/sr))*sr/rate, np.arange(len(a)), a).astype(np.float32)
    k = np.flatnonzero(np.abs(a) > .006)
    if len(k): a = a[max(0, k[0] - int(.05*rate)):k[-1] + int(.12*rate)]
    n = rate//50; r = np.sqrt((a[:len(a)//n*n].reshape(-1, n)**2).mean(1)); s = np.sqrt((r[r > r.max()*.06]**2).mean()) if len(r) and r.max() > 0 else 1.
    a = a*(.115/s); top = np.abs(a).max() if len(a) else 1.; return a*(min(1., .92/top) if top else 1.)
def _pad(n, rate, a0):
    """a quiet chord as background; a0: number of its first sample"""
    t = (np.arange(n) + a0)/rate; s = np.zeros(n)
    for f, p in ((110, 0), (164.81, 1.1), (220, 2), (261.63, 2.9), (329.63, 3.7)): s += np.sin(2*np.pi*f*t + .4*np.sin(2*np.pi*.07*t + p))*(.6 + .4*np.sin(2*np.pi*.05*t + p))
    return (s/5).astype(np.float32)


# ============================================================================================ from words to a timetable
def _turns(scenes, pick):
    """who says what: the voices change after 25 to 50 words, after a question, and usually with a new scene"""
    who, n, out, asked = 'f', 0, [], False
    for s, js in zip(scenes, pick):
        if n >= 14: who, n = ('m' if who == 'f' else 'f'), 0
        for j in js:
            for q in sentences(s['say'][j][1].lstrip('+')):
                w = len(q.split())
                if n and (n >= 26 or n + w > 52 or (asked and n > 5)) and not re.match(r'(It|They|But|So|And|That|This|These|Those|Its|Their|He|She|Then|Or)\b', q) or n + w > 75: who, n = ('m' if who == 'f' else 'f'), 0
                out.append([s, j, who, q]); n += w; asked = q.endswith('?')
    return out
def timetable(scenes, target, work, log, progress):
    """speaks the words and gives every scene, line and caption its time. Returns dict(scenes, total, audio, rate, voices)"""
    pick, est = choose(scenes, None if target is None else target*1.06)
    idx = {id(s): i for i, s in enumerate(scenes)}
    def say(pick):
        T = _turns(scenes, pick); items = []
        for s, j, who, q in T: key = '%02d_%02d_%s_%08x' % (idx[id(s)], j, who, _hash(q)); items.append((key, who, q))
        return T, items
    T, items = say(pick); names = speak(items, work, lambda k, n: progress(2 + 13*k/n, 'speaking the words (%d of %d)' % (k, n))); rate = 16000
    if names:
        try: rate = wave.open(os.path.join(work, items[0][0] + '.wav')).getframerate()
        except Exception: pass
    else: log('No voice was found on this computer: the film has captions but no speech.')
    snd = {}
    def clip(key, q):
        if key not in snd: snd[key] = _wav(os.path.join(work, key + '.wav'), rate) if names else np.zeros(int(rate*(.7 + len(q.split())/2.6)), np.float32)
        return snd[key]
    def lay(pick, T, items, stretch=0.):
        t = LEAD; by = {}; last = None; caps = []; put = []
        for (s, j, who, q), (key, _, _) in zip(T, items):
            i = idx[id(s)]; a = clip(key, q)
            if last is not None: t += (PAUSE_SCENE + stretch) if last[0] != i else (PAUSE_TURN if last[1] != who else PAUSE_LINE)
            by.setdefault(i, []).append((t, j)); put.append((t, a)); d = len(a)/rate; caps += _captions(q, t, t + d, who); t += d; last = (i, who)
        return t + TAIL, by, caps, put
    total, by, caps, put = lay(pick, T, items)
    if target is not None and total > target*1.04:                                     # spoken more slowly than expected: leave out the last things that were added
        real = {}
        for (s, j, who, q), (key, _, _) in zip(T, items): real[idx[id(s)], j] = real.get((idx[id(s)], j), 0) + len(clip(key, q))/rate + PAUSE_LINE
        lines = {id(x): (i, j) for i, s in enumerate(scenes) for j, x in enumerate(s['say'])}; look = {}
        for i, s in enumerate(scenes):
            for j in range(len(s['say'])): look[s['say'][j][1].lstrip('+')] = real.get((i, j), 1e6)
        pick, _ = choose(scenes, target*1.02, lambda x: look.get(x, 1e6)); T, items = say(pick); names2 = speak(items, work) if names else None; total, by, caps, put = lay(pick, T, items)
    used = sorted(by)
    if target is not None and total < target and len(used) > 1: total, by, caps, put = lay(pick, T, items, min(.9, (target - total)/(len(used) - 1)))
    out = []
    for k, i in enumerate(used):
        s = scenes[i]; t0 = 0. if k == 0 else out[-1]['t1']; first = by[i][0][0]
        t1 = total if k == len(used) - 1 else (by[used[k + 1]][0][0] - .45)
        seg, seen = [], set(); show = s['show']
        if show is not None: seg.append((t0, show))
        for t, j in by[i]:
            if j in seen: continue
            seen.add(j)
            if len(s['say'][j]) > 2 and s['say'][j][2] is not None:
                if t - .15 <= first or (seg and t - .15 - seg[-1][0] < 1.2): seg = seg[:-1] + [(seg[-1][0] if seg else t0, s['say'][j][2])]
                else: seg.append((t - .15, s['say'][j][2]))
        if not seg: seg = [(t0, None)]
        out.append(dict(title=s['title'], badge=s['badge'], card=s.get('card'), t0=t0, t1=t1, seg=seg))
    n = int(total*rate) + rate; mix = np.zeros(n, np.float32)
    for t, a in put: k = int(t*rate); mix[k:k + len(a)] += a[:max(0, n - k)]
    return dict(scenes=out, caps=caps, total=total, audio=mix[:int(total*rate)], rate=rate, voices=names)
def _hash(s):
    import zlib
    return zlib.crc32(s.encode('utf-8'))
def _captions(q, a, b, who):
    """one sentence -> captions of at most about 115 letters"""
    out = ['']
    for cl in (re.split(r'(?<=[,;:])\s+', q) if len(q) > 115 else [q]):
        if out[-1] and len(out[-1]) + len(cl) > 114: out.append(cl)
        else: out[-1] = (out[-1] + ' ' + cl).strip()
    fin = []
    for x in out:
        while len(x) > 150: k = x.rfind(' ', 0, len(x)//2 + 20); fin.append(x[:k]); x = x[k + 1:]
        fin.append(x)
    e = np.cumsum([0] + [len(x) + 6 for x in fin])/float(sum(len(x) + 6 for x in fin))*(b - a) + a; return [(float(e[i]), float(e[i + 1]), x, who) for i, x in enumerate(fin)]


# ============================================================================================ drawing
_fonts = {}
def font(px, bold=False):
    from PIL import ImageFont
    px = max(6, int(round(px)))
    if (px, bold) not in _fonts:
        for f in (('segoeuib.ttf', 'arialbd.ttf', 'DejaVuSans-Bold.ttf', 'Arial Bold.ttf') if bold else ('segoeui.ttf', 'arial.ttf', 'DejaVuSans.ttf', 'Arial.ttf')):
            try: _fonts[px, bold] = ImageFont.truetype(f, px); break
            except Exception: pass
        else:
            try: import matplotlib; _fonts[px, bold] = ImageFont.truetype(os.path.join(matplotlib.get_data_path(), 'fonts', 'ttf', 'DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf'), px)
            except Exception: _fonts[px, bold] = ImageFont.load_default(px)
    return _fonts[px, bold]
def ease(x): x = min(max(float(x), 0.), 1.); return x*x*(3 - 2*x)
def mix(a, b, f): return tuple(int(p + (q - p)*f) for p, q in zip(a, b))
_MAPS = {'turbo': [(48, 18, 59), (70, 107, 227), (40, 188, 235), (50, 242, 152), (164, 252, 60), (237, 208, 39), (251, 126, 33), (210, 49, 5), (122, 4, 3)],
         'viridis': [(68, 1, 84), (72, 40, 120), (62, 74, 137), (49, 104, 142), (38, 130, 142), (31, 158, 137), (53, 183, 121), (109, 205, 89), (180, 222, 44), (253, 231, 37)],
         'inferno': [(8, 10, 30), (40, 11, 84), (101, 21, 110), (159, 42, 99), (212, 72, 66), (245, 125, 21), (250, 193, 39), (252, 255, 164)],
         'coolwarm': [(59, 76, 192), (123, 159, 249), (192, 212, 245), (221, 221, 221), (242, 203, 183), (238, 132, 104), (180, 4, 38)], 'grey': [(10, 14, 30), (240, 240, 245)]}
def colours(v, cmap='turbo'):
    """0..1 -> RGB (uint8); gaps get the panel colour"""
    v = np.asarray(v, float); m = np.array(_MAPS.get(cmap, _MAPS['turbo']), float); q = np.clip(np.nan_to_num(v), 0, 1)*(len(m) - 1); i = np.minimum(q.astype(int), len(m) - 2); f = (q - i)[..., None]
    out = m[i]*(1 - f) + m[i + 1]*f; out[~np.isfinite(v)] = PANEL; return out.astype(np.uint8)
def limits(Z, lim=None, robust=True):
    if lim is not None: return float(lim[0]), float(lim[1])
    q = Z[np.isfinite(Z)]
    if not q.size: return 0., 1.
    a, b = (np.percentile(q, [1, 99.7]) if robust and q.size > 50 else (q.min(), q.max())); return (float(a), float(b)) if b > a else (float(a) - .5, float(a) + .5)
def ticks(a, b, n=6):
    if not (math.isfinite(a) and math.isfinite(b)) or a == b: return [a]
    lo, hi = min(a, b), max(a, b); s = 10**math.floor(math.log10((hi - lo)/n)); r = (hi - lo)/n/s; s *= 1 if r < 1.5 else 2 if r < 3.5 else 5 if r < 7.5 else 10
    k = np.arange(math.ceil(lo/s - 1e-9), math.floor(hi/s + 1e-9) + 1)*s; return [float(round(x, 12)) for x in k]
def tlabel(v, fmt, lo=0, hi=1):
    if fmt in ('date', 'time', 'datetime'):
        try: q = time.gmtime(v); return time.strftime({'date': '%d %b %y' if hi - lo > 86400*300 else '%d %b', 'time': '%H:%M' if hi - lo > 300 else '%H:%M:%S', 'datetime': '%d %b %H:%M'}[fmt], q)
        except Exception: return ''
    if callable(fmt): return fmt(v)
    a = max(abs(lo), abs(hi)); s = '%.6g' % v if a < 1e6 and (a >= 1e-3 or a == 0) else '%.3g' % v; return s.replace('-', '−')
def tticks(a, b, fmt, n=6):
    if fmt in ('date', 'time', 'datetime') and b > a:
        for s in (1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 10800, 21600, 43200, 86400, 172800, 432000, 864000, 2592000, 5184000, 7776000, 15552000, 31536000):
            if (b - a)/s <= n + 1: return [s*k for k in range(int(math.ceil(a/s)), int(b//s) + 1)]
    return ticks(a, b, n)
class Canvas(object):
    """Drawing surface of the picture area: 1840 x 796 units, whatever the size of the film. Drawn twice as large and shrunk, so edges are smooth."""
    def __init__(s, k, w=BW, h=BH, bg=BG, ss=2, base=None):
        from PIL import Image, ImageDraw
        s.ss, s.k, s.w, s.h = ss, k*ss, w, h; s.im = base.copy() if base is not None else Image.new('RGB', (int(round(w*k))*ss, int(round(h*k))*ss), bg); s.d = ImageDraw.Draw(s.im, 'RGBA')
    def _p(s, pts): return [(float(x)*s.k, float(y)*s.k) for x, y in pts]
    def line(s, pts, col=INK, w=3, a=255):
        p = s._p(pts)
        if len(p) > 1: s.d.line(p, fill=tuple(col) + (int(a),), width=max(1, int(round(w*s.k))), joint='curve' if len(p) < 600 else None)
    def poly(s, pts, col, a=255, edge=None, w=2): s.d.polygon(s._p(pts), fill=tuple(col) + (int(a),)); edge and s.line(list(pts) + [pts[0]], edge, w)
    def circle(s, x, y, r, col=None, a=255, edge=None, w=3): s.d.ellipse([(x - r)*s.k, (y - r)*s.k, (x + r)*s.k, (y + r)*s.k], fill=None if col is None else tuple(col) + (int(a),), outline=None if edge is None else tuple(edge) + (int(a),), width=max(1, int(w*s.k)))
    def ellipse(s, x, y, rx, ry, col=None, a=255, edge=None, w=3): s.d.ellipse([(x - rx)*s.k, (y - ry)*s.k, (x + rx)*s.k, (y + ry)*s.k], fill=None if col is None else tuple(col) + (int(a),), outline=None if edge is None else tuple(edge) + (int(a),), width=max(1, int(w*s.k)))
    def arc(s, x, y, r, a0, a1, col=INK, w=3): s.d.arc([(x - r)*s.k, (y - r)*s.k, (x + r)*s.k, (y + r)*s.k], a0, a1, fill=tuple(col), width=max(1, int(w*s.k)))
    def rect(s, x0, y0, x1, y1, col=None, a=255, edge=None, w=3, r=0): s.d.rounded_rectangle([x0*s.k, y0*s.k, x1*s.k, y1*s.k], r*s.k, fill=None if col is None else tuple(col) + (int(a),), outline=None if edge is None else tuple(edge) + (int(a),), width=max(1, int(w*s.k)))
    def glow(s, x, y, r, col, a=60):
        for q in range(6, 0, -1): s.circle(x, y, r*q/6., col, a/6. + a*(6 - q)/14.)
    def arrow(s, x0, y0, x1, y1, col=INK, w=4, head=18, a=255):
        q = math.atan2(y1 - y0, x1 - x0); s.line([(x0, y0), (x1 - head*.8*math.cos(q), y1 - head*.8*math.sin(q))], col, w, a); s.poly([(x1, y1), (x1 - head*math.cos(q - .42), y1 - head*math.sin(q - .42)), (x1 - head*math.cos(q + .42), y1 - head*math.sin(q + .42))], col, a)
    def text(s, x, y, t, size=30, col=INK, anchor='mm', bold=False, a=255, halo=False):
        f = font(size*s.k, bold); kw = dict(stroke_width=max(1, int(size*s.k*.09)), stroke_fill=BG + (int(a),)) if halo else {}; s.d.text((x*s.k, y*s.k), str(t), font=f, fill=tuple(col) + (int(a),), anchor=anchor, **kw)
    def width(s, t, size=30, bold=False): return font(size*s.k, bold).getlength(str(t))/s.k
    def wrap(s, t, size, w, bold=False):
        out = ['']
        for q in str(t).split():
            n = (out[-1] + ' ' + q).strip()
            if out[-1] and s.width(n, size, bold) > w: out.append(q)
            else: out[-1] = n
        return out
    def fit(s, t, size, w, bold=False):
        while size > 12 and s.width(t, size, bold) > w: size -= 1
        return size
    def paste(s, im, x, y, w, h):
        """a picture (PIL) into the rectangle x, y, w, h"""
        from PIL import Image
        q = (max(1, int(round(w*s.k))), max(1, int(round(h*s.k)))); s.im.paste(im.resize(q, Image.BILINEAR), (int(round(x*s.k)), int(round(y*s.k))))
    def vtext(s, x, y, t, size=28, col=DIM):
        from PIL import Image, ImageDraw
        f = font(size*s.k); w, h = int(f.getlength(t)) + 8, int(size*s.k*1.5); q = Image.new('L', (w, h), 0); ImageDraw.Draw(q).text((w//2, h//2), t, font=f, fill=255, anchor='mm'); q = q.rotate(90, expand=True)
        s.im.paste(Image.new('RGB', q.size, tuple(col)), (int(x*s.k - q.width/2), int(y*s.k - q.height/2)), q)
    def done(s): return s.im.reduce(s.ss) if s.ss > 1 else s.im
def _title(c, caption):
    if caption: c.text(c.w/2, 26, caption, c.fit(caption, 34, c.w - 60, True), ACC, bold=True)
    return 58 if caption else 8
def _axes(c, box, xr, yr, xl, yl, xfmt=None, yfmt=None, logx=False, logy=False):
    """frame, grid and numbers; returns the functions x -> units, y -> units"""
    x0, y0, x1, y1 = box; c.rect(x0, y0, x1, y1, PANEL); g = lambda v, l: np.log10(np.maximum(v, 1e-300)) if l else np.asarray(v, float)
    a, b = float(g(xr[0], logx)), float(g(xr[1], logx)); p, q = float(g(yr[0], logy)), float(g(yr[1], logy)); fx = lambda v: x0 + (g(v, logx) - a)/((b - a) or 1)*(x1 - x0); fy = lambda v: y1 - (g(v, logy) - p)/((q - p) or 1)*(y1 - y0)
    tx = [10.**k for k in range(int(math.ceil(min(a, b))), int(math.floor(max(a, b))) + 1)] if logx and abs(b - a) >= 1 else tticks(min(xr), max(xr), xfmt, 8)
    ty = [10.**k for k in range(int(math.ceil(min(p, q))), int(math.floor(max(p, q))) + 1)] if logy and abs(q - p) >= 1 else tticks(min(yr), max(yr), yfmt, 6)
    for v in tx: X = float(fx(v)); c.line([(X, y0), (X, y1)], GRID, 1.5); c.text(X, y1 + 24, tlabel(v, xfmt, min(xr), max(xr)), 25, INK)
    for v in ty: Y = float(fy(v)); c.line([(x0, Y), (x1, Y)], GRID, 1.5); c.text(x0 - 12, Y, tlabel(v, yfmt, min(yr), max(yr)), 25, INK, 'rm')
    c.rect(x0, y0, x1, y1, None, edge=(109, 132, 181), w=2)
    if xl: c.text((x0 + x1)/2, y1 + 62, xl, 29, DIM)
    if yl: c.vtext(x0 - 118, (y0 + y1)/2, yl)
    return fx, fy
def _bar(c, x, y0, y1, lo, hi, label, cmap):
    from PIL import Image
    c.paste(Image.fromarray(colours(np.linspace(1, 0, 128)[:, None], cmap)), x, y0, 26, y1 - y0); c.rect(x, y0, x + 26, y1, None, edge=(109, 132, 181), w=2)
    for v in ticks(lo, hi, 5): c.text(x + 34, y1 - (v - lo)/((hi - lo) or 1)*(y1 - y0), tlabel(v, None, lo, hi), 23, INK, 'lm')
    if label: c.vtext(x + 126, (y0 + y1)/2, label, 26)


class _Vis(object):
    def __init__(s, v, k, art): s.v, s.k, s.art = v, k, art; s.setup()
    def setup(s): pass
    def key(s, u, t): return ('t', round(t*FPS))
class _Shot(_Vis):
    def setup(s):
        from PIL import Image
        v = s.v; s.im = Image.fromarray(v['img']); s.top = 58 if v['caption'] else 6; A = (BW, BH - s.top - 6); r = s.im.width/float(s.im.height); s.w, s.h = (A[0], A[0]/r) if A[0]/A[1] < r else (A[1]*r, A[1])
        f = v['focus']; s.f1 = (0., 0., 1., 1.)
        if f:                                                                        # the part to show, widened to the shape of the picture
            cx, cy, z = (f[0] + f[2])/2., (f[1] + f[3])/2., min(1., max(f[2] - f[0], f[3] - f[1])); x0, y0 = min(max(cx - z/2, 0), 1 - z), min(max(cy - z/2, 0), 1 - z); s.f1 = (x0, y0, x0 + z, y0 + z)
        elif min(s.im.size) > 500: s.f1 = (.012, .012, .988, .988)
    def key(s, u, t): return ('z', round(ease((t - .8)/3.2 if s.v['focus'] else u), 4), s.v['mark'] is not None and round(min(t, 5), 1))
    def draw(s, u, t):
        from PIL import Image
        v = s.v; e = ease((t - .8)/3.2 if v['focus'] else u); r = [a + (b - a)*e for a, b in zip((0, 0, 1, 1), s.f1)]; W, H = s.im.size; c = Canvas(s.k, ss=1); _title(c, v['caption']); x, y = (BW - s.w)/2, s.top + (BH - s.top - 6 - s.h)/2
        q = (int(round(s.w*s.k)), int(round(s.h*s.k))); p = s.im.resize(q, Image.BICUBIC if q[0] > W*(r[2] - r[0])*.8 else Image.BOX if q[0] < W*.4 else Image.BILINEAR, box=(r[0]*W, r[1]*H, r[2]*W, r[3]*H)) if q[0] >= W*(r[2] - r[0]) else s.im.resize(q, Image.LANCZOS, box=(r[0]*W, r[1]*H, r[2]*W, r[3]*H))
        c.rect(x - 3, y - 3, x + s.w + 3, y + s.h + 3, (90, 120, 175)); c.im.paste(p, (int(x*s.k), int(y*s.k)))
        if v['mark']:
            m = v['mark']; a = ease((t - 1.2)/.8); g = lambda i, z: (m[i] - r[i % 2])/(r[i % 2 + 2] - r[i % 2])*z
            if a > 0: c.rect(x + g(0, s.w), y + g(1, s.h), x + g(2, s.w), y + g(3, s.h), None, 255*a, ACC, 6 + 2*math.sin(min(t, 5)*3), 10)
        return c.done()
class _Line(_Vis):
    def setup(s):
        v = s.v; x = v['x']; fx = np.isfinite(x) & (x > 0 if v['logx'] else True); s.xr = (np.min(x[fx]), np.max(x[fx])) if fx.any() else (0, 1)
        if s.xr[0] == s.xr[1]: s.xr = (s.xr[0] - .5, s.xr[1] + .5)
        ys = np.concatenate([y[np.isfinite(y) & (y > 0 if v['logy'] else True)].ravel() for y, _ in v['ys']] + ([q[np.isfinite(q)] for q in v['band']] if v['band'] else [])); a, b = (ys.min(), ys.max()) if ys.size else (0, 1)
        if a == b: a, b = a - .5, b + .5
        s.yr = v['yrange'] or ((a/1.3, b*1.6) if v['logy'] else (a - .05*(b - a), b + (.16 if v['marks'] else .07)*(b - a)))
        c = Canvas(s.k); top = _title(c, v['caption']); s.box = (168, top + 14, BW - 40, BH - 92); s.fx, s.fy = _axes(c, s.box, s.xr, s.yr, v['xlabel'], v['ylabel'], v['xfmt'], None, v['logx'], v['logy']); L = [(n, COL[i % 6]) for i, (_, n) in enumerate(v['ys']) if n]; X = s.box[2] - 18
        s.legend = L; s.base = c.im; s.pts, s.cut = [], []; n = 1500
        for y, _ in v['ys']:
            k = np.isfinite(x) & np.isfinite(y)
            if v['logx']: k &= x > 0
            if v['logy']: k &= y > 0
            X, Y = x[k], y[k]; d, j = np.diff(X), np.diff(np.where(k)[0]); g = np.where((j > 3) & (d > 8*np.median(d)))[0] if len(d) > 8 and (d > 0).all() else []; s.cut.append([float(s.fx((X[i] + X[i + 1])/2)) for i in g[:400]])      # missing samples leave a gap in the line; evenly sparse ones do not
            if len(X) > 2*n and not v['dots']:                                       # many points: keep the lowest and highest of each step
                e = np.linspace(0, len(X), n + 1).astype(int); ix = sorted(set(q for p, r in zip(e, e[1:]) if r > p for q in (p + int(np.argmin(Y[p:r])), p + int(np.argmax(Y[p:r]))))); X, Y = X[ix], Y[ix]
            elif len(X) > 6000: q = np.linspace(0, len(X) - 1, 6000).astype(int); X, Y = X[q], Y[q]
            s.pts.append(np.c_[s.fx(X), np.clip(s.fy(Y), s.box[1], s.box[3])])
    def key(s, u, t): return ('l', round(min(u/.55, 1), 4), min(int(max(0, u - .55)/.06*5), 5*len(s.v['marks']) + 5))
    def draw(s, u, t):
        v = s.v; r = ease(u/.55); c = Canvas(s.k, base=s.base); lim = s.box[0] + r*(s.box[2] - s.box[0])
        if v['band']:
            k = np.isfinite(v['band'][0]) & np.isfinite(v['band'][1]); X = s.fx(v['x'][k]); q = X <= lim; p = list(zip(X[q], np.clip(s.fy(v['band'][0][k][q]), s.box[1], s.box[3]))) + list(zip(X[q], np.clip(s.fy(v['band'][1][k][q]), s.box[1], s.box[3])))[::-1]
            if len(p) > 3: c.poly(p, COL[0], 60)
        for X, n in v['vlines']:
            X = float(s.fx(X))
            if s.box[0] <= X <= lim: c.line([(X, s.box[1]), (X, s.box[3])], ACC, 2, 160); n and c.text(X + 8, s.box[1] + 22, n, 24, ACC, 'lm')
        for i, p in enumerate(s.pts):
            q = p[p[:, 0] <= lim + .01] if len(p) and p[0, 0] <= p[-1, 0] else p[:max(2, int(r*len(p)))]
            if v['dots']:
                for X, Y in q: c.circle(X, Y, 4.5 if len(p) < 1500 else 3, COL[i % 6], 220)
            elif len(q) > 1:
                if v['fill'] and i == 0: c.poly([(q[0, 0], s.box[3])] + list(map(tuple, q)) + [(q[-1, 0], s.box[3])], COL[0], 55)
                for e in np.split(q, np.searchsorted(q[:, 0], s.cut[i])) if s.cut[i] else [q]: len(e) > 1 and c.line(e, COL[i % 6], 4 if len(p) < 1200 else 2.4)
                r < 1 and c.glow(q[-1, 0], q[-1, 1], 16, COL[i % 6], 120)
        y = s.box[1] + 26
        for n, col in s.legend: w = c.width(n, 26); c.rect(s.box[2] - w - 78, y - 19, s.box[2] - 10, y + 19, BG, 190, r=6); c.line([(s.box[2] - w - 68, y), (s.box[2] - w - 34, y)], col, 6); c.text(s.box[2] - 20, y, n, 26, INK, 'rm'); y += 42
        for j, m in enumerate(v['marks']):
            a = ease((u - .56 - .06*j)/.06)
            if a <= 0: continue
            X, Y = float(s.fx(m[0])), float(np.clip(s.fy(m[1]), s.box[1], s.box[3])); c.circle(X, Y, 11, None, 255*a, ACC, 4); w = c.width(m[2], 27, True)/2 + 14; tx = min(max(X, s.box[0] + w), s.box[2] - w); ty = Y - 36 if Y - 60 > s.box[1] else Y + 38
            c.rect(tx - w, ty - 20, tx + w, ty + 20, BG, 215*a, r=8); c.text(tx, ty, m[2], 27, ACC, bold=True, a=255*a)
        return c.done()
class _Heat(_Vis):
    def setup(s):
        from PIL import Image
        v = s.v; s.lo, s.hi = limits(v['Z'], v['lim']); c = Canvas(s.k); top = _title(c, v['caption']); s.box = (168, top + 14, BW - 190, BH - 92); yr = v['yr'][::-1] if v['down'] else v['yr']
        s.fx, s.fy = _axes(c, s.box, v['xr'], yr, v['xlabel'], v['ylabel'], v['xfmt'], v['yfmt']); _bar(c, s.box[2] + 26, s.box[1] + 10, s.box[3] - 10, s.lo, s.hi, v['zlabel'], v['cmap']); s.base = c.im
        Z = v['Z'] if v['down'] else v['Z'][::-1]; s.im = Image.fromarray(colours((Z - s.lo)/(s.hi - s.lo), v['cmap'])); x0, y0, x1, y1 = s.box; q = c.k; s.im = s.im.resize((int((x1 - x0)*q), int((y1 - y0)*q)), Image.BILINEAR if Z.shape[1] > 200 else Image.NEAREST)
    def key(s, u, t): return ('h', round(min(u/.6, 1), 4))
    def draw(s, u, t):
        c = Canvas(s.k, base=s.base); r = ease(u/.6); h = max(1, int(s.im.height*r)); x0, y0, x1, y1 = s.box
        if s.v['down']: c.im.paste(s.im.crop((0, 0, s.im.width, h)), (int(x0*c.k), int(y0*c.k))); Y = y0 + r*(y1 - y0)
        else: c.im.paste(s.im.crop((0, s.im.height - h, s.im.width, s.im.height)), (int(x0*c.k), int(y0*c.k) + s.im.height - h)); Y = y1 - r*(y1 - y0)
        if r < 1: c.line([(x0, Y), (x1, Y)], ACC, 4)
        return c.done()
class _View(object):
    """turning view: box of size (a, b, h) -> units on the canvas"""
    def __init__(s, az, el, size, cx, cy, scale):
        a, e = math.radians(az), math.radians(el); s.m = np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a)*math.sin(e), math.cos(a)*math.sin(e), math.cos(e)], [math.sin(a)*math.cos(e), math.cos(a)*math.cos(e), -math.sin(e)]]); s.c = (cx, cy, scale); s.size = size
    def __call__(s, x, y, z):
        """x, y in -1..1, z in 0..1 -> (X, Y, depth)"""
        p = np.stack([np.asarray(x, float)*s.size[0], np.asarray(y, float)*s.size[1], np.asarray(z, float)*s.size[2] - s.size[2]*.45]); q = np.tensordot(s.m, p, 1); f = 1/(1 + q[2]*.11); return s.c[0] + q[0]*f*s.c[2], s.c[1] - q[1]*f*s.c[2], q[2]
def _view(v, u, size, caption):
    """the view at u, with one scale and place for the whole turn: the box, its numbers and the names of its axes stay inside the picture"""
    k = ('fit', tuple(v['spin']), v['el'], size)
    if k not in v:
        lo, hi = np.array([1e9, 1e9]), np.array([-1e9, -1e9])
        for a in np.linspace(v['spin'][0], v['spin'][1], 13):
            q = np.array([_View(a, v['el'], size, 0, 0, 1.)(*p)[:2] for p in [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (0, 1.1)] + [(x, y*1.10, 0) for x in (-1, 1) for y in (-1, 1)] + [(x*1.32, 0, 0) for x in (-1, 1)] + [(0, y*1.30, 0) for y in (-1, 1)]]); lo, hi = np.minimum(lo, q.min(0)), np.maximum(hi, q.max(0))
        top, W, H = 74 if caption else 20, BW - 440, BH - (74 if caption else 20) - 44; f = min(W/(hi[0] - lo[0]), H/(hi[1] - lo[1])); v[k] = (f, 120 + W/2 - f*(lo[0] + hi[0])/2, top + H/2 - f*(lo[1] + hi[1])/2)
    f, cx, cy = v[k]; return _View(v['spin'][0] + (v['spin'][1] - v['spin'][0])*u, v['el'], size, cx, cy, f)
def _frame3(c, V, v, xr, yr, zr, zfmt=None):
    """floor, back walls, numbers and names of the axes, on the sides that face away from the text"""
    P = lambda x, y, z: tuple(float(q) for q in V(x, y, z)[:2]); D = lambda x, y: float(V(x, y, .5)[2]); bx = 1 if D(1, 0) > D(-1, 0) else -1; by = 1 if D(0, 1) > D(0, -1) else -1
    c.poly([P(-1, -1, 0), P(1, -1, 0), P(1, 1, 0), P(-1, 1, 0)], (13, 32, 70)); c.poly([P(bx, -1, 0), P(bx, 1, 0), P(bx, 1, 1), P(bx, -1, 1)], (11, 28, 62)); c.poly([P(-1, by, 0), P(1, by, 0), P(1, by, 1), P(-1, by, 1)], (12, 30, 66))
    ax = lambda t, r: -1 + 2*(t - r[0])/((r[1] - r[0]) or 1)
    for t in tticks(min(xr), max(xr), v.get('xfmt'), 5): q = ax(t, xr); c.line([P(q, -1, 0), P(q, 1, 0)], GRID, 1.5); c.line([P(q, by, 0), P(q, by, 1)], GRID, 1.5); X, Y = P(q, -by*1.10, 0); c.text(X, Y + 12, tlabel(t, v.get('xfmt'), min(xr), max(xr)), 23, INK)
    for t in tticks(min(yr), max(yr), v.get('yfmt'), 5): q = ax(t, yr); c.line([P(-1, q, 0), P(1, q, 0)], GRID, 1.5); c.line([P(bx, q, 0), P(bx, q, 1)], GRID, 1.5); X, Y = P(-bx*1.09, q, 0); c.text(X, Y + 12, tlabel(t, v.get('yfmt'), min(yr), max(yr)), 23, INK)
    L = P(-bx, by, 0), P(bx, -by, 0); zx, zy = (-bx, by) if L[0][0] < L[1][0] else (bx, -by)
    for t in ticks(zr[0], zr[1], 4): q = (t - zr[0])/((zr[1] - zr[0]) or 1); c.line([P(bx, -1, q), P(bx, 1, q)], GRID, 1.5); c.line([P(-1, by, q), P(1, by, q)], GRID, 1.5); X, Y = P(zx, zy, q); c.text(X - 14, Y, tlabel(t, zfmt, *zr), 23, INK, 'rm')
    X, Y = P(0, -by*1.30, 0); c.text(X, Y + 22, v['xlabel'], 27, DIM, halo=True); X, Y = P(-bx*1.32, 0, 0); c.text(X, Y + 22, v['ylabel'], 27, DIM, halo=True); X, Y = P(zx, zy, 1.13); c.text(max(X, c.width(v['zlabel'], 27)/2 + 8), Y - 4, v['zlabel'], 27, DIM, halo=True)
class _Turning(_Vis):
    def key(s, u, t): return ('3', round(t*FPS)//2)
class _Surface(_Turning):
    def setup(s):
        v = s.v; Z = v['Z']; s.zr = limits(Z, v['zlim'], False) if v['zlim'] else limits(Z); C = v['C'] if v['C'] is not None else Z; s.lo, s.hi = limits(C, v['lim']); s.z = np.clip((Z - s.zr[0])/(s.zr[1] - s.zr[0]), 0, 1); ny, nx = Z.shape
        s.X, s.Y = np.meshgrid(np.linspace(-1, 1, nx), np.linspace(-1, 1, ny)); f = lambda A: (A[:-1, :-1] + A[1:, :-1] + A[:-1, 1:] + A[1:, 1:])/4; s.ok = np.isfinite(f(s.z)); s.col = colours((f(C) - s.lo)/(s.hi - s.lo), v['cmap']).astype(float)
        gy, gx = np.gradient(np.nan_to_num(s.z)*2.2, 2./max(1, ny - 1), 2./max(1, nx - 1)); s.sh = f(np.clip(.86 + .16*(-gx*.5 + gy*.35)/np.sqrt(1 + gx*gx + gy*gy)*1.6, .55, 1.12)); s.size = (1.5, 1.05, .82)
    def draw(s, u, t):
        v = s.v; c = Canvas(s.k); _title(c, v['caption']); V = _view(v, u, s.size, v['caption']); _frame3(c, V, v, v['xr'], v['yr'], s.zr); g = ease(t/2.2)
        X, Y, D = V(s.X, s.Y, np.nan_to_num(s.z)*g); q = np.stack([X, Y], -1)*c.k; d = (D[:-1, :-1] + D[1:, 1:]).ravel(); o = np.argsort(-d); ny, nx = s.z.shape; K = np.stack([q[:-1, :-1], q[:-1, 1:], q[1:, 1:], q[1:, :-1]], 2).reshape(-1, 8)[o].tolist(); co = np.clip(s.col*s.sh[..., None], 0, 255).astype(int).reshape(-1, 3)[o].tolist(); ok = s.ok.ravel()[o].tolist(); P = c.d.polygon
        for p, a, b in zip(K, co, ok):
            if b: P(p, fill=tuple(a))
        _bar(c, BW - 172, 150, BH - 150, s.lo, s.hi, v['clabel'] or (v['zlabel'] if v['C'] is None else ''), v['cmap']); return c.done()
class _Cloud(_Turning):
    def setup(s):
        v = s.v; r = [limits(v[q], None, False) for q in 'xyz']
        if v['equal']: h = max(b - a for a, b in r)/2; r = [((a + b)/2 - h, (a + b)/2 + h) for a, b in r]
        s.r = r; f = lambda q, a: (q - a[0])/(a[1] - a[0]); s.p = (2*f(v['x'], r[0]) - 1, 2*f(v['y'], r[1]) - 1, f(v['z'], r[2])); cc = v['c'] if v['c'] is not None else v['z']; s.lo, s.hi = limits(cc, v['lim']); s.col = colours((cc - s.lo)/(s.hi - s.lo), v['cmap']); s.size = (1.1, 1.1, 1.05) if v['equal'] else (1.45, 1.05, .9)
        s.o = None if v['t'] is None else (v['t'] - np.nanmin(v['t']))/(np.ptp(v['t']) or 1)
    def draw(s, u, t):
        v = s.v; c = Canvas(s.k); _title(c, v['caption']); V = _view(v, u, s.size, v['caption']); _frame3(c, V, v, *s.r); X, Y, D = V(*s.p); n = len(X); now = min(u/.8, 1.)
        k = np.ones(n, bool) if s.o is None else s.o <= now
        if s.o is None and t < 1.6: k = np.arange(n) % 97 < 97*ease(t/1.6)
        if v['joined']:
            ix = np.flatnonzero(k)
            for a, b in zip(ix, ix[1:]): c.line([(X[a], Y[a]), (X[b], Y[b])], s.col[b], 4)
            if len(ix) and now < 1: c.glow(X[ix[-1]], Y[ix[-1]], 20, ACC, 130)
        else:
            f = v['size']*(1 - .16*D); new = np.zeros(n) if s.o is None else np.clip(1 - (now - s.o)/.04, 0, 1)
            for i in np.argsort(-D):
                if k[i]: r = f[i]*(1 + 1.4*new[i]); c.circle(X[i], Y[i], max(1.2, r), s.col[i], 225)
        for q in v['star'] or []:
            g = [2*(q[i] - s.r[i][0])/(s.r[i][1] - s.r[i][0]) - 1 for i in range(2)] + [(q[2] - s.r[2][0])/(s.r[2][1] - s.r[2][0])]; x, y, _ = V(*g); c.glow(float(x), float(y), 18, ACC, 160); c.text(float(x) + 16, float(y) - 18, q[3], 26, ACC, 'lm', True, halo=True)
        if v['tlabels'] and s.o is not None: a, b = float(np.nanmin(v['t'])), float(np.nanmax(v['t'])); L = [w for q, w in v['tlabels'] if q <= a + now*(b - a) + 1e-9]; L and c.text(40, 90, L[-1], 40, ACC, 'lm', True)
        if v['c'] is not None or not v['joined']: _bar(c, BW - 172, 150, BH - 150, s.lo, s.hi, v['clabel'] or ('' if v['c'] is not None else v['zlabel']), v['cmap'])
        return c.done()
class _Bars(_Vis):
    def key(s, u, t): return ('b', round(min(t, 3.2)*FPS))
    def draw(s, u, t):
        v = s.v; V = v['v']; m, n = V.shape; hi = np.nanmax(V + (np.nan_to_num(v['err']) if v['err'] is not None else 0)); lo = min(0., np.nanmin(V)); hi = max(hi, v['hline'][0] if v['hline'] else hi); hi = hi if hi > lo else lo + 1; c = Canvas(s.k); top = _title(c, v['caption']); box = (168, top + 14 + (44 if v['series'] else 0), BW - 40, BH - 92)
        fx, fy = _axes(c, box, (0, n), (lo*1.08, hi*1.14), '', v['ylabel'], lambda q: ''); w = (box[2] - box[0])/float(n); b = w*.74/m
        for i in range(n):
            size = c.fit(v['names'][i], 27, w - 8); c.text(box[0] + w*(i + .5), box[3] + 30, v['names'][i], size, INK)
            for j in range(m):
                g = ease((t - .3 - 1.2*i/n)/.9); x = box[0] + w*(i + .13) + b*j; y = V[j, i]*g
                if not np.isfinite(y): continue
                c.rect(x + 2, min(float(fy(y)), float(fy(0))), x + b - 2, max(float(fy(y)), float(fy(0))), COL[j % 6] if m > 1 else COL[0])
                if v['err'] is not None and g > .98 and np.isfinite(v['err'][j, i]): e = v['err'][j, i]; X = x + b/2; c.line([(X, float(fy(V[j, i] - e))), (X, float(fy(V[j, i] + e)))], INK, 3)
                if g > .98 and b > 34: c.text(x + b/2 + (24 if v['err'] is not None else 0), float(fy(max(y, 0))) - 18, v['fmt'].format(V[j, i]), min(26, b*.42), INK, halo=True)
        x = box[0]
        for j, q in enumerate(v['series'] or []): c.rect(x, top + 14, x + 30, top + 42, COL[j % 6]); c.text(x + 40, top + 28, q, 27, INK, 'lm'); x += c.width(q, 27) + 90
        if v['hline']: y = float(fy(v['hline'][0])); c.line([(box[0], y), (box[2], y)], ACC, 3); w = c.width(v['hline'][1], 26); c.rect(box[0] + 8, y - 42, box[0] + w + 28, y - 6, BG, 200, r=6); c.text(box[0] + 18, y - 24, v['hline'][1], 26, ACC, 'lm')
        return c.done()
class _Facts(_Vis):
    def key(s, u, t): return ('f', round(min(t, .8 + .45*len(s.v['items']))*FPS))
    def draw(s, u, t):
        L = s.v['items']; n = len(L); cols = n if n <= 3 else (n + 1)//2; rows = 1 if n <= 3 else 2; c = Canvas(s.k); top = _title(c, s.v['caption']) + 20; w = min(620, (BW - 40*(cols + 1))/cols); h = min(400, (BH - top - 40 - 30*(rows - 1))/rows); x0 = (BW - cols*w - 40*(cols - 1))/2; y0 = top + (BH - top - rows*h - 30*(rows - 1))/2
        for i, (a, b) in enumerate(L):
            q = ease((t - .2 - .45*i)/.6)
            if q <= 0: continue
            x, y = x0 + (i % cols)*(w + 40), y0 + (i//cols)*(h + 30) + 24*(1 - q); c.rect(x, y, x + w, y + h, PANEL, 255*q, ACC, 3, 22); size = c.fit(a, 78, w - 50, True); c.text(x + w/2, y + h*.36, a, size, ACC, bold=True, a=255*q)
            for j, l in enumerate(c.wrap(b, 31, w - 56)): c.text(x + w/2, y + h*.63 + 38*j, l, 31, INK, a=255*q)
        return c.done()
class _Cards(_Vis):
    def key(s, u, t): return ('c', round(min(t, 1. + .6*len(s.v['items']))*FPS))
    def draw(s, u, t):
        L = s.v['items']; n = len(L); c = Canvas(s.k); top = _title(c, s.v['caption']) + 24; w = min(600, (BW - 36*(n + 1))/n); x0 = (BW - n*w - 36*(n - 1))/2; h = min(BH - top - 40, max(150 + 46*len(c.wrap(a, 38, w - 40, True)) + sum(len(c.wrap(p, 30, w - 50))*37.5 + 16 for p in b) for a, b in L)); top += max(0, (BH - top - 40 - h)*.4)
        for i, (a, b) in enumerate(L):
            q = ease((t - .2 - .6*i)/.7)
            if q <= 0: continue
            x, y = x0 + i*(w + 36), top + 24*(1 - q); c.rect(x, y, x + w, y + h, PANEL, 255*q, ACC, 3, 22); Y = y + 56
            for l in c.wrap(a, 38, w - 40, True): c.text(x + w/2, Y, l, 38, ACC, bold=True, a=255*q); Y += 46
            Y += 16; size = 30
            while size > 20 and Y + sum(len(c.wrap(p, size, w - 50))*size*1.25 + 16 for p in b) > y + h - 20: size -= 1
            for p in b:
                for l in c.wrap(p, size, w - 50): c.text(x + w/2, Y, l, size, INK, a=255*q); Y += size*1.25
                Y += 16
        return c.done()
class _Art(_Vis):
    def draw(s, u, t):
        c = Canvas(s.k); f = getattr(s.art, 'art_' + s.v['name']); f(_here(), c, u, t, s.v['data']); _title(c, s.v['caption']); return c.done()
_KIND = dict(shot=_Shot, line=_Line, heat=_Heat, surface=_Surface, cloud=_Cloud, bars=_Bars, facts=_Facts, cards=_Cards, art=_Art)


class Painter(object):
    """draws whole frames of the film; a frame that looks like the one before is not drawn again"""
    def __init__(s, job, tt, size, art=None):
        s.job, s.tt, s.W, s.H, s.k, s.art = job, tt, size[0], size[1], size[0]/float(W0), art; s.vis = {}; s.memo = {}
    def visual(s, i, j):
        if (i, j) not in s.vis:
            for q in [q for q in s.vis if q[0] < i - 1 or (q[0] == i and q[1] < j - 1)]: del s.vis[q]
            v = s.tt['scenes'][i]['seg'][j][1]
            try: s.vis[i, j] = _KIND[v['kind']](v, s.k, s.art) if v else None
            except Exception as e: print('picture %d.%d left out: %s' % (i + 1, j + 1, e)); traceback.print_exc(); s.vis[i, j] = None
        return s.vis[i, j]
    def body(s, i, j, t):
        """(key, function that draws) of the picture area at time t"""
        seg = s.tt['scenes'][i]['seg']; a = seg[j][0]; b = seg[j + 1][0] if j + 1 < len(seg) else s.tt['scenes'][i]['t1']; u = min(max((t - a)/max(b - a, .1), 0), 1); v = s.visual(i, j)
        if v is None: return ('none',), lambda: Canvas(s.k, ss=1).done()
        def f():
            try: return v.draw(u, t - a)
            except Exception as e:
                if (i, j) not in s.memo: s.memo[i, j] = 1; print('picture %d.%d: %s' % (i + 1, j + 1, e)); traceback.print_exc()
                return Canvas(s.k, ss=1).done()
        return (i, j) + tuple(v.key(u, t - a)), f
    def plain(s, i, t):
        """key and drawing function of scene i at time t, without captions"""
        from PIL import Image
        sc = s.tt['scenes'][i]; seg = sc['seg']; card = ease((t - sc['t0'] - .2)/.9) if sc['card'] else 1.
        if sc['card']: t = min(t, sc['t0'] + 1.6)                                    # behind the words of a card the picture stands still
        j = max(q for q in range(len(seg)) if q == 0 or seg[q][0] <= t); k1, f1 = s.body(i, j, t); a = (t - seg[j][0])/.4 if j else 1.
        k0, f0 = s.body(i, j - 1, seg[j][0]) if a < 1 else (None, None)
        def f():
            im = f1()
            if a < 1: im = Image.blend(f0(), im, ease(a))
            fr = Image.new('RGB', (s.W, s.H), BG); fr.paste(im, (int(round(BOX[0]*s.k)), int(round(BOX[1]*s.k))))
            if sc['card']: return Image.blend(fr, s.once(('card', i), lambda: s.card(sc, fr)), card)
            h = s.once(('head', i), lambda: s.head(sc)); fr.paste(h, (0, 0)); return fr
        return (i, k1, None if a >= 1 else round(a, 2), round(card, 3)), f
    def once(s, k, f):
        if k not in s.memo:
            if len(s.memo) > 40: s.memo = {q: v for q, v in s.memo.items() if isinstance(v, int)}
            s.memo[k] = f()
        return s.memo[k]
    def card(s, sc, fr):
        """the title or closing card, over the darkened picture"""
        c = Canvas(s.k, W0, H0, ss=1, base=fr); J = s.job; c.rect(0, 0, W0, H0, BG, 222); y = 400; size = c.fit(J['name'], 96, 1560, True); c.text(W0/2, y, J['name'], size, INK, bold=True)
        if sc['card'] == 'title':
            c.text(W0/2, y + 104, J['subtitle'], c.fit(J['subtitle'], 46, 1700), ACC); c.text(W0/2, y + 176, '%s   ·   Lichfield Radio Observatory' % J['version'], 34, INK, a=215); J.get('when') and c.text(W0/2, y + 236, J['when'], 30, DIM)
        else:
            c.text(W0/2, y + 92, 'Lichfield Radio Observatory   ·   www.astronomy.me.uk', 40, ACC); Y = y + 158
            for x in (['Amateur-produced BETA software: no guarantees, use at your own risk. Check results before you rely on them.', 'Problems and feedback: contact@astronomy.me.uk'] + ([J['credits']] if J.get('credits') else []) +
                      ['Synthesised voices%s   ·   made with LRO Film Maker %s' % (': %s and %s' % tuple(s.tt['voices']) if s.tt['voices'] else '', VERSION)]):
                for l in c.wrap(x, 27, 1640): c.text(W0/2, Y, l, 27, INK, a=215); Y += 37
        return c.im
    def head(s, sc):
        """the strip with the title of the scene and the kind of picture"""
        c = Canvas(s.k, W0, 108, ss=2); nm, col = BADGES[sc['badge'][0]]; tx = sc['badge'][1]; ts = c.fit(tx, 22, 520); w = max(c.width(nm, 28, True), c.width(tx, ts)) + 44; x = W0 - 36 - w; size = c.fit(sc['title'], 38, x - 36 - 100, True)
        c.rect(36, 22, 92 + c.width(sc['title'], size, True), 92, PANEL, edge=ACC, w=3, r=35); c.text(64, 57, sc['title'], size, INK, 'lm', True); c.rect(x, 16, W0 - 36, 98, col, edge=(255, 255, 255), w=2, r=16); c.text(x + w/2, 41, nm, 28, (255, 255, 255), bold=True); c.text(x + w/2, 76, tx, ts, (255, 255, 255)); return c.done()
    def frame(s, t, last=None):
        """returns (key, RGB bytes or None if it looks like 'last')"""
        from PIL import Image
        S = s.tt['scenes']; i = max(q for q in range(len(S)) if q == 0 or S[q]['t0'] <= t); a = (t - S[i]['t0'])/.45 if i else 1.; k, f = s.plain(i, t); g = s.plain(i - 1, S[i]['t0'] - .001) if a < 1 else None
        cap = next((q for q in s.tt['caps'] if q[0] - .05 <= t < q[1] + .2), None) if s.job.get('captions', True) else None; end = ease((s.tt['total'] - t)/1.1); key = (k, None if a >= 1 else round(a, 2), cap and cap[:2], round(end, 2))
        if key == last: return key, None
        fr = f() if g is None else Image.blend(g[1](), f(), ease(a))
        if cap: s.caption(fr, cap)
        if end < 1: fr = Image.blend(Image.new('RGB', fr.size, BG), fr, end)
        return key, fr
    def caption(s, fr, cap):
        from PIL import Image
        def f():
            c = Canvas(s.k, ss=2); L = c.wrap(cap[2], 36, 1560); h = 46*len(L) + 22; m = max(c.width(l, 36) for l in L); c = Canvas(s.k, m + 68, h, bg=(0, 0, 0)); c.rect(0, 8, 7, h - 8, WHO[cap[3]])
            for j, l in enumerate(L): c.text(m/2 + 34, 34 + 46*j, l, 36, (255, 255, 255))
            g = Canvas(s.k, m + 68, h, bg=(0, 0, 0)); g.rect(0, 0, m + 68, h, (200, 200, 200), r=14); return c.done(), g.done().convert('L')
        im, al = s.once(('cap', cap[:2]), f); fr.paste(im, (int(round(s.W/2 - im.width/2)), int(round(996*s.k - im.height/2))), al)


# ============================================================================================ the film file
def find_ffmpeg():
    p = os.path.dirname(sys.executable)
    for c in (shutil.which('ffmpeg'), os.path.join(p, 'ffmpeg.exe'), os.path.join(p, 'Library', 'bin', 'ffmpeg.exe'), os.path.join(sys.prefix, 'Library', 'bin', 'ffmpeg.exe'), os.path.join(sys.prefix, 'bin', 'ffmpeg')):
        if c and os.path.isfile(c): return c
    try: import imageio_ffmpeg; return imageio_ffmpeg.get_ffmpeg_exe()
    except Exception: return None
class Avi(object):
    """A film file written with Pillow alone: each frame a JPEG picture, the sound uncompressed. A frame like the one before takes no room."""
    def __init__(s, path, W, H, fps, rate):
        s.f = open(path, 'wb'); s.W, s.H, s.fps, s.rate, s.ix, s.n, s.big = W, H, fps, rate, [], 0, 0; s.na = 0; s.f.write(s.header(0, 0, 0)); s.start = s.f.tell() - 4
    def header(s, riff, movi, na):
        ck = lambda i, d: i + struct.pack('<I', len(d)) + d; vh = ck(b'strh', b'vidsMJPG' + struct.pack('<IHHIIIIIIIIhhhh', 0, 0, 0, 0, 1, s.fps, 0, s.n, s.big, 0xffffffff, 0, 0, 0, s.W, s.H)); vf = ck(b'strf', struct.pack('<IiiHH4sIiiII', 40, s.W, s.H, 1, 24, b'MJPG', s.W*s.H*3, 0, 0, 0, 0))
        ah = ck(b'strh', b'auds\0\0\0\0' + struct.pack('<IHHIIIIIIIIhhhh', 0, 0, 0, 0, 2, s.rate*2, 0, na, s.rate, 0xffffffff, 2, 0, 0, 0, 0)); af = ck(b'strf', struct.pack('<HHIIHHH', 1, 1, s.rate, s.rate*2, 2, 16, 0))
        h = ck(b'avih', struct.pack('<14I', 1000000//s.fps, 0, 0, 0x10 | 0x100, s.n, 0, 2, s.big, s.W, s.H, 0, 0, 0, 0)); L = lambda k, d: ck(b'LIST', k + d); return b'RIFF' + struct.pack('<I', riff) + b'AVI ' + L(b'hdrl', h + L(b'strl', vh + vf) + L(b'strl', ah + af)) + b'LIST' + struct.pack('<I', movi) + b'movi'
    def put(s, tag, d, key=0): s.ix.append((tag, key, s.f.tell() - s.start, len(d))); s.f.write(tag + struct.pack('<I', len(d)) + d + (b'\0' if len(d) & 1 else b''))
    def add(s, jpg, pcm):
        s.put(b'00dc', jpg or b'', 0x10 if jpg else 0); s.n += 1; s.big = max(s.big, len(jpg or b'')); s.put(b'01wb', pcm, 0x10); s.na += len(pcm)//2
        if s.f.tell() > 2000000000: raise RuntimeError('the film is too long for this file type: install ffmpeg, or choose a shorter film')
    def close(s):
        e = s.f.tell(); d = b''.join(t + struct.pack('<III', k, o, n) for t, k, o, n in s.ix); s.f.write(b'idx1' + struct.pack('<I', len(d)) + d); z = s.f.tell(); s.f.seek(0); s.f.write(s.header(z - 8, e - s.start, s.na)); s.f.close()
_TR = r"""param([string]$In, [string]$Out, [int]$W, [int]$H)
$ErrorActionPreference = 'Stop'; Add-Type -AssemblyName System.Runtime.WindowsRuntime
$null = [Windows.Storage.StorageFile, Windows.Storage, ContentType = WindowsRuntime]; $null = [Windows.Media.Transcoding.MediaTranscoder, Windows.Media.Transcoding, ContentType = WindowsRuntime]; $null = [Windows.Media.MediaProperties.MediaEncodingProfile, Windows.Media.MediaProperties, ContentType = WindowsRuntime]
$m = [System.WindowsRuntimeSystemExtensions].GetMethods() | Where-Object { $_.Name -eq 'AsTask' -and $_.GetParameters().Count -eq 1 }
$op = ($m | Where-Object { $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation`1' })[0]; $ap = ($m | Where-Object { $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncActionWithProgress`1' })[0]
function Await($o, [Type]$t) { $k = $op.MakeGenericMethod($t).Invoke($null, @($o)); $k.Wait() | Out-Null; $k.Result }
$a = Await ([Windows.Storage.StorageFile]::GetFileFromPathAsync($In)) ([Windows.Storage.StorageFile]); $d = Await ([Windows.Storage.StorageFolder]::GetFolderFromPathAsync((Split-Path $Out))) ([Windows.Storage.StorageFolder])
$b = Await ($d.CreateFileAsync((Split-Path $Out -Leaf), [Windows.Storage.CreationCollisionOption]::ReplaceExisting)) ([Windows.Storage.StorageFile])
$p = [Windows.Media.MediaProperties.MediaEncodingProfile]::CreateMp4([Windows.Media.MediaProperties.VideoEncodingQuality]::HD1080p); $p.Video.Width = $W; $p.Video.Height = $H; $p.Video.Bitrate = [uint32]($W * $H * 3); $p.Video.FrameRate.Numerator = 25; $p.Video.FrameRate.Denominator = 1
$t = New-Object Windows.Media.Transcoding.MediaTranscoder; $r = Await ($t.PrepareFileTranscodeAsync($a, $b, $p)) ([Windows.Media.Transcoding.PrepareTranscodeResult])
if (-not $r.CanTranscode) { throw "cannot transcode: $($r.FailureReason)" }
$k = $ap.MakeGenericMethod([double]).Invoke($null, @($r.TranscodeAsync())); $k.Wait() | Out-Null
"""
def _windows_mp4(avi, out, W, H):
    if os.name != 'nt': return False
    f = os.path.join(os.path.dirname(avi), 'mp4.ps1'); open(f, 'w', encoding='utf-8-sig').write(_TR); ps = os.path.join(os.environ.get('SystemRoot', r'C:\Windows'), 'System32', 'WindowsPowerShell', 'v1.0', 'powershell.exe'); tmp = os.path.join(os.path.dirname(avi), 'film.mp4')
    try: r = subprocess.run([ps, '-NoProfile', '-ExecutionPolicy', 'Bypass', '-File', f, '-In', avi, '-Out', tmp, '-W', str(W), '-H', str(H)], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=5400, **_NOWIN)
    except Exception as e: print(e); return False
    if r.returncode or not os.path.isfile(tmp) or os.path.getsize(tmp) < 10000: print('Windows encoder: ' + r.stderr[-500:]); return False
    shutil.move(tmp, out); return True
def write_srt(caps, path):
    z = lambda t: '%02d:%02d:%02d,%03d' % (t//3600, t//60 % 60, t % 60, t*1000 % 1000)
    with open(path, 'w', encoding='utf-8') as f: f.write(''.join('%d\n%s --> %s\n%s\n\n' % (i + 1, z(a), z(b), x) for i, (a, b, x, _) in enumerate(caps)))
def draw_piece(job, tt, work, i, a, b, art=None, tick=lambda g: None):
    """frames a to b (not included) -> piece<i>.mp4 (with ffmpeg) or piece<i>.jpg (JPEG pictures one after another, each with its length)"""
    import io
    W, H = job['size']; P = Painter(job, tt, (W, H), art); last, raw = None, b''
    if job['ffmpeg']:
        err = open(os.path.join(work, 'ffmpeg%d.txt' % i), 'wb')
        p = subprocess.Popen([job['ffmpeg'], '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'rgb24', '-s', '%dx%d' % (W, H), '-r', str(FPS), '-i', '-', '-c:v', 'libx264', '-preset', 'veryfast', '-crf', '20', '-threads', '2', '-pix_fmt', 'yuv420p', os.path.join(work, 'piece%d.mp4' % i)], stdin=subprocess.PIPE, stderr=err, **_NOWIN)
        try:
            for g in range(a, b):
                last, fr = P.frame(g/float(FPS), last)
                if fr is not None: raw = fr.tobytes()
                p.stdin.write(raw); g % 5 or tick(g - a)
            p.stdin.close()
            if p.wait(): raise OSError()
        except OSError: raise RuntimeError('ffmpeg: ' + open(err.name, errors='replace').read()[-500:])
        finally: p.poll() is None and p.kill()
    else:
        with open(os.path.join(work, 'piece%d.jpg' % i), 'wb') as f:
            for g in range(a, b):
                last, fr = P.frame(g/float(FPS), last); q = io.BytesIO(); fr is not None and fr.save(q, 'JPEG', quality=88); q = q.getvalue(); f.write(struct.pack('<I', len(q)) + q); g % 5 or tick(g - a)
    tick(b - a)
def make_film(job, work, art=None, log=print, progress=lambda p, t: None, stop=lambda: False):
    """job (from gather) -> the film. Returns dict(path, srt, seconds, voices)"""
    W, H = job['size']; out = job['out']; tt = timetable(job['scenes'], job['minutes'] and job['minutes']*60., work, log, progress); rate, total = tt['rate'], tt['total']; n = int(math.ceil(total*FPS)); snd = tt.pop('audio')
    if job.get('music'):
        k = rate//2; loud = (np.convolve((np.abs(snd[::200]) > .012).astype(np.float32), np.ones(max(1, k//200)), 'same') > .5).astype(np.float32); soft = np.convolve(loud, np.ones(max(1, 2*k//200))/max(1, 2*k//200), 'same')
        for a in range(0, len(snd), rate*30): b = min(len(snd), a + rate*30); e = np.interp(np.arange(a, b)/200., np.arange(len(soft)), soft); t = np.arange(a, b)/rate; snd[a:b] += _pad(b - a, rate, a)*(.055 - .032*e)*np.clip(t/3, 0, 1)*np.clip((total - t)/3.5, 0, 1)
    pcm = (np.clip(snd, -1, 1)*32767).astype('<i2'); wav = os.path.join(work, 'sound.wav'); ff = job['ffmpeg'] = None if job.get('no_ffmpeg') else find_ffmpeg(); ff or log('ffmpeg is not installed: using the slower built-in way.')
    with wave.open(wav, 'wb') as w: w.setnchannels(1); w.setsampwidth(2); w.setframerate(rate); w.writeframes(pcm.tobytes())
    me = os.path.join(work, 'lro_film.py'); m = max(1, min(3, (os.cpu_count() or 2)//2, n//200)) if os.path.isfile(me) else 1; m = job.get('pieces') or m; cut = np.linspace(0, n, m + 1).astype(int); far = [0]*m; t_ = time.time()
    def show():
        if stop(): raise KeyboardInterrupt('stopped')
        g = sum(far); e = time.time() - t_; progress(15 + 80.*g/n, 'drawing the pictures: %d%%%s' % (100*g/n, ', about %s left' % span(max(5, 5*round(e/g*(n - g)/5))) if g > 200 and e > 8 else ''))
    if m == 1:
        def tick(g): far[0] = int(g); show()
        draw_piece(job, tt, work, 0, 0, n, art, tick)
    else:
        with open(os.path.join(work, 'draw.pkl'), 'wb') as f: pickle.dump((dict(job, scenes=None), tt), f, 4)
        P = [subprocess.Popen([sys.executable, '-u', me, '--piece', work, str(i), str(cut[i]), str(cut[i + 1])], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, encoding='utf-8', errors='replace', **_NOWIN) for i in range(m)]; bad = []
        def read(i):
            for l in P[i].stdout:
                if l.startswith('@G '): far[i] = int(l[3:])
                elif l.strip(): bad.append(l.rstrip()); log(l.rstrip())
        T = [threading.Thread(target=read, args=(i,), daemon=True) for i in range(m)]; [q.start() for q in T]
        try:
            while any(p.poll() is None for p in P):
                time.sleep(.3); show()
                if any(p.poll() for p in P): break
            [q.join(5) for q in T]
            if any(p.poll() for p in P): raise RuntimeError('drawing the pictures failed: ' + ' / '.join(bad[-3:]))
        finally: [p.kill() for p in P if p.poll() is None]; [p.wait() for p in P]
    progress(96, 'joining picture and sound')
    if ff:
        with open(os.path.join(work, 'list.txt'), 'w') as f: f.write(''.join("file 'piece%d.mp4'\n" % i for i in range(m)))
        tmp = os.path.join(work, 'film.mp4'); q = subprocess.run([ff, '-y', '-loglevel', 'error', '-f', 'concat', '-i', 'list.txt', '-i', wav, '-map', '0:v', '-map', '1:a', '-c:v', 'copy', '-c:a', 'aac', '-b:a', '128k', '-movflags', '+faststart',
             '-metadata', 'title=%s - %s' % (job['name'], job['subtitle']), '-metadata', 'comment=Made with %s %s, LRO Film Maker %s. Amateur-produced BETA, no guarantees. Synthesised voices.' % (job['name'], job['version'], VERSION), tmp], cwd=work, stdin=subprocess.DEVNULL, capture_output=True, text=True, **_NOWIN)
        if q.returncode: raise RuntimeError('ffmpeg: ' + q.stderr[-500:])
        shutil.move(tmp, out)
    else:
        tmp = os.path.join(work, 'film.avi'); avi = Avi(tmp, W, H, FPS, rate); g = 0
        for i in range(m):
            with open(os.path.join(work, 'piece%d.jpg' % i), 'rb') as f:
                while True:
                    k = f.read(4)
                    if len(k) < 4: break
                    avi.add(f.read(struct.unpack('<I', k)[0]), pcm[int(g*rate/FPS):int((g + 1)*rate/FPS)].tobytes()); g += 1
        avi.close(); progress(97, 'Windows is making the .mp4 file' if os.name == 'nt' else 'finishing')
        if not _windows_mp4(tmp, out, W, H): out = os.path.splitext(out)[0] + '.avi'; shutil.move(tmp, out)
    srt = os.path.splitext(out)[0] + '.srt'; write_srt(tt['caps'], srt); progress(100, 'finished'); return dict(path=out, srt=srt, seconds=total, voices=tt['voices'])


# ============================================================================================ from a pack to a job
def gather(win, pack, kind, minutes=5, out=None, size=(1280, 720), captions=True, music=True, log=print, pictures=True):
    """runs in the program's own thread: reads the pack, measures the data and takes the pictures. pictures=False: the words only"""
    P = pack; me = _Me(); must = lambda s, c: dict(s, must=True, card=c); T = P['tour'](win) if callable(P['tour']) else list(P['tour']); R = []
    if kind != 'tour':
        if not P.get('results'): raise NoData('This program has no results to show.')
        R = [s for s in (P['results'](win) if callable(P['results']) else P['results']) if s]
        if not R: raise NoData(P.get('hint') or 'Load some data first.')
    o, e = P.get('opening', {}), P.get('closing', {}); first = lambda L: next((s['show'] for s in L if s['show'] and s['show']['kind'] not in ('cards', 'facts')), None); S = {'tour': T, 'results': R, 'both': T + R}[kind]
    op = o.get(kind) or o.get('tour') or [(1, 'This is %s, from Lichfield Radio Observatory.' % P['name'])]; cl = e.get(kind) or e.get('tour') or [(1, '%s is amateur-made software, and always a beta. Check what it tells you before you rely on it. Thank you for watching.' % P['name'])]
    a = scene('', ('PROG', ''), P.get('title_picture') or first(S), op); z = scene('', ('PROG', ''), P.get('end_picture') or first(S[::-1]), cl)
    if kind == 'both':                                                               # half the time for each part
        lim = None if minutes is None else minutes*60. - _cost(a, range(len(op))) - _cost(z, range(len(cl))) - LEAD - TAIL
        if lim is not None:
            ct, cr = choose(T, None)[1], choose(R, None)[1]; h = lim/2.; bt, br = (h, h) if min(ct, cr) >= h else (ct, lim - ct) if ct < cr else (lim - cr, cr)
            def cut(L, b): p, _ = choose(L, b*1.06 + LEAD + TAIL); return [dict(s, say=_keep(s['say'], q)) for s, q in zip(L, p) if q]
            T, R = cut(T, bt), cut(R, br)
        br = P.get('bridge') or [(1, 'So much for the program. Now for the data itself.')]
        if R: R[0] = dict(R[0], say=[tuple(br[0][:2])] + list(R[0]['say']))
        S = T + R
    S = [must(a, 'title')] + S + [must(z, 'end')]; pick, est = choose(S, None if minutes is None else minutes*60*1.06); full = choose(S, None)[1]
    if pictures:
        live = any(p and p['kind'] == 'live' for s in S for p in [s['show']] + [x[2] for x in s['say'] if len(x) > 2]); small = _roomy(win) if live else lambda: None
        try:
            live and _settle(win)
            for s, js in zip(S, pick):                                               # a picture for every line that may be used
                if js or s.get('must'):
                    s['show'] = _resolve(s['show'], win, log); s['say'] = [x if len(x) < 3 or j not in js else (x[0], x[1], _resolve(x[2], win, log)) for j, x in enumerate(s['say'])]
        finally: small()
    for s, js in zip(S, pick): s['say'] = [x if len(x) < 3 or (x[2] and x[2]['kind'] != 'live') else x[:2] for x in s['say']]; s['show'] = s['show'] if not s['show'] or s['show']['kind'] != 'live' else None
    for s, js in zip(S, pick):                                                       # the job need not carry the pictures of unused lines
        s['say'] = [x if j in js else x[:2] for j, x in enumerate(s['say'])]
    sub = {'tour': P.get('tagline') or 'A tour of the program', 'results': 'Results from the loaded data', 'both': 'The program, and its results'}[kind]
    return dict(name=P['name'], version=P['version'], subtitle=(P.get('subtitles') or {}).get(kind, sub), when='Film made on %s' % day(time.time() - time.altzone if time.localtime().tm_isdst else time.time() - time.timezone), credits=P.get('credits', ''), kind=kind, scenes=S, pick=pick, est=est, full=full, minutes=minutes, out=out, size=tuple(size), captions=captions, music=music)
def _keep(say, js):
    out = []
    for j in js: out.append(say[j])
    return out
class _Me(object): pass
def words(job):
    """the words of a job as text, scene by scene"""
    out = ['%s %s - %s' % (job['name'], job['version'], job['subtitle']), 'About %s.' % span(job['est']), '']; T = _turns(job['scenes'], job['pick']); last = None; who = None
    for s, j, w, q in T:
        if s is not last: out += ['', '[%s]' % (s['title'] or ('Title' if s.get('card') == 'title' else 'Closing card'))]; last = s; who = None
        if w != who: out.append(('Female voice: ' if w == 'f' else 'Male voice: ') + q); who = w
        else: out[-1] += ' ' + q
    return '\n'.join(out)
def sheet(job, path, size=(1280, 720), art=None, at=(.35, .9), cols=4):
    """for checking: pictures of every part of the film in one image, without voices. Returns the number of pictures"""
    from PIL import Image
    S, t = [], 0.; caps = []
    for s, js in zip(job['scenes'], job['pick']):
        if not js: continue
        seg, t0 = ([(t, s['show'])] if s['show'] else []), t
        for j in js:
            x = s['say'][j]; d = seconds(x[1]); q = x[1].lstrip('+')
            if len(x) > 2: seg = seg[:-1] if seg and t - seg[-1][0] < 1.2 else seg; seg.append((t0 if not seg else t, x[2]))
            for c in sentences(q): e = seconds(c); caps += _captions(c, t, t + e, 'f'); t += e
        S.append(dict(title=s['title'], badge=s['badge'], card=s.get('card'), t0=t0, t1=t + .8, seg=seg or [(t0, None)])); t += .8
    P = Painter(job, dict(scenes=S, caps=caps, total=t + 9, voices=('female', 'male')), size, art); T = [a + (b - a)*q for s in S for a, b in zip([g[0] for g in s['seg']], [g[0] for g in s['seg']][1:] + [s['t1']]) for q in at]; w, h = size[0]//2, size[1]//2; rows = -(-len(T)//cols); im = Image.new('RGB', (cols*w, rows*h))
    for i, x in enumerate(T): im.paste(P.frame(x)[1].resize((w, h), Image.LANCZOS), (i % cols*w, i//cols*h))
    im.save(path); return len(T)
def _load(source, name):
    import types
    m = types.ModuleType(name); m.__dict__['_SOURCE'] = source; exec(compile(source, name + '.py', 'exec'), m.__dict__); return m
def _source(m):
    """the text of a module: its own copy, or its file"""
    if m is None: return ''
    d = m if isinstance(m, dict) else m.__dict__
    if d.get('_SOURCE'): return d['_SOURCE']
    f = d.get('__file__')
    if f and os.path.isfile(f) and f.endswith('.py'):
        s = open(f, encoding='utf-8').read()
        if m is not globals() or 'def make_film(' in s: return s
    return ''


# ============================================================================================ the worker process
class Run(object):
    """one film being made: starts the second process and reports how far it is"""
    def __init__(s, job, pack_source='', here=None):
        s.work = tempfile.mkdtemp(prefix='lro_film_'); s.pct, s.text, s.result, s.error, s.notes, s.over = 0., 'starting', None, None, [], False; s.stopfile = os.path.join(s.work, 'stop'); src = _source(globals() if here is None else here); s.p = None
        exe = sys.executable; exe = exe if exe and 'python' in os.path.basename(exe).lower() else None
        if exe and src:
            with open(os.path.join(s.work, 'job.pkl'), 'wb') as f: pickle.dump(job, f, 4)
            for n, t in (('lro_film.py', src), ('film_art.py', pack_source)): open(os.path.join(s.work, n), 'w', encoding='utf-8').write(t)
            env = dict(os.environ, PYTHONIOENCODING='utf-8', PYTHONDONTWRITEBYTECODE='1'); q = os.path.join(os.path.dirname(exe), 'python.exe'); exe = q if os.path.basename(exe).lower() == 'pythonw.exe' and os.path.isfile(q) else exe
            s.p = subprocess.Popen([exe, '-u', os.path.join(s.work, 'lro_film.py'), '--job', s.work], stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, env=env, cwd=s.work, encoding='utf-8', errors='replace', **_NOWIN)
            threading.Thread(target=s.read, daemon=True).start()
        else:
            art = _load(pack_source, 'film_art') if pack_source else None; threading.Thread(target=s.inside, args=(job, art), daemon=True).start()
    def read(s):
        for l in s.p.stdout:
            l = l.rstrip()
            if l.startswith('@P '): a, b = l[3:].split(' ', 1); s.pct, s.text = float(a), b
            elif l.startswith('@R '): s.result = json.loads(l[3:])
            elif l.startswith('@E '): s.error = l[3:]
            elif l: s.notes.append(l)
        s.p.wait()
        if not s.result and not s.error: s.error = 'stopped' if os.path.exists(s.stopfile) else 'the film maker ended without a film: ' + ' / '.join(s.notes[-3:])
        s.finish()
    def inside(s, job, art):
        def pr(a, b): s.pct, s.text = a, b
        try: s.result = make_film(job, s.work, art, s.notes.append, pr, lambda: os.path.exists(s.stopfile))
        except BaseException as e: s.error = str(e) or type(e).__name__
        s.finish()
    def finish(s):
        for _ in range(24):                                                          # after a stop, ffmpeg needs a moment to let go of its files
            shutil.rmtree(s.work, ignore_errors=True)
            if not os.path.exists(s.work): break
            if s.error: s.over = True
            time.sleep(.5)
        s.over = True
    def stop(s):
        try: open(s.stopfile, 'w').close()
        except Exception: pass
def _worker(work):
    def say(t): sys.stdout.write(t + '\n'); sys.stdout.flush()
    last = [0.]
    def progress(p, t):
        if time.time() - last[0] > .25 or p >= 100: last[0] = time.time(); say('@P %.1f %s' % (p, t))
    try:
        job = pickle.load(open(os.path.join(work, 'job.pkl'), 'rb')); f = os.path.join(work, 'film_art.py'); art = _load(open(f, encoding='utf-8').read(), 'film_art') if os.path.getsize(f) else None
        say('@R ' + json.dumps(make_film(job, work, art, say, progress, lambda: os.path.exists(os.path.join(work, 'stop')))))
    except KeyboardInterrupt: say('@E stopped')
    except BaseException as e: traceback.print_exc(); say('@E ' + (str(e) or type(e).__name__).replace('\n', ' '))


# ============================================================================================ the window (Qt or Tk)
BUTTON = 'Make a film…'
ABOUT = 'The film is made on this computer; nothing is sent anywhere. It shows the program as it is on the screen now, with any file names that are visible.'
def _safe(f):
    """a fault in the film maker must never stop the program (PyQt ends the program when a button's function fails)"""
    def g(*a):
        try: return f(*a)
        except Exception: traceback.print_exc()
    return g
class _Ask(object):
    """what both windows share"""
    def prepare(s, win, pack, src): s.win, s.pack, s.src, s.run = win, pack, src, None
    def file(s, kind):
        d = os.path.join(os.path.expanduser('~'), 'Videos'); d = d if os.path.isdir(d) else os.path.expanduser('~'); n = re.sub(r'\W+', '_', s.pack['name']).strip('_'); return os.path.join(d, '%s_%s_film_%s.mp4' % (n, {'tour': 'tour', 'results': 'results', 'both': 'tour_and_results'}[kind], time.strftime('%d%m%y_%H%M')))
    def job(s, pictures): k, m, o, z, c, u = s.choice(); return gather(s.win, s.pack, k, m, o, z, c, u, print, pictures)
    def begin(s):
        if s.run and not s.run.over: s.run.stop(); s.say('stopping…'); return
        try: o = s.choice()[2]; assert os.path.isdir(os.path.dirname(o) or '.'), 'The folder does not exist: ' + os.path.dirname(o); j = s.job(True)
        except NoData as e: s.tell(str(e)); return
        except Exception as e: traceback.print_exc(); s.tell('The film could not be prepared: %s' % e); return
        s.run = Run(j, s.src); s.busy(True); s.poll()
    def read(s):
        try: j = s.job(False); s.show_words(words(j), j)
        except NoData as e: s.tell(str(e))
        except Exception as e: traceback.print_exc(); s.tell('%s' % e)
    def poll(s):
        r = s.run; s.bar(r.pct); s.say(r.text)
        if not r.over: s.later(300, s.poll); return
        s.busy(False)
        if r.result: s.done_file = r.result['path']; s.bar(100); s.say('Finished: %s (%d:%02d)%s' % (r.result['path'], r.result['seconds']//60, r.result['seconds'] % 60, '' if r.result['voices'] else ' - captions only, no voice was found')); s.finished()
        elif r.error == 'stopped': s.bar(0); s.say('Stopped. No film was saved.')
        else: s.bar(0); s.say('No film was made.'); s.tell('The film could not be made.\n\n' + str(r.error))
    def open_file(s, folder=False):
        f = getattr(s, 'done_file', None)
        if f:
            f = os.path.dirname(f) if folder else f
            try: os.startfile(f) if os.name == 'nt' else subprocess.Popen(['open' if sys.platform == 'darwin' else 'xdg-open', f])
            except Exception as e: s.tell(str(e))
    def lengths(s): return ['About %d minutes' % m for m in LENGTHS] + ['Everything there is to say']
    def estimate(s, kind, minutes):
        """a line under the choices: how long the film will really be"""
        try: j = gather(s.win, s.pack, kind, minutes, pictures=False)
        except NoData as e: return str(e)
        except Exception as e: return 'This choice does not work at present: %s' % e
        m = j['est']/60.; return 'The film will be about %s long%s.' % (span(round(j['est']/15.)*15), '' if minutes is None or m > minutes*.85 else ': that is all there is to say')
def _qt_ask(win, pack, src):
    C, G, Q = _qt()
    class Dlg(Q.QDialog, _Ask):
        def __init__(s):
            Q.QDialog.__init__(s, win); s.prepare(win, pack, src); s.setWindowTitle('Make a film - %s' % pack['name']); v = Q.QVBoxLayout(s); s.kinds = []; g = Q.QGroupBox('Which film?'); h = Q.QVBoxLayout(g)
            for k, t in KINDS: b = Q.QRadioButton(t); b.setChecked(k == 'tour'); b.toggled.connect(_safe(lambda on: on and s.changed())); h.addWidget(b); s.kinds.append((k, b))
            v.addWidget(g); f = Q.QFormLayout(); s.len = Q.QComboBox(); s.len.addItems(s.lengths()); s.len.setCurrentIndex(1); f.addRow('Length', s.len); s.est = Q.QLabel(''); s.est.setWordWrap(True); f.addRow('', s.est)
            s.sz = Q.QComboBox(); s.sz.addItems(['1280 x 720 (quicker)', '1920 x 1080 (full HD)']); f.addRow('Picture', s.sz); f.addRow('Voices', Q.QLabel('Two synthesised voices, a woman and a man, take turns')); s.cap = Q.QCheckBox('Captions in the picture'); s.cap.setChecked(True); s.mus = Q.QCheckBox('Quiet background music'); s.mus.setChecked(True); f.addRow('', s.cap); f.addRow('', s.mus)
            r = Q.QHBoxLayout(); s.path = Q.QLineEdit(s.file('tour')); s.path.setMinimumWidth(420); b = Q.QPushButton('Choose…'); b.clicked.connect(_safe(lambda _=0: s.browse())); r.addWidget(s.path); r.addWidget(b); f.addRow('Save as', r); v.addLayout(f)
            t = (pack.get('hint') + '\n' if pack.get('hint') else '') + ABOUT; l = Q.QLabel(t); l.setWordWrap(True); v.addWidget(l); s.pb = Q.QProgressBar(); s.pb.setRange(0, 100); s.msg = Q.QLabel(''); s.msg.setWordWrap(True); v.addWidget(s.pb); v.addWidget(s.msg); r = Q.QHBoxLayout()
            s.go = Q.QPushButton('Make the film'); s.wd = Q.QPushButton('Read the words'); s.op = Q.QPushButton('Watch it'); s.of = Q.QPushButton('Open the folder'); cl = Q.QPushButton('Close')
            for b, fn in ((s.go, s.begin), (s.wd, s.read), (s.op, lambda: s.open_file()), (s.of, lambda: s.open_file(True)), (cl, s.close)): b.clicked.connect(_safe(lambda _=0, fn=fn: fn())); b.setAutoDefault(False); r.addWidget(b)
            s.op.setEnabled(False); s.of.setEnabled(False); v.addLayout(r); s.len.currentIndexChanged.connect(_safe(lambda _: s.changed())); s.changed()
        def kind(s): return next(k for k, b in s.kinds if b.isChecked())
        def minutes(s): i = s.len.currentIndex(); return LENGTHS[i] if i < len(LENGTHS) else None
        def choice(s): return s.kind(), s.minutes(), str(s.path.text()), ((1280, 720), (1920, 1080))[s.sz.currentIndex()], s.cap.isChecked(), s.mus.isChecked()
        def changed(s): s.est.setText(s.estimate(s.kind(), s.minutes())); d = os.path.dirname(str(s.path.text())); s.path.setText(os.path.join(d, os.path.basename(s.file(s.kind()))))
        def browse(s): q = Q.QFileDialog.getSaveFileName(s, 'Save the film as', str(s.path.text()), 'Film (*.mp4)'); q = q[0] if isinstance(q, tuple) else q; q and s.path.setText(str(q))
        def bar(s, p): s.pb.setValue(int(p))
        def say(s, t): s.msg.setText(t)
        def later(s, ms, f): C.QTimer.singleShot(ms, _safe(f))
        def busy(s, on): s.go.setText('Stop' if on else 'Make the film'); [b.setEnabled(not on) for _, b in s.kinds]; [w.setEnabled(not on) for w in (s.len, s.sz, s.path, s.wd)]
        def finished(s): s.op.setEnabled(True); s.of.setEnabled(True)
        def tell(s, t): Q.QMessageBox.information(s, 'Make a film', t)
        def show_words(s, t, j):
            d = Q.QDialog(s); d.setWindowTitle('The words of the film'); v = Q.QVBoxLayout(d); e = Q.QPlainTextEdit(t); e.setReadOnly(True); v.addWidget(e); b = Q.QPushButton('Close'); b.clicked.connect(d.accept); v.addWidget(b); d.resize(760, 620); d.show(); s._w = d
        def closeEvent(s, e): s.run and not s.run.over and s.run.stop(); e.accept()
    return Dlg()
def _tk_ask(win, pack, src):
    import tkinter as tk; from tkinter import ttk, filedialog, messagebox
    class Dlg(_Ask):
        def __init__(s):
            s.prepare(win, pack, src); w = s.w = tk.Toplevel(win); w.title('Make a film - %s' % pack['name']); w.transient(win.winfo_toplevel()); w.resizable(False, False); f = ttk.Frame(w, padding=12); f.pack(fill='both', expand=True); s.k = tk.StringVar(w, 'tour'); g = ttk.LabelFrame(f, text='Which film?', padding=6); g.grid(row=0, column=0, columnspan=3, sticky='ew'); s.off = []
            for k, t in KINDS: b = ttk.Radiobutton(g, text=t, variable=s.k, value=k, command=s.changed); b.pack(anchor='w'); s.off.append(b)
            L = lambda r, t: ttk.Label(f, text=t).grid(row=r, column=0, sticky='nw', pady=3); L(1, 'Length'); s.len = ttk.Combobox(f, values=s.lengths(), state='readonly', width=30); s.len.current(1); s.len.grid(row=1, column=1, sticky='w'); s.len.bind('<<ComboboxSelected>>', lambda e: s.changed()); s.est = ttk.Label(f, text='', wraplength=460); s.est.grid(row=2, column=1, columnspan=2, sticky='w')
            L(3, 'Picture'); s.size = ttk.Combobox(f, values=['1280 x 720 (quicker)', '1920 x 1080 (full HD)'], state='readonly', width=30); s.size.current(0); s.size.grid(row=3, column=1, sticky='w'); L(4, 'Voices'); ttk.Label(f, text='Two synthesised voices, a woman and a man, take turns').grid(row=4, column=1, columnspan=2, sticky='w')
            s.cap = tk.BooleanVar(w, True); s.mus = tk.BooleanVar(w, True); ttk.Checkbutton(f, text='Captions in the picture', variable=s.cap).grid(row=5, column=1, sticky='w'); ttk.Checkbutton(f, text='Quiet background music', variable=s.mus).grid(row=6, column=1, sticky='w'); L(7, 'Save as'); s.path = tk.StringVar(w, s.file('tour')); e = ttk.Entry(f, textvariable=s.path, width=62); e.grid(row=7, column=1, sticky='ew'); ttk.Button(f, text='Choose…', command=s.browse).grid(row=7, column=2)
            ttk.Label(f, text=(pack.get('hint') + '\n' if pack.get('hint') else '') + ABOUT, wraplength=560).grid(row=8, column=0, columnspan=3, sticky='w', pady=6); s.pb = ttk.Progressbar(f, maximum=100, length=560); s.pb.grid(row=9, column=0, columnspan=3, sticky='ew'); s.msg = ttk.Label(f, text='', wraplength=560); s.msg.grid(row=10, column=0, columnspan=3, sticky='w'); r = ttk.Frame(f); r.grid(row=11, column=0, columnspan=3, pady=(8, 0)); B = []
            for t, fn in (('Make the film', s.begin), ('Read the words', s.read), ('Watch it', s.open_file), ('Open the folder', lambda: s.open_file(True)), ('Close', s.close)): b = ttk.Button(r, text=t, command=fn); b.pack(side='left', padx=3); B.append(b)
            s.go, s.wd, s.op, s.of = B[:4]; s.op.state(['disabled']); s.of.state(['disabled']); s.off += [s.len, s.size, e, s.wd]; w.protocol('WM_DELETE_WINDOW', s.close); s.changed()
        def minutes(s): i = s.len.current(); return LENGTHS[i] if i < len(LENGTHS) else None
        def choice(s): return s.k.get(), s.minutes(), s.path.get(), ((1280, 720), (1920, 1080))[s.size.current()], s.cap.get(), s.mus.get()
        def changed(s): s.est.config(text=s.estimate(s.k.get(), s.minutes())); s.path.set(os.path.join(os.path.dirname(s.path.get()), os.path.basename(s.file(s.k.get()))))
        def browse(s): q = filedialog.asksaveasfilename(parent=s.w, title='Save the film as', initialdir=os.path.dirname(s.path.get()), initialfile=os.path.basename(s.path.get()), defaultextension='.mp4', filetypes=[('Film', '*.mp4')]); q and s.path.set(q)
        def alive(s):
            try: return bool(s.w.winfo_exists())
            except Exception: return False
        def bar(s, p): s.alive() and s.pb.config(value=p)
        def say(s, t): s.alive() and s.msg.config(text=t)
        def later(s, ms, f): s.alive() and s.w.after(ms, f)
        def busy(s, on):
            if s.alive(): s.go.config(text='Stop' if on else 'Make the film'); [b.state(['disabled' if on else '!disabled']) for b in s.off]; [b.state(['readonly']) for b in (s.len, s.size) if not on]
        def finished(s): s.op.state(['!disabled']); s.of.state(['!disabled'])
        def tell(s, t): messagebox.showinfo('Make a film', t, parent=s.w)
        def show_words(s, t, j): d = tk.Toplevel(s.w); d.title('The words of the film'); x = tk.Text(d, wrap='word', width=96, height=34); b = ttk.Scrollbar(d, command=x.yview); x.config(yscrollcommand=b.set); b.pack(side='right', fill='y'); x.pack(fill='both', expand=True); x.insert('1.0', t); x.config(state='disabled')
        def close(s): s.run and not s.run.over and s.run.stop(); s.w.destroy()
    return Dlg()
def ask(win, pack, src=''):
    """opens the window 'Make a film'"""
    if is_tk(win): win._lro_film = _tk_ask(win, pack, src); return win._lro_film
    d = _qt_ask(win, pack, src); d.setAttribute(getattr(_qt()[0].Qt, 'WA_DeleteOnClose', None) or _qt()[0].Qt.WidgetAttribute.WA_DeleteOnClose, False); d.show(); win._lro_film = d; return d
def _qt_button(win, near, click):
    C, G, Q = _qt(); b = Q.QPushButton(BUTTON); b.setToolTip('A narrated film: a tour of the program, the results of your data, or both'); b.setObjectName('lro_film_button'); b.clicked.connect(lambda _=0: click())
    for w in near or ():                                                             # beside a button that the program already has
        for q in children(win):
            if isinstance(q, Q.QAbstractButton) and w.lower() in str(q.text()).lower() and q.parentWidget() is not None and q.parentWidget().layout() is not None:
                todo = [q.parentWidget().layout()]
                while todo:
                    l = todo.pop()
                    for i in range(l.count()):
                        it = l.itemAt(i)
                        if it.widget() is q and isinstance(l, Q.QHBoxLayout): l.insertWidget(i + 1, b); return b
                        if it.layout() is not None: todo.append(it.layout())
    if hasattr(win, 'menuBar') and hasattr(win, 'centralWidget') and win.menuBar() is not None and win.menuBar().actions():
        m = win.menuBar().addMenu('Film'); a = m.addAction(BUTTON); a.triggered.connect(lambda _=0: click()); b.deleteLater(); return a
    l = win.layout() if not hasattr(win, 'centralWidget') else (win.centralWidget().layout() if win.centralWidget() else None)
    if isinstance(l, Q.QVBoxLayout): r = Q.QHBoxLayout(); r.addStretch(1); r.addWidget(b); r.setContentsMargins(0, 0, 6, 0); l.insertLayout(0, r); return b
    b.setParent(win); b.adjustSize(); b.move(max(0, win.width() - b.width() - 24), 2); b.show(); b.raise_(); return b
def _tk_button(win, near, click):
    import tkinter as tk; from tkinter import ttk
    top = win.winfo_toplevel()
    for w in near or ():
        for q in children(win):
            try: t = str(q.cget('text'))
            except Exception: continue
            if w.lower() in t.lower() and 'Button' in type(q).__name__:
                b = ttk.Button(q.master, text=BUTTON, command=click) if type(q).__module__.endswith('ttk') else tk.Button(q.master, text=BUTTON, command=click); g = q.winfo_manager()
                if g == 'pack': i = q.pack_info(); b.pack(after=q, side=i['side'], padx=i['padx'], pady=i['pady'], fill=i['fill']); return b
                if g == 'grid':
                    i = q.grid_info(); used = set((int(c.grid_info()['row']), int(c.grid_info()['column'])) for c in q.master.grid_slaves()); r, k = int(i['row']), int(i['column']) + int(i.get('columnspan', 1))
                    while (r, k) in used: k += 1
                    b.grid(row=r, column=k, padx=i['padx'], pady=i['pady'], sticky=i['sticky']); return b
                b.destroy()
    m = top.nametowidget(top['menu']) if top['menu'] else None
    if m is not None: s = tk.Menu(m, tearoff=0); s.add_command(label=BUTTON, command=click); m.add_cascade(label='Film', menu=s); return s
    b = ttk.Button(top, text=BUTTON, command=click); b.place(relx=1., x=-8, y=4, anchor='ne'); b.lift(); return b
def attach(win, pack_module, near=('Manual', 'Help', 'About')):
    """adds the button to a running program. win: its main window (Qt or Tk), pack_module: the module with pack(L). A fault here never stops the program."""
    me = _here()
    def go():
        try:
            d = pack_module if isinstance(pack_module, dict) else pack_module.__dict__; P = d['pack'](me); src = _source(pack_module); f = P.get('button')
            click = _safe(lambda: ask(win, P, src))
            b = f(win, click) if f else (_tk_button if is_tk(win) else _qt_button)(win, P.get('near', near), click); win._lro_film_button, win._lro_film_parts = b, (me, d, P)
            if is_tk(win): win.winfo_toplevel().bind('<Control-Shift-F>', lambda e: click(), add='+')
        except Exception as e: print('LRO Film Maker could not add its button: %s' % e); traceback.print_exc()
    if is_tk(win): win.after(400, go)
    else: _qt()[0].QTimer.singleShot(700, _safe(go))
def _here():
    """this module as an object, also where a program holds it without registering it"""
    g = globals(); m = sys.modules.get(g.get('__name__'))
    if m is not None and m.__dict__ is g: return m
    q = _Me(); q.__dict__ = g; return q


def _piece(work, i, a, b):
    job, tt = pickle.load(open(os.path.join(work, 'draw.pkl'), 'rb')); f = os.path.join(work, 'film_art.py'); art = _load(open(f, encoding='utf-8').read(), 'film_art') if os.path.getsize(f) else None; last = [0.]
    def tick(g):
        if time.time() - last[0] > .5 or g == b - a: last[0] = time.time(); sys.stdout.write('@G %d\n' % g); sys.stdout.flush()
    draw_piece(job, tt, work, i, a, b, art, tick)
if __name__ == '__main__':
    if len(sys.argv) == 6 and sys.argv[1] == '--piece': _piece(sys.argv[2], *map(int, sys.argv[3:]))
    elif len(sys.argv) == 3 and sys.argv[1] == '--job': _worker(sys.argv[2])
    else: print(__doc__)
'''
_FILM_PACK_SOURCE = r'''# -*- coding: utf-8 -*-
# art: ionosphere
def art_ionosphere(L, c, u, t, d):
    """long waves travel between the ground and the ionosphere; a flare on the Sun lowers and hardens the mirror"""
    f = L.ease((u - .38)/.08)*(1 - .85*L.ease((u - .55)/.4)); c.rect(0, 58, 1840, 600, (8, 16, 44)); h = 250 + 62*f; c.rect(0, 100, 1840, h, L.mix((38, 40, 96), (120, 62, 120), f), 170); c.line([(0, h), (1840, h)], L.mix(L.COL[4], L.COL[5], f), 5); c.text(1810, h - 26, 'D layer, about %d km' % round(74 - 9*f), 28, L.INK, 'rm'); c.rect(0, 560, 1840, 600, (30, 60, 50))
    c.glow(140, 130, 70 + 120*f, (255, 210, 90), 120 + 100*f); c.circle(140, 130, 42, (255, 216, 110)); f > .1 and c.text(250, 150, 'solar flare: its X-rays take 8 minutes to arrive', 30, L.ACC, 'lm', a=255*min(1, 2*f), halo=True)
    c.line([(260, 560), (260, 470)], L.INK, 8); c.text(262, 585, 'transmitter', 27, L.INK, halo=True); c.line([(1600, 560), (1600, 510)], L.INK, 6); c.rect(1570, 480, 1630, 510, None, edge=L.INK, w=5); c.text(1600, 585, 'receiver', 27, L.INK, halo=True); P = [(260, 500)] + [(260 + 1340*(i + .5)/3., h if i % 2 == 0 else 552) for i in range(3)] + [(1600, 500)]
    P = [(260, 500), (483, h), (707, 552), (930, h), (1153, 552), (1377, h), (1600, 500)]
    for a, b in zip(P, P[1:]): _a_wave(c, a[0], a[1], b[0], b[1], 9 + 5*f, 52, t*1.6, L.COL[0], 4)
    _a_plot(L, c, 260, 625, 1600, 745, 'time', 'signal'); s = np.linspace(0, u, 260); g = np.clip((s - .38)/.08, 0, 1); g = g*g*(3 - 2*g); e = np.clip((s - .55)/.4, 0, 1); e = e*e*(3 - 2*e); c.line(list(zip(260 + 1340*s, 722 - 74*g*(1 - .85*e) + 1.6*np.sin(s*300))), L.COL[2], 5)

def _a_wave(c, x0, y0, x1, y1, amp, lam, phase, col, w=4, env=None):
    """a wave along a straight line"""
    D = math.hypot(x1 - x0, y1 - y0); n = max(20, int(D/5)); s = np.linspace(0, D, n); e = np.ones(n) if env is None else env(s/D); q = amp*e*np.sin(2*np.pi*(s/lam - phase)); ux, uy = (x1 - x0)/D, (y1 - y0)/D; c.line(list(zip(x0 + ux*s - uy*q, y0 + uy*s + ux*q)), col, w)

def _a_plot(L, c, x0, y0, x1, y1, xl='', yl=''):
    c.rect(x0, y0, x1, y1, L.PANEL, edge=(109, 132, 181), w=2)
    if xl: c.text((x0 + x1)/2, y1 + 26, xl, 26, L.DIM)
    if yl: c.vtext(x0 - 26, (y0 + y1)/2, yl, 26)

# Film pack of VLF Analyser: the words, drawings and measurements of its films. Copyright (C) 2026 Andrew Thornett,
# Lichfield Radio Observatory (astronomy.me.uk). GNU AGPL-3.0, like the program.
import math, os
import datetime as _dt
import numpy as np

_KEEP = {}
_ST = 'DHO38 23.4 kHz'
class _M(object): pass
def _app(win): return getattr(win, 'film_app', None)
def _mod(win):
    """the program's functions"""
    if 'm' not in _KEEP: q = _M(); q.__dict__ = type(_app(win)).__init__.__globals__; _KEEP['m'] = q
    return _KEEP['m']

def art_screenshot(L, c, u, t, d):
    """a picture of a chart is read back into numbers: a line runs across, finds each trace by its colour, and the curve grows below"""
    x0, x1 = 130, 1710; x = np.linspace(0, 1, 420); r = np.random.default_rng(3); f = lambda k, a: .5 + .3*np.sin(2*np.pi*(x*1.3 + k)) + a*np.where(x > .55, np.exp(-(x - .55)/.09), 0)*np.clip((x - .55)/.02, 0, 1)
    Y = [f(.1, -.45), f(.45, .30), f(.8, -.2)]; C = [(255, 120, 110), (120, 220, 130), (130, 170, 255)]; c.rect(x0, 90, x1, 390, (12, 12, 12), edge=L.GRID, w=2)
    for k in range(1, 12): c.line([(x0 + (x1 - x0)*k/12., 90), (x0 + (x1 - x0)*k/12., 390)], (46, 46, 46), 2)
    for y, q in zip(Y, C): c.line(list(zip(x0 + (x1 - x0)*x, 375 - 270*np.clip(y + r.normal(0, .008, 420), 0, 1))), q, 4)
    c.text(x0, 66, 'a picture of a chart', 28, L.DIM, 'lm'); c.rect(x0, 470, x1, 750, L.PANEL, edge=L.GRID, w=2); c.text(x0, 446, 'the numbers that the program reads from it', 28, L.DIM, 'lm'); g = min(1., u*1.15); n = max(2, int(g*420)); X = x0 + (x1 - x0)*g
    for y, q in zip(Y, C): c.line(list(zip(x0 + (x1 - x0)*x[:n], 735 - 250*np.clip(y[:n], 0, 1))), q, 5)
    if g < 1: c.line([(X, 90), (X, 750)], L.ACC, 4); [c.circle(X, 375 - 270*float(np.clip(y[n - 1], 0, 1)), 11, None, edge=q, w=4) for y, q in zip(Y, C)]

# ------------------------------------------------------------------------------------------------ made-up recordings for the tour
def _example(win):
    """two weeks of made-up recordings for a receiver that does not exist, with made-up flares, analysed by the program itself.
    Strong flares push the signal down, a few minutes late; weak ones do nothing; one day has a transmitter break and a switch"""
    if 'ex' in _KEEP: return _KEEP['ex']
    m = _mod(win); s = m.normalise_settings(dict(m.DEFAULT_SETTINGS)); s.update(rx_name='A made-up receiver', rx_lat=51.5, rx_lon=0., rx_set=True, data_folder='', last_day='', goes_auto=False, channel_name=_ST); lib = m.Library(); geom = m.station_geom(lib, _ST, s); full = m.station_geom(lib, _ST, s); geom.points = geom.points[::5]
    r = np.random.default_rng(23); D = [_dt.date(2025, 3, 1) + _dt.timedelta(days=k) for k in range(14)]; G = {}; lib.all_names = [_ST]; lib.volts = False; lib.units = 'level'; lib.st_rx = {_ST: 'A made-up receiver'}; lib.st_base = {_ST: _ST}; lib.__dict__['_recv_cache'] = {}
    for k, d in enumerate(D):
        t0 = m.day_start(d); show, odd = k == 9, k == 5; F = [(9.4, 5e-6), (12.1, 1.6e-4), (15.4, 2.2e-5)] if show else [] if odd else [(h, float(np.clip(1.2e-6/(1 - r.random()), 1e-6, 9e-5))) for h in np.sort(r.uniform(0, 21.5, r.poisson(4)))]; F = [q for i, q in enumerate(F) if i == 0 or q[0] - F[i - 1][0] > 1.6]
        g = m.GoesDay(); g.t = t0 + np.arange(0, 86400, 60.); g.long = 4e-7*(1 + .25*np.sin(2*np.pi*(g.t - t0)/86400 + k)); g.catalogue = True; g.source = ['made-up X-rays']; S = []
        for h, f in F:
            b = t0 + 3600*h; up = r.uniform(6, 11); down = r.uniform(14, 26); q = (g.t - b)/60.; g.long = g.long + f*np.where(q < 0, 0, np.where(q < up, np.clip(q/up, 0, 1)**1.6, np.exp(-(q - up)/down))); g.flares.append(dict(begin=b, peak=b + 60*up, end=b + 60*(up + down*.7), cls=m.flare_class(f), flux=f, sat='made up'))
            if f > 3e-6: S.append((b + 120, -.016*(f/1e-6)**.42, up + r.uniform(1, 4), down*1.5))
        g.short = g.long*.1; t, v = m.synthetic_day(d, geom, 30., S, seed=100 + k, tx_off=(t0 + 36000, t0 + 39600) if odd else None)
        if odd: v[(t > t0 + 50400) & (t < t0 + 51600)] += .07
        p = 'made-up recording %s.csv' % d; lib.files[d] = [p]; lib.names[p] = [_ST]; lib.fcache[p] = m.Recording(t, v, [_ST], {}, p); lib._recv_cache[p] = 'A made-up receiver'; G[d] = g
    R = dict(dates=[], summaries={}, events=[], responses=[], goes=G, resid={}, settings=s, tx=geom.tx, rx=geom.rx, made=0., errors=[], partial=False); A = {}
    for d in D:
        dd = m.analyse_day(lib, d, geom, s, G[d]); A[d] = dd; R['dates'].append(d); q = m.day_summary(dd); fr = dd.flare_response; q.update(flares=len(fr), flares_lit=len([x for x in fr if x['daylight'] >= .5]), seen=len([x for x in fr if x['seen']]), quality='; '.join(dd.quality.get('messages', [])[:2])); R['summaries'][d] = q
        R['events'] += [(d, e) for e in dd.events]; R['responses'] += [(d, x) for x in fr]; R['resid'][d] = (dd.tb.copy(), dd.resid.copy(), dd.daylight.copy())
    _KEEP['ex'] = q = dict(lib=lib, days=D, goes=G, geom=geom, set=s, dd=A, survey=R, show=D[9], odd=D[5], full=full); return q
def _size(win, w, h): return '%dx%d+10+10' % (min(w, win.winfo_screenwidth() - 40), min(h, win.winfo_screenheight() - 110))
def _demo(win):
    """a second window of the program with the made-up recordings. It stands behind the main window (Windows draws nothing outside the screen), and it saves nothing"""
    if 'win' in _KEEP: return _KEEP['win']
    import tkinter as tk
    m = _mod(win); ex = _example(win); g = m.__dict__; old = {k: g[k] for k in ('session_start', 'load_settings')}; ref = g['_APP_REF'].get('app'); env = os.environ.get('VLF_GEOMETRY'); no = lambda s, *a, **k: None
    q = type('_Quiet', (type(_app(win)),), dict(THREADED=False, first_run=no, offer_feedback_after_crash=no, check_warnings=no, fetch_goes=no, set_setting=lambda s, k, v: s.settings.__setitem__(k, v), log=no, quit=no)); top = tk.Toplevel(win); top.withdraw()
    try:
        g['session_start'] = lambda: None; g['load_settings'] = lambda: dict(ex['set']); os.environ['VLF_GEOMETRY'] = _size(win, 1400, 850); a = q(top, ['--no-open'])
    finally:
        g.update(old); g['_APP_REF']['app'] = ref
        if env is None: os.environ.pop('VLF_GEOMETRY', None)
        else: os.environ['VLF_GEOMETRY'] = env
    a.goes_auto.set(False); a.warn_popup.set(False); a.set_lib(ex['lib']); a.dates = list(ex['days']); a.date_box.configure(values=[d.isoformat() for d in a.dates]); a.channel_name = _ST; a.chan_box.configure(values=['1: ' + _ST]); a.chan_var.set('1: ' + _ST); a.update_geom(); a.goes_cache = dict(ex['goes']); a.survey = ex['survey']
    a.settings['last_day'] = ''; a.show_date(ex['show']); _KEEP['win'] = a; return a
def _live(L, win, what, **kw):
    """a picture of the program with the made-up recordings"""
    box = {}
    def do(w):
        a = _demo(win); m = _mod(win); top = a.root; top.lower(); top.deiconify(); top.lower(); L._pump(top, 6); box['w'] = top; back = [top.withdraw]
        if what == 'day': a.selected_event = None; a.draw((0, 24))
        elif what == 'event': a.selected_event = max(a.dd.events, key=lambda e: e.score); a.zoom_event()
        else:
            q = getattr(m, what)(a); q.geometry(_size(win, 1250, 800)); q.lower(); box['w'] = q; back.insert(0, q.destroy); [(q.lower(), L._pump(q, 3)) for _ in range(8)]
        return lambda: [f() for f in back]
    return L.Live(widget=lambda w: box['w'], do=do, **kw)

# ------------------------------------------------------------------------------------------------ pictures and measurements for both films
def _good(dd): return [e for e in dd.events if e.score >= 45 and not getattr(e, 'artefact', '') and not getattr(e, 'recurring', False) and max(e.daylight, e.daylight_peak) >= .5]
def _p_day(L, dd, cap, usual=True, x=None):
    y = [(dd.vclean, 'the signal, minute by minute')] + ([(dd.qdc, 'a usual day')] if usual and dd.qdc is not None else []); return L.Line(dd.tb, y, 'Time (UT)', 'Signal (%s)' % ('volts' if dd.units == 'V' else 'receiver units'), cap, xfmt='time')
def _p_event(L, dd, e, cap):
    """the change turned upwards and the X-rays, both as a share of their largest value"""
    a, b = e.start - 1500, min(e.end, e.peak + 7200) + 1200; k = (dd.tb >= a) & (dd.tb <= b); q = dd.resid[(dd.tb >= e.start - 1200) & (dd.tb < e.start)]; y = e.sign*(dd.resid[k] - (np.nanmedian(q) if np.isfinite(q).any() else 0)); top = np.nanmax(np.abs(y)) or 1.; C = [(100*y/top, 'change of the signal')]; g = dd.goes
    if g is not None and len(g.t) and (np.isfinite(g.long) & (g.t >= a) & (g.t <= b)).sum() > 10:
        q = np.interp(dd.tb[k], g.t[np.isfinite(g.long)], g.long[np.isfinite(g.long)]); lo = np.nanmin(q); C.append((100*(q - lo)/(np.nanmax(q) - lo or 1.), 'X-rays from the Sun'))
    return L.Line(dd.tb[k], C, 'Time (UT)', 'Share of the largest change (%)', cap, xfmt='time', vlines=[(e.start, 'start'), (e.peak, 'turn')])
def _land(L, T, rows, days, cap, spin=(-64, -20), lab='Signal'):
    """days one behind the other; colour = difference from the usual day"""
    Z = np.vstack(rows); Z = Z - np.nanmedian(Z, 1)[:, None]; q = np.nanmedian(Z, 0); Z = np.where(np.isfinite(Z), Z, np.nan); C = Z - q; lim = float(np.nanpercentile(np.abs(C), 98)) or 1.; t = [_dt.datetime(d.year, d.month, d.day, tzinfo=_dt.timezone.utc).timestamp() for d in days]
    return L.Surface(Z, (0, 24), (t[0], t[-1]), 'Hour of the day (UT)', '', lab, C=C, clabel='Difference from usual', caption=cap, lim=(-lim, lim), cmap='coolwarm', spin=spin, yfmt='date')
def _epoch(m, r, least=1e-6):
    """the program's superposed epoch analysis for the flares of a survey"""
    step = float(r['settings'].get('bin_s', 60)); E, pool = [], []; g = np.random.default_rng(7)
    for d in r['dates']:
        tb, _, dl = r['resid'][d]; h = r['goes'].get(d)
        for f in (h.flares if h else []):
            i = int((f['peak'] - tb[0])/step)
            if 0 <= i < len(dl) and dl[i] >= .99 and np.isfinite(f['flux']) and f['flux'] >= least: E.append(f['peak'])
        lit = np.where(dl >= .99)[0]
        if len(lit): pool += list(tb[g.choice(lit, size=min(20, len(lit)), replace=False)])
    def get(t, lag):
        d = m.to_date(t)
        if d not in r['resid']: return None
        tb, y, _ = r['resid'][d]; x = np.interp(t + lag, tb, y, left=np.nan, right=np.nan); q = x[lag < 0]; return np.abs(x - (np.nanmedian(q) if np.isfinite(q).any() else np.nan))
    ep = np.array(E); pool = [t for t in pool if not len(ep) or np.min(np.abs(ep - t)) > 3600]; return m.superposed_epoch(get, E, 30, 120, step, 200, pool, g) if len(E) >= 3 else None
def _p_epoch(L, q, cap):
    rnd = q['random']; hi = np.percentile(rnd, 97.5) if len(rnd) else None; Y = [(q['mean'], 'average change')] + ([(np.full(len(q['mean']), hi), 'what ordinary moments give')] if hi is not None else [])
    return L.Line(q['lags_min'], Y, 'Minutes after the peak of the X-rays', 'Size of the change', cap, band=(q['mean'] - 2*q['se'], q['mean'] + 2*q['se']), vlines=[(0, 'X-rays peak')])
def _p_table(L, s, cap):
    a, b, c, d = s['table'][:4]; return L.Bars(['With a flare', 'Without a flare'], [100.*a/max(1, a + b), 100.*c/max(1, c + d)], ylabel='Half hours with a change (%)', caption=cap)
def _chance(p): return 'less than one in a million' if p < 1e-6 else 'about one in %s' % '{:,}'.format(int(round(1/p, 1 - len(str(int(1/p)))))) if p < .1 else 'about %d%%' % round(100*p)

# ------------------------------------------------------------------------------------------------ the tour
def _tour(L, win):
    m = _mod(win); ex = _example(win); dd = ex['dd'][ex['show']]; odd = ex['dd'][ex['odd']]; G = ex['full']; sim = ('SIM', 'made-up recordings, analysed by the program'); prog = ('PROG', 'the program, with made-up recordings'); n = L.num; S = []; t0 = dd.tb[0] - 30
    S.append(L.scene('Why a radio signal feels a flare', ('ILL', 'a drawing, not to scale'), L.Art('ionosphere'), [
        (1, 'Navy transmitters work at very low frequency. Their waves run between the ground and the ionosphere, like sound along a corridor.'),
        (1, 'X-rays from a flare cross space in eight minutes, and knock electrons free up there. The ceiling of the corridor drops, and within minutes the signal changes. That is a sudden ionospheric disturbance, or SID.'),
        (2, 'It lags a little behind the X-rays, because electrons take time to build up, and longer to find their atoms again.')]))
    Y = [_dt.date(2025, 1, 1) + _dt.timedelta(days=int(q)) for q in np.linspace(0, 364, 46)]; T = np.arange(0, 86400, 1200.); H = np.vstack([90 - G.mid_sza(m.day_start(d) + T) for d in Y]); F = np.vstack([100*G.daylight_fraction(m.day_start(d) + T) for d in Y]); hrs = (F > 99).sum(1)/3.
    S.append(L.scene('The Sun over the path', ('SIM', 'calculated by the program for one path'), L.Surface(np.clip(H, -25, None), (0, 24), (m.day_start(Y[0]), m.day_start(Y[-1])), 'Hour of the day (UT)', '', 'Height of the Sun (°)', C=F, clabel='Path in daylight (%)', caption='One year over the path of a signal', spin=(-70, -25), yfmt='date'), [
        (1, 'At night, the waves come back from almost ninety kilometres up. By day, a lower layer forms, and they come back from about seventy.'),
        (1, 'So the signal changes at every sunrise and every sunset, and a flare can be seen only while the path is lit. The program works out that daylight for every minute of the year.'),
        (3, 'The hills on this landscape are the Sun, over the middle of one path from Germany to England. In June it gives %d hours of full daylight. In December, only %d.' % (round(hrs.max()), round(hrs.min())))]))
    S.append(L.scene('A whole day on one chart', prog, _live(L, win, 'day', caption='The main window'), [
        (1, 'This is the program with one day open. On top is the signal. Below it is what remains when a usual day is taken away. At the bottom are the X-rays that a satellite measured.'),
        (1, 'The recordings in this tour are made up, for a receiver that does not exist. So we know exactly what should be found.'),
        (2, 'The pale yellow is daylight. The dotted lines are sunrise and sunset, at the receiver, at the transmitter, and halfway between them.')]))
    S.append(L.scene('What is a usual day?', sim, _p_day(L, dd, 'One day, and the median of the days around it'), [
        (1, 'To find what is unusual, you must first know what is usual. For each minute, the program takes the median of the days around it. A median ignores the odd flare, so what remains is normal behaviour.'),
        (1, 'Take that curve away, and only the surprises are left.', L.Line(dd.tb, [(dd.resid, 'signal minus usual day')], 'Time (UT)', 'Difference', 'What is left', xfmt='time')),
        (2, 'Fewer days follow the seasons better, but copy more noise. More days are smoother, but blur the moving sunrise.')]))
    e = max(_good(dd), key=lambda q: q.score) if _good(dd) else None
    if e is not None and e.flare is not None:
        S.append(L.scene('A flare arrives', sim, _p_event(L, dd, e, 'The signal, turned upwards, and the X-rays'), [
            (1, 'Shortly after noon on this made-up day, we hid a strong flare. The X-rays rise first. The signal follows, and turns %s after they peak.' % L.span(60*max(1, e.lag_min))),
            (1, 'It changed over %s, and took %s to come back. A fast start and a slow return: that is the signature to look for.' % (L.span(60*e.rise_min), L.span(60*e.decay_min))),
            (2, 'Zoom in, and every part can be checked by eye.', _live(L, win, 'event', caption='Zoomed in on the change'))]))
    S.append(L.scene('Points for every change', ('PROG', 'the points of the program'), L.Bars(['Above the noise', 'Sunlit path', 'Sensible rise', 'Slower return', 'Smooth recovery', 'Not at dawn or dusk'], [35, 20, 15, 15, 10, 5], ylabel='Points, at most', caption='How a change earns up to 100 points'), [
        (1, 'How do you tell the Sun from the washing machine next door? The program gives every change points, up to a hundred.'),
        (1, 'It earns most by standing out from the noise, then by a sunlit path, a sensible rise, and a slower return. Above forty-five, it is worth a look.'),
        (2, 'And a change that comes at the same time on many days loses its points. The Sun keeps no timetable.')]))
    a, b = ex['odd'], m.day_start(ex['odd']); k = (odd.tb > b + 8*3600) & (odd.tb < b + 17*3600)
    S.append(L.scene('Impostors', sim, L.Line(odd.tb[k], [(odd.vb[k], 'the signal, as received')], 'Time (UT)', 'Signal (receiver units)', 'A day without any flare', xfmt='time', marks=[(b + 37800, float(np.nanmedian(odd.vb[(odd.tb > b + 36300) & (odd.tb < b + 39300)])), 'transmitter off'), (b + 51000, float(np.nanmax(odd.vb[(odd.tb > b + 50500) & (odd.tb < b + 51500)])), 'something switched on')]), [
        (1, 'Not every change comes from space. Transmitters stop for maintenance. Heaters and computers switch on.'),
        (1, 'Such things have square edges, and the upper air has none. The program looks for them, leaves them out, and doubts whatever stands beside them.'),
        (3, 'Be warned: a very fast flare can look like a switch. Automatic rules can reject the best event of the year, so always look at the trace.')], 2))
    st = m.survey_stats(ex['survey'])
    if 'table' in st:
        p = st['table'][-1]; S.append(L.scene('More than coincidence?', sim, _p_table(L, st, 'Two made-up weeks, cut into half hours of daylight'), [
            (1, 'The Sun can flare many times a day. So some changes will meet a flare by luck alone. How do we know that a match means anything?'),
            (1, 'The program cuts the daylight into half hours, and asks whether flares and changes share the same ones more often than luck would bring.' + (' In these two made-up weeks, the odds of such luck are %s.' % _chance(p) if p < .05 else '')),
            (2, 'One weak match alone proves little. Many together can prove a great deal.')]))
    ep = _epoch(m, ex['survey'])
    if ep: S.append(L.scene('Adding flares together', sim, _p_epoch(L, ep, '%s, lined up on the peak of their X-rays' % L.count(ep['n'], 'flare')), [
            (2, 'When single events are too weak to trust, add them together. Here, %s are lined up on the peak of their X-rays. Noise averages away, and a true answer stays.' % L.count(ep['n'], 'flare')),
            (3, 'The band shows how far the average may be off, and the flat line what ordinary moments of the day would give. This is called superposed epoch analysis.')], 2))
    rows = m.heatmap_matrix(ex['lib'], ex['days'], 600)
    S.append(L.scene('Two weeks as a landscape', sim, _land(L, None, list(rows), ex['days'], 'Fourteen days, one behind the other'), [
        (1, 'Put the days one behind the other, and they become a landscape. The high plain is daylight. The valleys at its edges are sunrise and sunset, which hardly move from day to day.'),
        (1, 'A flare is something else: a sudden hole, in one day only.'),
        (3, 'Edges that keep the same clock time all year are a good test of your own clock. A transmitter that always rests at seven should always seem to rest at seven.')], 2))
    S.append(L.scene('A survey of many days', prog, _live(L, win, 'SurveyWindow', caption='The survey window'), [
        (2, 'A survey does this for as many days as you like. It lists every change, with its size, its points, and the flare that fits.'),
        (3, 'Double-click a line, and that day opens, so that you can judge for yourself.')], 2))
    j = (dd.tb > t0 + 11.3*3600) & (dd.tb < t0 + 14*3600); sm = lambda w: m.smooth_display(dd.vb, 60, dict(smooth_min=30, smooth_method=w))[j]
    S.append(L.scene('Smooth, but not too smooth', sim, L.Line(dd.tb[j], [(dd.vb[j], 'as measured'), (sm('Moving average'), 'average'), (sm('Running median'), 'median'), (sm('Gaussian'), 'Gaussian')], 'Time (UT)', 'Signal (receiver units)', 'The same flare, smoothed over 30 minutes', xfmt='time'), [
        (2, 'Smoothing changes the drawing, and never the detection. An average is simple, but it rounds a sharp start. A median removes spikes, and keeps steps. A Gaussian gives the calmest curve.'),
        (3, 'All of them have a price. Smooth over a longer time than the rise of a flare, and the flare begins to disappear.')], 3))
    rate = np.full(len(dd.tb), np.nan); q = m.nan_running(dd.vclean, 3, 'mean'); rate[3:] = (q[3:] - q[:-3])/3.
    S.append(L.scene('Other ways to see a change', sim, L.Line(dd.tb, [(m.smooth_display(dd.z, 60, dict(smooth_min=5)), 'z-score')], 'Time (UT)', 'Times the usual scatter', 'How unusual is each minute?', xfmt='time'), [
        (3, 'The lower panel has five views. This one, the z-score, divides each change by the usual scatter at that time of day. It answers one question: how unusual is this?'),
        (3, 'Another shows how fast the signal changes. It picks out sudden starts, and ignores slow drift.', L.Line(dd.tb, [(1000*rate, 'change per minute')], 'Time (UT)', 'Thousandths per minute', 'Rate of change over three minutes', xfmt='time'))], 3))
    grid, y, step, gap = m.prepare_series(dd.tb, dd.vclean, 60., 'linear'); tt, f, P = m.spectrogram(y, step, 5400); f3 = f <= .0083
    S.append(L.scene('Rhythms in the signal', prog, _live(L, win, 'FFTWindow', caption='Time series and FFT'), [
        (2, 'A Fourier transform asks which rhythms a signal contains. A machine on a timer gives a sharp peak. The ionosphere gives a long slope: slow changes are large, and fast ones are small.'),
        (3, 'Before that, remove the trend. And for recordings full of gaps, choose Lomb-Scargle, which needs no even spacing.'),
        (3, 'The spectrogram does the same in short pieces. A sudden event contains every rhythm at once, so the flare stands up as a bright column.', L.Heat(np.log10(np.maximum(P[f3][::-1], 1e-9)), (grid[0] + tt[0], grid[0] + tt[-1]), (1000*f[f3][-1], 1000*f[f3][0]), 'Time (UT)', 'Changes per 1,000 seconds', 'Power (powers of ten)', 'Spectrogram of the same day', xfmt='time'))], 3))
    S.append(L.scene('Reading a picture of a chart', ('ILL', 'how it works, drawn with invented curves'), L.Art('screenshot'), [
        (2, 'A recording need not be numbers. Some stations save only a picture of a chart, one every hour. The program finds each trace by its colour, turns it back into numbers, and joins twenty-four pictures into a day.')], 2))
    S.append(L.scene('What it can read, and what it writes', ('PROG', 'functions of the program'), L.Cards([('Reads', ['Radio-SkyPipe files, as from the UKRAA receiver', 'SuperSID files', 'Pictures of charts', 'Plain tables']), ('Compares', ['Days, stations and receivers', 'Flares from NOAA', 'Seasons and trends']), ('Writes', ['Day reports', 'Draft paper, slides and poster', 'Tables and pictures'])]), [
        (2, 'It reads the files of the UKRAA receiver, SuperSID files, plain tables, and pictures of charts. It compares days, stations and whole receivers.'),
        (3, 'And it can write a day report, a draft paper, slides, or a poster, with a note of every setting that was chosen.')], 2))
    S.append(L.scene('Know the limits', ('PROG', 'limits of the method'), L.Cards([('Your clock', ['One hour wrong, and nothing matches', 'Beware of summer time']), ('Your days', ['Load the neighbours too', 'One day alone has no usual day']), ('Still your judgement', ['A match adds 15 points', 'Points are a guide, not a chance', 'Two changes at once can hide each other'])]), [
        (1, 'Some advice. Check the clock of your receiver first: one wrong hour, and no flare will fit. And load the days around the one you study, or there is no usual day to compare with.'),
        (2, 'A flare at the right time adds fifteen points to a change. So when you ask whether matches are luck, use the points from before the match. The survey does.')], 2))
    S.append(L.scene('Three ways to run it', ('PROG', 'editions of the program'), L.Cards([('Standalone', ['One Python program', 'Can build an offline installer']), ('GNU Radio', ['The whole program', 'in one flowgraph']), ('Small blocks', ['118 small blocks', 'See and change every step'])]), [
        (3, 'There are three editions: one for Python alone, one for GNU Radio, and one that is divided into 118 small blocks, where every step can be seen and changed.')], 3))
    return S

# ------------------------------------------------------------------------------------------------ the results
_WARN = [('Signal drops', 'the signal dropped to nothing and came straight back'), ('Sudden steps', 'the level jumped in sudden steps'), ('Transmitter off', 'the transmitter was silent, or the signal lost, for a while'), ('Almost no variation', 'the signal hardly changed all day'),
         ('Only', 'a large part of the day is missing'), ('Signal at the input', 'the receiver reached its limit'), ('Many spikes', 'there were many short spikes'), ('No quiet-day', 'there were too few days to compare with'), ('SID candidate', 'some changes stand beside a switch or a break')]
def _results(L, win):
    app = _app(win); dd = getattr(app, 'dd', None)
    if dd is None: raise L.NoData('Open a folder of VLF recordings first, and choose a day. The results film describes the day on the screen, and the last survey, if there is one.')
    k = (id(dd), id(app.survey), id(dd.goes), len(dd.events))
    if _KEEP.get('rk') != k: _KEEP['rs'] = _measure(L, win, app, dd); _KEEP['rk'] = k
    return [dict(q, say=list(q['say'])) for q in _KEEP['rs']]
def _place(site):
    q = site.split(',')[-1].strip(); return ('the ' if q in ('UK', 'USA') else '') + q
def _others(L, m, app, dd, ref):
    """the same day at the other stations: [(name, share of the largest change, time, change in units of its own noise, daylight)]; at most six stations and eight seconds"""
    import time
    out, T = [], time.time()
    try:
        for i, name in m.stations_on_day(app.lib, dd.date)[:7]:
            if name == app.channel_name or time.time() - T > 8 or len(out) >= 5: continue
            q, g = m.analyse_station(app.lib, dd.date, i, dict(app.settings), dd.goes)
            if q.resid is None or np.isfinite(q.resid).sum() < 300: continue
            a, b = ref.start - 300, ref.end if ref.end - ref.start < 5400 else ref.start + 5400; w = (q.tb >= a) & (q.tb <= b); x = m.nan_running(q.resid, 5, 'median'); pre = np.nanmedian(x[(q.tb >= ref.start - 1200) & (q.tb < ref.start - 60)]); h = x[15:] - x[:-15]; lit = q.daylight[15:] >= .5; s = m.robust_sigma(h[lit]) if np.isfinite(h[lit]).sum() > 30 else m.robust_sigma(h)
            v = np.where((q.tb >= ref.start - 120) & (q.tb <= ref.peak + 900), np.abs(x - pre), np.nan); j = int(np.nanargmax(v)) if np.isfinite(v).any() else None
            if j is not None and np.isfinite(s) and s > 0: out.append((lib_name(app, name), q.tb[w], x[w] - pre, float(v[j]/s), float(q.daylight[j])))
    except Exception as e: print('film: other stations: %s' % e)
    return out
def lib_name(app, name): return (app.lib.station_base(name) or name).replace('(raw)', '').strip()[:18]
def _flat(dd):
    """[(from, to)] where the recording hardly moves for an hour or more: a transmitter, a receiver or a cable that had stopped. Such a stretch is no signal"""
    v = np.asarray(dd.vclean, float); w = 45
    if len(v) < 4*w or np.isfinite(v).sum() < 4*w: return []
    W = np.lib.stride_tricks.sliding_window_view(v, w); r = W.max(1) - W.min(1); g = r[np.isfinite(r)]; a, b = np.nanpercentile(v, [5, 95])
    if len(g) < 4*w: return []
    k = np.where(np.isfinite(r) & (r <= .1*np.percentile(g, 75)) & (r <= .01*(b - a) + 1e-12))[0]; o = []
    for i in k:
        if o and i <= o[-1][1] + 1: o[-1][1] = i + w - 1
        else: o.append([i, i + w - 1])
    return [(dd.tb[i], dd.tb[j]) for i, j in o if j - i >= 59]
def _marks(ev, t0):
    """the four best changes; a label only where the next better one, and the legend at the right, are far enough away for its words"""
    o = []
    for e in sorted(ev, key=lambda q: -q.score)[:4]: o.append((e.peak, '%d points' % round(e.score) if all(abs(e.peak - q[0]) > 7800 for q in o if q[1]) and e.peak < t0 + 63000 else ''))
    return o
def _measure(L, win, app, dd):
    import copy
    m = _mod(win); flat = _flat(dd)
    if flat:                                                                         # the film's own copy of the day, without the stretches that hold no signal
        dd = copy.copy(dd); hole = np.zeros(len(dd.tb), bool)
        for q in flat: hole |= (dd.tb >= q[0]) & (dd.tb <= q[1])
        dd.vclean = np.where(hole, np.nan, dd.vclean); dd.resid = np.where(hole, np.nan, dd.resid) if dd.resid is not None else None
    n = L.num; G = app.geom; tx = G.tx; date = L.day(dd.tb[0] + 60); fin = np.isfinite(dd.vclean); cov = float(np.isfinite(dd.vb).mean()); S = []; lines = []
    if fin.sum() < 60: raise L.NoData('There is almost no signal on this day for this station. Choose another day, or another station.')
    real = ('DATA', '%s, %s kHz, %s' % (tx[0], n(tx[1], 4), date)); good = _good(dd); gone = [e for e in good if np.isfinite(dd.resid[(dd.tb >= e.start) & (dd.tb <= e.peak)]).mean() < .7] if flat else []; good = [e for e in good if e not in gone]; nd = len(app.dates or [1]); ns = len(app.lib.channel_names()); qdc = len(dd.qdc_days or []) >= 3 and 'running median' not in (dd.qdc_note or ''); lit, dark = dd.daylight >= .999, dd.daylight <= .001
    # ---- what is loaded
    D = app.dates or [dd.date]; S.append(L.scene('What was recorded', real, L.Facts([('{:,}'.format(nd), 'days loaded' if nd > 1 else 'day loaded')] + ([('%d' % ns, 'stations')] if ns > 1 else []) + [('%s kHz' % n(tx[1], 4), 'the signal in this film'), ('%d%%' % round(100*cov), 'of this day has data')]), [
        (1, 'This film looks at %s, and at a transmitter in %s, on %s kHz.' % (date, _place(tx[2]), n(tx[1], 4))),
        (2, 'In the program, %s of recordings are loaded%s.' % (L.count(nd, 'day'), (', from %s to %s' % tuple('%d %s' % (q.day, q.strftime('%B %Y')) for q in (D[0], D[-1])) if nd > 1 else '') + (', with %d stations' % ns if ns > 1 else '')))], 2))
    # ---- the day
    a, b = (np.nanmedian(dd.vclean[q]) if (q & fin).sum() > 30 else np.nan for q in (lit, dark)); say = []
    say.append((1, ('Here is the whole day, from midnight to midnight.' if cov > .97 else 'Here is the day. The program has data for %d%% of it.' % round(100*cov)) + (' The second line is a usual day: the median of %d days around it.' % len(dd.qdc_days) if qdc else ' There are too few other days, so the second line is only the slow part of this day itself.')))
    if np.isfinite(a) and np.isfinite(b) and b:
        ch = 100*(a/b - 1); say.append((1, 'By day, the signal was %d%% %s than at night. That is the ionosphere at work: sunlight builds a lower layer, and the path of the wave changes.' % (round(abs(ch)), 'stronger' if ch > 0 else 'weaker') if 10 <= abs(ch) < 400 else 'By day, the signal was more than four times as strong as at night.' if ch >= 400 else 'By day and by night, the signal was nearly the same strength. On some paths, that is normal. On others, it is a reason to check the antenna.'))
    if dd.tx_off: say.append((2, 'For %s, the transmitter was silent, or the signal was lost. The program leaves that time out.' % L.span(sum(q[1] - q[0] for q in dd.tx_off))))
    if flat: q = max(flat, key=lambda z: z[1] - z[0]); say.append((1, 'From %s to %s, the recording hardly moves%s. There was no signal then: the transmitter, the receiver, or a cable, had stopped. This film leaves it out.' % (L.clock(q[0]), L.clock(q[1]) if q[1] - dd.tb[0] < 86280 else 'midnight', ', and it is as still at other times too' if len(flat) > 1 else '')))
    S.append(L.scene('One day of a distant signal', real, _p_day(L, dd, date), say))
    # ---- the Sun
    H = 90 - G.mid_sza(dd.tb); r = float(np.corrcoef(H[fin], dd.vclean[fin])[0, 1]) if np.nanstd(dd.vclean) > 0 else 0.; w = m.nan_running(dd.vclean, 11, 'median'); lim = float(np.nanpercentile(np.abs(dd.resid), 99)) if np.isfinite(dd.resid).any() else 1.
    S.append(L.scene('The Sun above the path', real, L.Cloud((dd.tb - dd.tb[0])/3600., H, w, c=dd.resid, t=dd.tb, tlabels=[(q, L.clock(q) + ' UT') for q in dd.tb[::30]], xlabel='Hour (UT)', ylabel='Height of the Sun (°)', zlabel='Signal', clabel='Difference from usual', caption='Time, the height of the Sun over the middle of the path, and the signal', cmap='coolwarm', lim=(-lim, lim), size=6, spin=(-62, 24)), [
        (2, 'The same day in space: the hour, the height of the Sun over the middle of the path, and the strength of the signal. The colour is the difference from a usual day.'),
        (2, 'When the Sun climbs, this signal %s.' % ('climbs with it' if r > 0 else 'falls') if abs(r) > .5 else 'This signal does not simply follow the Sun. One wave runs along the ground, another comes back from above, and together they can add or cancel.')], 2))
    # ---- what is left
    say = [(1, 'Take the usual day away, and this is left. The pale band is the ordinary scatter from day to day.' if qdc else 'Take the slow part away, and this is left.')]
    say.append((1, 'In daylight, %s out as %s.' % (('one change stands', 'a possible SID') if len(good) == 1 else ('%d changes stand' % len(good), 'possible SIDs')) if good else 'In daylight, no change stands out as a SID.' + ('' if flat else ' Either the Sun was quiet, or its flares were too weak for this path.'))); bad = [e for e in dd.events if e not in good and e not in gone]
    if gone: say.append((1, '%s where there was no signal, so this film does not count %s.' % ('One more change falls' if len(gone) == 1 else '%d more changes fall' % len(gone), 'it' if len(gone) == 1 else 'them')))
    if bad: say.append((2, 'The program also looked at %s, and set %s aside: too weak, in the dark, near sunrise or sunset, or the work of a machine.' % (L.count(len(bad), 'other change'), 'it' if len(bad) == 1 else 'them')))
    sm = m.smooth_display(dd.resid, 60, dict(smooth_min=5)); S.append(L.scene('What is unusual', real, L.Line(dd.tb, [(sm, 'signal minus usual day')], 'Time (UT)', 'Difference', '5-minute averages' + (', with the changes that stand out' if good else ''), xfmt='time', band=(-2*dd.qsig, 2*dd.qsig) if qdc and dd.qsig is not None else None, vlines=_marks(good, dd.tb[0])), say)); lines.append(('%d' % len(good), 'possible SID' + ('s' if len(good) != 1 else '')))
    # ---- the strongest
    best = max(good, key=lambda q: (round(q.score), float(np.nan_to_num(q.flare.get('flux', 0))) if q.flare is not None else 0., q.score)) if good else None; known = dd.goes is not None and (dd.goes.has_catalogue() or len(dd.goes.flares) > 0)
    if best is not None:
        e = best; say = [(1, 'This is the strongest of them. ' * (len(good) > 1) + 'At %s universal time, the signal began to %s. After %s it turned%s.' % (L.clock(e.start), 'rise' if e.sign > 0 else 'fall', L.span(60*max(1, e.rise_min)), ', and it had not come back when the program stopped following it' if e.no_return else ', and it came back in %s' % L.span(60*max(1, e.decay_min))))]
        if not e.no_return: say.append((2, 'It went quickly, and came back slowly. That is how the upper air answers a flare.' if e.decay_min >= 1.5*e.rise_min else 'But it came back nearly as fast as it went. After a flare, the return is usually slower.'))
        near = [f for f in dd.goes.flares if e.start <= f['peak'] <= e.peak + 600] if e.flare is None and getattr(dd, 'goes', None) is not None else []; near.sort(key=lambda f: -np.nan_to_num(f.get('flux', 0)))
        if e.flare is not None:
            f = e.flare; lag = e.lag_min; say.append((1, 'And the Sun? Satellites saw a flare of class %s, brightest at %s.' % (f['cls'], L.clock(f['peak'])) + (' The signal turned %s later. A few minutes are usual, so this match deserves a second look.' % L.span(60*lag) if lag > 15 else ' The signal turned %s later.' % L.span(60*lag) if lag >= 1 else ' The signal turned in the same minute.' if lag > -1 else ' But the signal turned %s earlier. That is too soon, so the clock, or the match, deserves a second look.' % L.span(-60*lag) if lag < -3 else ' The signal turned %s earlier, which is within the error of such times.' % L.span(-60*lag))))
            lines.append((f['cls'], 'the flare that fits'))
        elif near: say.append((1, 'A flare of class %s was at its brightest at %s. But the signal had begun to change well before that flare, so the program does not count it as the cause.' % (near[0]['cls'], L.clock(near[0]['peak']))))
        elif known: say.append((1, 'But no flare is listed for that time. So the cause may be closer to home, or a different one altogether.'))
        else: say.append((1, 'No list of flares is loaded, so this remains a candidate. The button Get GOES fetches the list.'))
        say.append((3, 'The program gives it %d points out of a hundred.' % round(e.score) + (' Fifteen of them are for the flare.' if e.flare is not None and e.score - e.base_score >= 14.5 and e.score < 100 else ''))); S.append(L.scene('The strongest change', real, _p_event(L, dd, e, 'The change, turned upwards' + (', and the X-rays' if known and len(dd.goes.t) else '')), say))
    # ---- the flares of the day
    fr = [q for q in (dd.flare_response or []) if q['daylight'] >= .5 and np.isfinite(q['z']) and not any(a - 300 <= q['flare']['peak'] <= b for a, b in flat)]
    if known:
        nf = len(dd.goes.flares); seen = [q for q in fr if q['seen']]; big = sorted(fr, key=lambda q: -(q['flare']['flux'] if np.isfinite(q['flare'].get('flux', np.nan)) else 0))[:8]; big.sort(key=lambda q: q['flare']['peak'])
        if fr:
            top = max(fr, key=lambda q: q['flare']['flux'] if np.isfinite(q['flare'].get('flux', np.nan)) else 0); say = [(1, 'On this day, the satellites listed %s. %s while this path was in daylight%s.' % (L.count(nf, 'flare'), 'It came' if nf == 1 else 'All of them came' if len(fr) == nf else '%d came' % len(fr), ', and there was a signal' if flat else '')),
                (1, ('Around %s, the signal changed clearly.' % ('none of them' if not seen else 'that one' if nf == 1 else 'all of them' if len(seen) == len(fr) else '%d of them' % len(seen)) if seen else 'The signal did not change clearly around any of them.') + (' The strongest was of class %s%s.' % (top['flare']['cls'], ', and %s' % ('it left its mark' if top['seen'] else 'even that one left no clear mark')) if len(fr) > 1 else ''))]
            S.append(L.scene('The flares of the day', real, L.Bars(['%s  %s' % (q['flare']['cls'], L.clock(q['flare']['peak'])) for q in big], [abs(q['z']) for q in big], ylabel='Change of the signal (times its noise)', caption='The strongest flares, and how clearly the signal changed', hline=(3, 'clear change')), say + [(3, 'A change near a flare is not yet a proof. The signal wanders by itself, too.')], 2))
        elif nf: S.append(L.scene('The flares of the day', real, L.Facts([('%d' % nf, 'flares listed' if nf > 1 else 'flare listed'), ('0', 'while the path was lit')]), [(2, 'The satellites listed %s, but none while this path was in daylight and the receiver was working. In the dark, a flare leaves no mark here.' % L.count(nf, 'flare'))], 3))
        else: S.append(L.scene('The flares of the day', real, L.Facts([('0', 'flares listed')]), [(2, 'The satellites listed no flare on this day.' + (' So whatever moved the signal, it was not one that made the list.' if good else ' That fits what the receiver saw.'))], 3))
    # ---- other stations
    if best is not None and ns > 1:
        O = _others(L, m, app, dd, best)
        if O:
            W = (dd.tb >= best.start - 300) & (dd.tb <= (best.end if best.end - best.start < 5400 else best.start + 5400)); T = dd.tb[W]; own = m.nan_running(dd.resid, 5, 'median')[W]; own = own - own[0] if np.isfinite(own[0]) else own; C = [(own/(np.nanmax(np.abs(own)) or 1.), 'this station')] + [(np.interp(T, t, y/(np.nanmax(np.abs(y)) or 1.), left=np.nan, right=np.nan), nm) for nm, t, y, z, dl in O]; lt = [q for q in O if q[4] >= .5]; yes = [q for q in lt if q[3] >= 3]
            S.append(L.scene('Did others feel it too?', real, L.Line(T, C[:5], 'Time (UT)', 'Share of its own largest change', 'The same minutes on other paths', xfmt='time'), [
                (1, 'A flare lights the whole day side of the Earth. So other stations should feel it at the same moment.'),
                (1, 'None of the other paths was in daylight, so they cannot tell us.' if not lt else 'Of %s in daylight, %s changed clearly as well. %s' % (L.count(len(lt), 'other path'), 'none' if not yes else 'all' if len(yes) == len(lt) and len(lt) > 1 else 'it' if len(lt) == 1 else str(len(yes)), 'That speaks for the Sun.' if len(yes)*2 >= len(lt) else 'That is a reason for doubt.') if len(lt) > 1 or yes else 'The one other path in daylight did not change clearly. That is a reason for doubt.')], 2))
    # ---- the days around it
    A = dd.qdc_rows
    if qdc and A is not None and len(A) >= 4:
        o = sorted(range(len(A)), key=lambda i: dd.qdc_days[i]); days = [dd.qdc_days[i] for i in o]; rows = [A[i] for i in o]; j = sum(q < dd.date for q in days); days.insert(j, dd.date); rows.insert(j, dd.vclean); med = np.nanmedian(np.vstack(A), 0); cc = []
        for q in A:
            z = np.isfinite(q) & np.isfinite(med)
            if z.sum() > 300 and np.std(q[z]) > 0: cc.append(float(np.corrcoef(q[z], med[z])[0, 1]))
        c = float(np.median(cc)) if cc else 0.; S.append(L.scene('The days around it', real, _land(L, None, rows, days, '%d days, one behind the other' % len(days)), [
            (1, 'Now put the neighbouring days one behind the other. Whatever runs through all of them, like a ridge or a valley, belongs to sunrise, sunset, and the daily life of the transmitter.'),
            (1, 'These days are much alike, so the usual day is a firm yardstick.' if c > .85 else 'These days share a pattern, but they also differ. The usual day is a fair yardstick, no more.' if c > .5 else 'These days have little in common. So the usual day is a weak yardstick here, and small changes should not be trusted.')], 2))
    # ---- the survey
    R = app.survey
    if R and len(R.get('dates', [])) >= 2: S += _survey(L, m, R, lines, tx)
    # ---- trust
    W = []
    for sev, ti, _ in dd.warnings: W += [w for key, w in _WARN if key in ti][:1]
    if flat: W.insert(0, 'there was no signal for %s' % L.span(sum(q[1] - q[0] for q in flat)))
    hi = any(q[0] == 'high' for q in dd.warnings) or bool(flat); say = [(1, 'How far can we trust this day? ' + ('The program found nothing wrong with the recording itself.' if not W else 'With care: %s.' % W[0] if len(W) == 1 else 'With care: %s, and %s.' % (', '.join(W[:-1][:2]), W[-1] if len(W) < 4 else W[2])))]
    if hi: say.append((2, 'Such things can imitate a flare, or hide one. Look at the trace before you count anything from it.'))
    say.append((2, 'All times come from the clock of the recorder. If it was an hour wrong, because of summer time, no flare would fit.')); S.append(L.scene('How far can we trust it?', ('DATA', 'checked by the program'), L.Cards([('The recording', [q[0].upper() + q[1:] for q in W[:3]] or ['No fault found']), ('The yardstick', ['%d days around it' % len(dd.qdc_days) if qdc else 'Too few days around it']), ('The flares', ['List loaded' if known else 'No list loaded', 'X-ray curve loaded' if known and len(dd.goes.t) else 'No X-ray curve'])]), say, 2))
    if len(lines) >= 2: S.append(L.scene('In short', real, L.Facts([(date.rsplit(' ', 1)[0], 'the day')] + lines[:5]), [(2, 'In short: one day, one distant transmitter, and %s.' % ('no sign of the Sun that we could count on' if not good else 'a change that came with a flare' if best.flare is not None else 'a change that still needs an explanation'))], 3))
    return S
def _survey(L, m, R, lines, tx):
    """what the last survey says"""
    s = m.survey_stats(R); D = R['dates']; n = L.num; S = []; real = ('DATA', 'the last survey: %s' % L.count(len(D), 'day')); g = s['good']; mt = s['matched']; dm = lambda q: '%d %s' % (q.day, q.strftime('%B %Y'))
    say = [(1, 'The last survey covered %s, from %s to %s. It found %s that look like SIDs.' % (L.count(len(D), 'day'), dm(D[0]), dm(D[-1]), L.count(len(g), 'change')) if g else 'The last survey covered %s, from %s to %s. It found no change that looks like a SID.' % (L.count(len(D), 'day'), dm(D[0]), dm(D[-1]))), ]
    if R.get('partial'): say.append((2, 'It was stopped early, so it does not cover all the days that were asked for.'))
    if g and s['have_goes']: say.append((1, 'None of them came at the time of a flare.' if not mt else ('All of them' if len(mt) == len(g) else '%d of them' % len(mt)) + ' came at the time of a flare.'))
    if len(g) >= 8:
        x = np.array([m.day_start(d) for d, _ in g]); h = np.array([(e.peak - m.day_start(d))/3600. for d, e in g]); pic = L.Cloud(x, h, [e.score for _, e in g], c=[0 if e.flare is None else max(0, math.log10(e.flare['flux']) + 7) if np.isfinite(e.flare.get('flux', np.nan)) and e.flare['flux'] > 0 else 1 for _, e in g], t=x, ylabel='Hour (UT)', zlabel='Points', clabel='Flare: 0 none, 1 C, 2 M, 3 X', caption='Every change that looks like a SID: day, hour and points', lim=(0, 3), size=10, spin=(-64, 30), xfmt='date')
    else: pic = L.Facts([('{:,}'.format(len(D)), 'days searched'), ('%d' % len(g), 'changes like SIDs' if len(g) != 1 else 'change like a SID')] + ([('%d' % len(mt), 'with a flare')] if s['have_goes'] else []))
    S.append(L.scene('Many days together', real, pic, say)); lines.append(('%d' % len(g), 'in the survey of %s' % L.count(len(D), 'day'))); eff = [(c, s['eff'][c]) for c in 'BCMX' if s['eff'][c][1]]
    if eff and sum(q[1] for _, q in eff) >= 3:
        c, q = eff[-1]; P = [100.*v[2] for _, v in eff]; say = [(1, 'How many flares does this path show? Of %s of class %s, the signal answered %s.' % (L.count(q[1], 'flare'), c, 'none' if q[0] == 0 else 'all' if q[0] == q[1] and q[1] > 1 else str(q[0])))]
        if q[1] < 20: say.append((2, 'That is a small number. The true share could lie anywhere between %d and %d%%.' % (round(100*q[3]), round(100*q[4]))))
        if len(eff) > 1: say.append((2, 'For class %s, ten times weaker, it was %d%%.' % (eff[-2][0], round(P[-2]))) if 'BCMX'.index(c) - 'BCMX'.index(eff[-2][0]) == 1 else (3, 'For class %s it was %d%%.' % (eff[-2][0], round(P[-2]))))
        S.append(L.scene('Which flares are seen?', real, L.Bars(['Class %s' % c for c, _ in eff], P, err=[50.*(v[4] - v[3]) for _, v in eff], ylabel='Flares with an answer (%)', caption='Flares while the path was lit, with the 95% range', fmt='{:.0f}'), say, 2))
    if 'table' in s and sum(s['table'][:4]) >= 40 and s['table'][0] + s['table'][1] >= 5 and s['table'][0] + s['table'][2] >= 5:
        a, b, c, d = s['table'][:4]; p = s['table'][-1]; more = a/float(a + b) > c/float(max(1, c + d)); S.append(L.scene('More than coincidence?', real, _p_table(L, s, '{:,} half hours of daylight'.format(a + b + c + d)), [
            (1, 'Could it all be luck? Cut the daylight into half hours. When a flare begins, a change begins in the same half hour in %s%% of the cases. Without a flare, in %s%%.' % (n(100.*a/(a + b), 2), n(100.*c/max(1, c + d), 2))),
            (1, 'The odds of such a difference by chance are %s. ' % _chance(p) + 'The link is real.' if p < .01 and more else 'Chance could do that. So this survey does not prove a link, and it does not rule one out.')], 2))
    if 'lag' in s and len(s['pairs']) >= 5:
        lo, hi = s['lag'][1:]; lags = np.array([q[2] for q in s['pairs']]); e = np.arange(math.floor(lags.min()/5)*5, math.ceil(lags.max()/5)*5 + 5.1, 5); hst = np.histogram(lags, e)[0]
        if len(hst) <= 14: S.append(L.scene('The delay', real, L.Bars(['%d' % q for q in e[:-1] + 2.5], hst, ylabel='Matches', caption='Minutes from the peak of the X-rays to the turn of the signal (middle of each 5 minutes)'), [
            (2, 'Typically, the signal turned %s the X-rays peaked. %s' % ('%s after' % L.span(60*s['lag'][0]) if s['lag'][0] >= .5 else 'just when' if s['lag'][0] > -.5 else '%s before' % L.span(-60*s['lag'][0]), 'Electrons need that time to build up, and to disappear.' if 1 <= lo and hi < 15 else 'The spread is wide, so some of these matches are probably luck.' if hi - lo > 6 else 'An early answer is a hint that the clock was wrong, or that some matches are luck.' if hi < 0 else ''))], 3))
    ep = _epoch(m, R) if s['have_goes'] else None
    if ep and ep['n'] >= 5 and len(ep['random']): S.append(L.scene('All flares added together', real, _p_epoch(L, ep, '%s of class C1 or more, lined up on their peak' % L.count(ep['n'], 'flare')), [
            (2, 'Line up all %d flares on the peak of their X-rays, and average the signal.' % ep['n'] + (' The average rises clearly above what ordinary moments give. So the signal answers flares, even where no single one stands out.' if ep['p'] < .01 and ep['obs'] > np.median(ep['random']) else ' The average is no different from ordinary moments. In these days, flares left no common mark.'))], 3))
    if len(D) >= 8:
        q = [d for d in D if np.isfinite(R['resid'][d][1]).sum() > 300]
        if len(q) >= 8:
            Z = np.vstack([np.interp(np.arange(288)*300. + 150, R['resid'][d][0] - m.day_start(d), np.where(np.isfinite(R['resid'][d][1]), R['resid'][d][1], 0), left=0, right=0) for d in q]); lim = float(np.percentile(np.abs(Z), 97)) or 1.; S.append(L.scene('A map of the surprises', real, L.Heat(Z, (0, 24), (m.day_start(q[0]), m.day_start(q[-1])), 'Hour of the day (UT)', '', 'Difference from usual', '%s: what was left after the usual day was taken away' % L.count(len(q), 'day'), cmap='coolwarm', lim=(-lim, lim), yfmt='date'), [
                (3, 'Here is every surprise of the survey on one map. A flare is a short dash in a single day. A stripe that comes back at the same hour, day after day, is the work of people, or of sunrise and sunset.')], 3))
    return S

def pack(L):
    return dict(name='VLF Analyser', version='V2.5 BETA', tagline='Solar flares, seen through the ionosphere', credits='GNU AGPL-3.0. Flares and X-rays: NOAA (NCEI, SWPC) and HEK (LMSAL). Reads files of Radio-SkyPipe, SuperSID (Stanford SOLAR Center) and Spectrum Lab pictures', near=['Report'],
        hint='The results film describes the day on the screen, and the last survey, if you have made one.', tour=lambda win: [dict(q, say=list(q['say'])) for q in _KEEP.setdefault('tour', None) or _KEEP.update(tour=_tour(L, win)) or _KEEP['tour']], results=lambda win: _results(L, win),
        opening={'tour': [(1, 'Far below the music and the voices, there are radio signals that cross whole continents, and sink into the sea. They are meant for submarines. But when the Sun erupts, they tell us about that, too.'), (2, 'This is VLF Analyser, from Lichfield Radio Observatory. It searches recordings of those signals for the mark of solar flares.')],
                 'results': [(1, 'Day and night, a distant transmitter sends its signal over land and sea. High above, the Sun is changing the road that it takes. This is what one receiver noticed.')]},
        closing={'tour': [(1, 'VLF Analyser is amateur-made, and always a beta. Try it on your own recordings, and check what it tells you.'), (2, 'All you need is a coil of wire, a simple receiver, and a star that never sits still.')],
                 'results': [(1, 'VLF Analyser is amateur-made, and always a beta. Check anything important in another way.')]},
        bridge=[(1, 'So much for the program. Now, the recordings that are loaded in it.')])
'''


if __name__ == "__main__":
    raise SystemExit(main())
