# VLF Analyser V2.5 BETA - whole data set analysis (batch)
# Author: Andrew Thornett. Free software under the GNU AGPL-3.0, with NO WARRANTY.
# BETA software: provided free, with no warranty and no liability; use it at your own risk.
# Please report any problem to contact@astronomy.me.uk.
#
# Runs VLF Analyser's own analysis (the same code as the program, read from VLF_Analyser_V2.x.py next to this
# file) on every day of every station of every receiver, matches each day with the GOES flare list, and writes the
# results as CSV files into OUT. A window asks for the folder of each receiver's recordings (V2.5). It can be stopped
# and started again: days already done are not repeated.
import os, re
import sys
import csv
import json
import time
import types
import pickle
import datetime as dt
import traceback
import multiprocessing as mp
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
def _find_prog():
    # VLF Analyser itself: next to this script, else in ..\Standalone; the newest version found is used
    import glob
    c = glob.glob(os.path.join(HERE, "VLF_Analyser_V*.py")) or \
        glob.glob(os.path.join(HERE, "..", "Standalone", "VLF_Analyser_V*.py"))
    def ver(f):
        m = re.search(r"V(\d+)\.(\d+)", os.path.basename(f))
        return (int(m.group(1)), int(m.group(2))) if m else (0, 0)
    return max(c, key=ver) if c else os.path.join(HERE, "VLF_Analyser_V2.5.py")


PROG = _find_prog()

# The receivers: name in the results, name in the window, and what their files are. A window asks for their folders.
RECEIVERS = [
    ("UKRAA", "UKRAA VLF receiver", "Radio-SkyPipe files (.spd)"),
    ("SuperSID", "SuperSID", "SuperSID text files (.csv or .txt)"),
    ("LRO loop", "Loop antenna", "Spectrum Lab screenshots (.jpg or .png)"),
]
SOURCES = []                                    # [receiver, [folders, best first]]: filled in by the window
if os.environ.get("VLF_SOURCES_JSON"):          # no window: read the folders from this file (for testing)
    SOURCES = json.load(open(os.environ["VLF_SOURCES_JSON"], encoding="utf-8"))
OUT = os.environ.get("VLF_OUT") or os.path.join(HERE, "results")
EPOCH = list(range(-60, 181, 5))          # minutes from the flare peak for the superposed-epoch windows
CHUNK_DAYS = 20


def load_engine():
    if "vlfeng" in sys.modules:
        return sys.modules["vlfeng"]
    src = open(PROG, encoding="utf-8").read()
    cut = src.find("\nimport tkinter")
    mod = types.ModuleType("vlfeng")
    mod.__file__ = PROG
    sys.modules["vlfeng"] = mod
    exec(compile(src[:cut] if cut > 0 else src, PROG, "exec"), mod.__dict__)
    return mod


def log(msg):
    line = "%s  %s" % (time.strftime("%Y-%m-%d %H:%M:%S"), msg)
    print(line, flush=True)
    with open(os.path.join(OUT, "progress_log.txt"), "a", encoding="utf-8") as f:
        f.write(line + "\n")


# ------------------------------------------------------------------ worker side
_W = {}


def _init(libfile):
    import warnings
    warnings.simplefilter("ignore")
    E = load_engine()
    with open(libfile, "rb") as f:
        _W["libs"] = pickle.load(f)
    _W["E"] = E
    _W["S"] = E.load_settings()


def _f(x, nd=6):
    try:
        x = float(x)
        return "" if x != x else round(x, nd)
    except Exception:
        return ""


def work_chunk(task):
    """task: (chunk id, receiver kind, source index, [dates], {date: [station bases to skip]})"""
    cid, kind, si, dates, skip = task
    E, S = _W["E"], _W["S"]
    lib = _W["libs"][(kind, si)]
    out = {"days": [], "flares": [], "sids": [], "epoch": [], "errors": []}
    import numpy as np
    for ds in dates:
        d = dt.date.fromisoformat(ds)
        try:
            g = E.get_goes_day(d, S)
        except Exception as e:
            g = None
            out["errors"].append("%s GOES: %s" % (ds, e))
        try:
            stations = E.stations_on_day(lib, d)
        except Exception as e:
            out["errors"].append("%s %s stations: %s" % (ds, kind, e))
            continue
        for k, name in stations:
            base = lib.station_base(name)
            if base in skip.get(ds, ()):
                continue
            try:
                dd, geom = E.analyse_station(lib, d, k, S, g)
            except Exception as e:
                out["errors"].append("%s %s %s: %s" % (ds, kind, base, e))
                continue
            q = dd.quality or {}
            good = [e for e in dd.events if e.score >= 45 and not getattr(e, "artefact", "") and
                    not getattr(e, "recurring", 0) and max(e.daylight, e.daylight_peak) >= 0.5]
            fr = dd.flare_response or []
            lit = [x for x in fr if x["daylight"] >= 0.5 and np.isfinite(x["z"])]
            out["days"].append({
                "receiver": kind, "source": si, "station": base, "date": ds, "tx": dd.tx[0] if dd.tx else "",
                "tx_khz": dd.tx[1] if dd.tx else "", "path_km": _f(geom.length_km, 1), "units": dd.units,
                "coverage": _f(q.get("coverage", 0), 3), "flat": int(bool(q.get("flat"))),
                "tx_off_min": _f(sum(b - a for a, b in dd.tx_off) / 60.0, 1),
                "dropouts": len(dd.dropouts), "steps": len(dd.steps), "qdc_days": len(dd.qdc_days or []),
                "warn_high": sum(1 for w in dd.warnings if w[0] == "high"),
                "warn_titles": "; ".join(w[1] for w in dd.warnings if w[0] == "high")[:200],
                "cand45": len(good), "cand_matched": sum(1 for e in good if e.flare is not None),
                "flares_c_lit": sum(1 for x in lit if E.class_to_flux(x["flare"]["cls"]) >= 1e-6),
                "flares_c_lit_sid": sum(1 for x in lit if E.class_to_flux(x["flare"]["cls"]) >= 1e-6 and
                                        x["sid"] is not None),
                "goes_flares": len(g.flares) if g is not None else "",
                "goes_ok": int(bool(g is not None and g.catalogue))})
            for x in fr:
                f = x["flare"]
                sid = x["sid"]
                out["flares"].append({
                    "receiver": kind, "station": base, "date": ds, "cls": f["cls"],
                    "flux": _f(E.class_to_flux(f["cls"]), 10), "peak": E.fmt_hm(f["peak"]),
                    "peak_ut_h": _f((f["peak"] - E.day_start(d)) / 3600.0, 3), "daylight": _f(x["daylight"], 2),
                    "change": _f(x["change"]), "z": _f(x["z"], 2), "seen": int(x["seen"]),
                    "sid": int(sid is not None), "sid_score": _f(sid.score, 0) if sid is not None else "",
                    "sid_amp": _f(sid.amp) if sid is not None else "",
                    "sid_amp_db": _f(sid.amp_db, 2) if sid is not None else "",
                    "lag_min": _f(getattr(sid, "lag_min", np.nan), 1) if sid is not None else "",
                    "rise_min": _f(sid.rise_min, 1) if sid is not None else "",
                    "decay_min": _f(sid.decay_min, 1) if sid is not None else "",
                    "units": dd.units, "path_km": _f(geom.length_km, 1)})
                # superposed epoch: z of the residual around the flare peak (lit path, C1 and above)
                if x["daylight"] >= 0.5 and E.class_to_flux(f["cls"]) >= 1e-6 and dd.z is not None:
                    tt = (dd.tb - f["peak"]) / 60.0
                    zz = np.asarray(dd.z, float)
                    ok = np.isfinite(zz)
                    if ok.sum() > 100:
                        vals = np.interp(EPOCH, tt[ok], zz[ok], left=np.nan, right=np.nan)
                        row = {"receiver": kind, "station": base, "date": ds, "cls": f["cls"]}
                        row.update({"m%+d" % m: _f(v, 3) for m, v in zip(EPOCH, vals)})
                        out["epoch"].append(row)
            for r in E.goes_matched_rows(d, dd, geom, include_unmatched=True):
                fl = r["flare"]
                out["sids"].append({
                    "receiver": kind, "station": base, "date": ds, "start": E.fmt_hm(r["start"]),
                    "peak": E.fmt_hm(r["peak"]), "end": E.fmt_hm(r["end"]),
                    "start_ut_h": _f((r["start"] - E.day_start(d)) / 3600.0, 3),
                    "score": _f(r["score"], 0), "vlf_score": _f(r["vlf_score"], 0), "amp": _f(r["amp"]),
                    "units": r["units"], "snr": _f(r["snr"], 1), "rise": _f(r["rise"], 1),
                    "decay": _f(r["decay"], 1), "verdict": r["verdict"], "flare": fl["cls"] if fl else "",
                    "lag": _f(r["lag"], 1), "artefact": r["artefact"], "data_warn": r["data_warn"][:150]})
    return cid, out


# ------------------------------------------------------------------ where the recordings are
_beside = {}                                    # folder -> receivers whose recordings lie in it


def file_kind(E, p):
    """The receiver that a file comes from, or "" for a text file that does not say."""
    x = p.lower()
    if x.endswith(E.SHOT_EXT_E):
        return "LRO loop"
    if x.endswith(".spd"):
        return "UKRAA"
    return "SuperSID" if E.Library().receiver_of(p) == "SuperSID" else ""


def beside(E, d):
    """The receivers whose recordings lie in this folder (not in the folders inside it)."""
    if d not in _beside:
        fs = sorted(os.listdir(d))
        text = [f for f in fs if f.lower().endswith(E.DATA_EXT) and not f.lower().endswith(E.SHOT_EXT_E + (".spd",))]
        fs = [f for f in fs if f.lower().endswith(E.SHOT_EXT_E + (".spd",))] + text[:20]
        _beside[d] = {file_kind(E, os.path.join(d, f)) for f in fs} - {""}
    return _beside[d]


def right_kind(E, kind, p, chosen):
    """Is this file one of this receiver's? The chosen folder may hold the recordings of other receivers as well."""
    if not p.lower().endswith(E.DATA_EXT):
        return False
    k = file_kind(E, p)
    if k:
        return k == kind
    d = os.path.dirname(p)                      # another text file belongs to the recordings beside it, or else to
    top = os.path.normcase(os.path.normpath(chosen))        # those in the next folder up, but not above the chosen one
    while not beside(E, d) and os.path.normcase(os.path.normpath(d)) != top and os.path.dirname(d) != d:
        d = os.path.dirname(d)
    return kind in beside(E, d) or not beside(E, d)


def look(E, kind, folder, seconds=3.0):
    """A quick look into a folder: (can it be used?, words for the window)."""
    if not folder:
        return False, ""
    if not os.path.isdir(folder):
        return False, "This folder is not there."
    t0 = time.time()
    other = unsure = False
    for dp, dn, fn in os.walk(folder):
        dn.sort()
        tried = 0
        for f in sorted(fn):
            x, p = f.lower(), os.path.join(dp, f)
            if not x.endswith(E.DATA_EXT):
                continue
            if x.endswith(E.SHOT_EXT_E + (".spd",)) and not right_kind(E, kind, p, folder):
                other = True                                       # its name is enough to see that
                continue
            tried += 1
            if tried > 40 or time.time() - t0 > seconds:           # the others have to be opened: not thousands of them
                unsure = True
                break
            if right_kind(E, kind, p, folder):
                lib = E.Library()
                try:
                    lib._index(p)
                except Exception:
                    pass
                if lib.files:
                    return True, "Recordings found."
            else:
                other = True
        if time.time() - t0 > seconds:
            unsure = True
            break
    if unsure:
        return True, "None seen in a quick look. The whole folder is searched after you press Start."
    return False, ("Only files of another kind here." if other else "No recordings here.")


def same_folders(a, b):
    n = lambda q: [[k, [os.path.normcase(os.path.normpath(f)) for f in fs]] for k, fs in q]
    try:
        return n(a) == n(b)
    except Exception:
        return False


def results_folder(version, sources):
    """The results folder for these recordings: (folder, is there something in it to go on with?). Results of other
    folders or of another version are never mixed with these: they get a folder of their own."""
    i = 1
    while True:
        d = os.path.join(HERE, "results" + ("_%d" % i if i > 1 else ""))
        if not any(os.path.exists(os.path.join(d, f)) for f in ("folders.json", "days.csv", "chunks_done.txt")):
            return d, False
        try:
            with open(os.path.join(d, "folders.json"), encoding="utf-8") as f:
                q = json.load(f)
            if q["version"] == version and same_folders(q["folders"], sources):
                return d, True
        except Exception:
            pass
        i += 1


def ask_folders(E, start=True):
    """The window that asks where the recordings are. Returns [[receiver, [folder]], ...], or None if it was closed."""
    import tkinter as tk
    from tkinter import ttk, filedialog
    memory = os.path.join(E.app_folder(), "whole_data_set_folders.json")
    last = {}
    try:
        with open(memory, encoding="utf-8") as f:
            last = {k: v for k, v in json.load(f).items() if isinstance(v, str)}
    except Exception:
        pass
    root = tk.Tk()
    root.title("VLF Analyser %s - whole data set analysis" % E.VERSION)
    root.resizable(False, False)
    box = ttk.Frame(root, padding=16)
    box.grid()
    ttk.Label(box, text="Where are your recordings?", font=("Segoe UI", 14, "bold")).grid(row=0, column=0, columnspan=3,
                                                                                        sticky="w")
    ttk.Label(box, wraplength=660, justify="left", text="Choose the folder of each receiver that you have, and leave the "
              "others empty. The folders inside it are searched too. Your recordings are only read, never changed."
              ).grid(row=1, column=0, columnspan=3, sticky="w", pady=(4, 10))
    var, note, good, answer, later = {}, {}, {}, [], []

    def close():
        for x in later:                                            # nothing may come after the window has gone
            root.after_cancel(x)
        root.destroy()

    where = tk.StringVar()

    def chosen():
        return [[k, [os.path.normpath(var[k].get().strip().strip('"'))]] for k, _, _ in RECEIVERS if good.get(k)]

    def refresh(kinds):
        for k in kinds:
            good[k], words = look(E, k, var[k].get().strip().strip('"'))
            note[k].configure(text=words, foreground="#b3261e" if not good[k] else "#1b7a2f" if "found" in words else "#8a5a00")
        q = chosen()
        if q:
            d, more = results_folder(E.VERSION, q)
            d = os.environ.get("VLF_OUT") or d
            where.set("Results go to:  %s%s" % (d, "\nThis goes on with the analysis that is there already." if more else ""))
        else:
            where.set("Choose at least one folder.")
        go.state(["!disabled" if q else "disabled"])

    def browse(k):
        now = var[k].get().strip().strip('"')
        near = [now] + [os.path.dirname(os.path.normpath(v.get().strip())) for v in var.values() if v.get().strip()]
        d = filedialog.askdirectory(parent=root, mustexist=True, title="Folder with the recordings: " + names[k],
                                    initialdir=next((x for x in near if x and os.path.isdir(x)),
                                                    os.path.expanduser("~")))
        if d:
            var[k].set(os.path.normpath(d))
            refresh([k])

    def begin(_=None):
        refresh([k for k, _, _ in RECEIVERS])                      # typed or pasted folders have not been looked at yet
        bad = [names[k] for k, _, _ in RECEIVERS if var[k].get().strip() and not good[k]]
        if bad:
            where.set("Correct or empty this first:  " + ", ".join(bad))
            return
        if chosen():
            answer.append(chosen())
            try:
                with open(memory, "w", encoding="utf-8") as f:
                    json.dump({k: v[0] for k, v in answer[0]}, f, indent=1)
            except OSError:
                pass
            close()

    names = {k: n for k, n, _ in RECEIVERS}
    for i, (k, n, files) in enumerate(RECEIVERS):
        head = ttk.Frame(box)
        head.grid(row=2 + 3 * i, column=0, columnspan=3, sticky="w")
        ttk.Label(head, text=n, font=("Segoe UI", 10, "bold")).grid(row=0, column=0)
        ttk.Label(head, text=files).grid(row=0, column=1, padx=(10, 0))
        var[k] = tk.StringVar(value=last.get(k, ""))
        e = ttk.Entry(box, textvariable=var[k], width=92)
        e.grid(row=3 + 3 * i, column=0, columnspan=2, sticky="we")
        e.bind("<FocusOut>", lambda _, k=k: later.append(root.after_idle(refresh, [k])))
        ttk.Button(box, text="Browse...", command=lambda k=k: browse(k)).grid(row=3 + 3 * i, column=2, padx=(8, 0))
        note[k] = ttk.Label(box, text="")
        note[k].grid(row=4 + 3 * i, column=0, columnspan=3, sticky="w", pady=(0, 10))
    ttk.Separator(box).grid(row=12, column=0, columnspan=3, sticky="we")
    ttk.Label(box, textvariable=where, wraplength=660, justify="left").grid(row=13, column=0, columnspan=3, sticky="w", pady=8)
    b = ttk.Frame(box)
    b.grid(row=14, column=0, columnspan=3, sticky="e")
    go = ttk.Button(b, text="Start", command=begin)
    go.grid(row=0, column=0, padx=(0, 8))
    ttk.Button(b, text="Cancel", command=close).grid(row=0, column=1)
    root.bind("<Return>", begin)
    root.bind("<Escape>", lambda _: close())
    root.protocol("WM_DELETE_WINDOW", close)
    refresh([k for k, _, _ in RECEIVERS])
    root.attributes("-topmost", True)                              # in front of the black window that started it
    later.append(root.after(600, lambda: root.attributes("-topmost", False)))
    root.focus_force()
    if not start:                                                  # for testing: the window and its parts
        return root, var, note, go, begin, answer, where
    root.mainloop()
    return answer[0] if answer else None


def tell(title, text):
    """A message in a window (and in the black window)."""
    print(text, flush=True)
    if os.environ.get("VLF_SOURCES_JSON"):
        return
    import tkinter as tk
    from tkinter import messagebox
    r = tk.Tk()
    r.withdraw()
    r.attributes("-topmost", True)
    messagebox.showwarning(title, text, parent=r)
    r.destroy()


# ------------------------------------------------------------------ main
def main():
    global OUT, SOURCES
    import warnings
    warnings.simplefilter("ignore")
    print("Starting ...", flush=True)
    E = load_engine()
    if not SOURCES:
        print("A window asks where your recordings are.", flush=True)
        SOURCES = ask_folders(E)
        if not SOURCES:
            print("Cancelled. Nothing was analysed.", flush=True)
            return
        if not os.environ.get("VLF_OUT"):
            OUT = results_folder(E.VERSION, SOURCES)[0]
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, "folders.json"), "w", encoding="utf-8") as f:
        json.dump({"version": E.VERSION, "folders": SOURCES}, f, indent=1)
    S = E.load_settings()
    log("VLF Analyser %s whole data set analysis started (receiver %.3f, %.3f)" % (
        E.VERSION, float(S.get("rx_lat", 0)), float(S.get("rx_lon", 0))))
    libs, index = {}, []
    libfile = os.path.join(OUT, "libraries.pkl")
    for kind, folders in SOURCES:
        for si, folder in enumerate(folders):
            if not os.path.isdir(folder):
                log("not found, left out: %s" % folder)
                continue
            t0 = time.time()
            log("reading the list of files in %s ..." % folder)
            lib = E.Library()
            index, n = lib._index, [0]

            def only(p):                        # files of other receivers in the same folder are left out
                if right_kind(E, kind, p, folder):
                    n[0] += 1
                    index(p)
            lib._index = only
            lib.scan(folder)
            del lib._index
            if not lib.files:
                log("no recordings of the %s here: %s" % (kind, folder))
                continue
            lib.fcache, lib.fbytes, lib.cache, lib.cache_order = {}, {}, {}, []
            libs[(kind, si)] = lib
            names = lib.channel_names()
            log("%s source %d: %s files, %d days, %d stations (%s) in %.0f s - %s" % (
                kind, si, n[0], len(lib.files), len(names), ", ".join(names[:20]), time.time() - t0, folder))
            for m in lib.messages[:30]:
                log("   " + m)
    if not libs:
        log("no recordings found: nothing to analyse")
        tell("VLF Analyser - whole data set analysis", "No recordings could be read in the folders that you chose, so "
             "nothing was analysed.\n\nStart again and choose other folders.")
        if not os.path.exists(os.path.join(OUT, "days.csv")):       # leave no empty results folder behind
            for f in ("folders.json", "progress_log.txt"):
                if os.path.exists(os.path.join(OUT, f)):
                    os.remove(os.path.join(OUT, f))
            if not os.listdir(OUT):
                os.rmdir(OUT)
        return
    with open(libfile, "wb") as f:
        pickle.dump(libs, f)
    # which station bases each source has on each day (to read every station-day once, from the best source)
    have = {}
    for (kind, si), lib in libs.items():
        for d, ps in lib.files.items():
            bases = set()
            for p in ps:
                for nm in lib.names.get(p) or []:
                    bases.add(lib.station_base(nm))
            have[(kind, si, d)] = bases
    done = set()                                # every day that is finished, so that recordings added later are found
    donefile = os.path.join(OUT, "days_done.txt")
    if os.path.exists(donefile):
        done = set(open(donefile).read().split())
    tasks = []
    alld = set()
    for (kind, si), lib in sorted(libs.items()):
        days = [d for d in sorted(lib.files) if "%s|%d|%s" % (kind.replace(" ", "_"), si, d.isoformat()) not in done]
        alld.update(days)
        for i in range(0, len(days), CHUNK_DAYS):
            ch = days[i:i + CHUNK_DAYS]
            cid = "%s|%d|%s" % (kind.replace(" ", "_"), si, ch[0].isoformat())
            skip = {}
            for d in ch:
                s = set()
                for sj in range(si):
                    s |= have.get((kind, sj, d), set())
                if s:
                    skip[d.isoformat()] = sorted(s)
            tasks.append((cid, kind, si, [d.isoformat() for d in ch], skip))
    # GOES flare lists for every date first (several downloads at once; each day is kept in the GOES cache)
    alld = sorted(alld)
    if not alld:
        log("Every day in these folders has been analysed already. The results are in %s" % OUT)
        return
    log("getting GOES flare lists for %d dates (%s to %s)" % (len(alld), alld[0], alld[-1]))
    t0 = time.time()
    nok = [0]

    def one(d):
        try:
            g = E.get_goes_day(d, S)
            nok[0] += bool(g.catalogue)
        except Exception:
            pass
    with ThreadPoolExecutor(6) as ex:
        for i, _ in enumerate(ex.map(one, alld)):
            if i % 200 == 0:
                log("   GOES %d of %d (%.0f s)" % (i, len(alld), time.time() - t0))
    log("GOES: flare list found for %d of %d dates" % (nok[0], len(alld)))
    files = {k: os.path.join(OUT, k + ".csv") for k in ("days", "flares", "sids", "epoch")}
    writers, handles = {}, {}
    nproc = max(1, min(8, (os.cpu_count() or 2) - 1))
    log("%d chunks to analyse with %d processes" % (len(tasks), nproc))
    t0 = time.time()
    of = {t[0]: t[3] for t in tasks}
    with mp.Pool(nproc, initializer=_init, initargs=(libfile,)) as pool:
        for i, (cid, out) in enumerate(pool.imap_unordered(work_chunk, tasks)):
            for k in files:
                rows = out[k]
                if not rows:
                    continue
                if k not in writers:
                    new = not os.path.exists(files[k])
                    handles[k] = open(files[k], "a", newline="", encoding="utf-8")
                    writers[k] = csv.DictWriter(handles[k], fieldnames=list(rows[0].keys()))
                    if new:
                        writers[k].writeheader()
                for r in rows:
                    writers[k].writerow(r)
                handles[k].flush()
            for e in out["errors"][:20]:
                log("   error: " + e)
            with open(donefile, "a") as f:
                f.writelines(cid.rsplit("|", 1)[0] + "|" + d + "\n" for d in of[cid])
            el = time.time() - t0
            log("chunk %d of %d done (%s; %d station-days) - %.0f min so far, about %.0f min left" % (
                i + 1, len(tasks), cid, len(out["days"]), el / 60, el / (i + 1) * (len(tasks) - i - 1) / 60))
    for h in handles.values():
        h.close()
    log("FINISHED. The results are in %s" % OUT)
    with open(os.path.join(OUT, "FINISHED.txt"), "w") as f:
        f.write(time.strftime("%Y-%m-%d %H:%M:%S") + "\n")


if __name__ == "__main__":
    mp.freeze_support()
    try:
        main()
    except Exception:
        os.makedirs(OUT, exist_ok=True)
        log("FAILED:\n" + traceback.format_exc())
        raise
