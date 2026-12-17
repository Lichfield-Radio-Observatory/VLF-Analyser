# VLF Analyser V2.0 BETA - whole data set analysis (batch, no windows)
# Author: Andrew Thornett. Free software under the GNU AGPL-3.0, with NO WARRANTY.
# BETA software: provided free, with no warranty and no liability; use it at your own risk.
# Please report any problem to contact@astronomy.me.uk.
#
# Runs VLF Analyser's own analysis (the same code as the program, read from VLF_Analyser_V2.x.py next to this
# file) on every day of every station of every receiver in the folders listed in SOURCES, matches each day
# with the GOES flare list, and writes the results as CSV files into OUT. It can be stopped and started again:
# station-days already done are not repeated.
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
    return max(c, key=ver) if c else os.path.join(HERE, "VLF_Analyser_V2.1.py")


PROG = _find_prog()

# receiver kind -> folders, best first (a station-day found in an earlier folder is not read again from a later one)
SOURCES = [
    ("UKRAA", [r"D:\Radio_Astro_Data\VLF Data\UKRAA VLF 23-4kHz Data\B1D7_D4D7_D5E0_90B9",
               r"G:\CLOSED\Radio_Astro_Data\VLF\UKRAA_23-4KHz_VLF_SID_Data_(Radio_Sky_Pipe_II)\B1D7_D4D7_D5E0_90B9"]),
    ("SuperSID", [r"D:\Radio_Astro_Data\VLF Data\LRO-SID3(SuperSID-Win10)",
                  r"G:\CLOSED\Radio_Astro_Data\VLF\SuperSID_VLF_SID_Data_(SuperSID_Software)"]),
    ("LRO loop", [r"D:\Radio_Astro_Data\VLF Data\LRO-SIDS5-134cm loop Data"]),
]
if os.environ.get("VLF_SOURCES_JSON"):          # for testing on other folders
    SOURCES = json.load(open(os.environ["VLF_SOURCES_JSON"]))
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


# ------------------------------------------------------------------ main
def main():
    import warnings
    warnings.simplefilter("ignore")
    os.makedirs(OUT, exist_ok=True)
    E = load_engine()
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
            lib = E.Library()
            n = lib.scan(folder)
            lib.fcache, lib.fbytes, lib.cache, lib.cache_order = {}, {}, {}, []
            libs[(kind, si)] = lib
            names = lib.channel_names()
            log("%s source %d: %s files, %d days, %d stations (%s) in %.0f s - %s" % (
                kind, si, n, len(lib.files), len(names), ", ".join(names[:20]), time.time() - t0, folder))
            for m in lib.messages[:30]:
                log("   " + m)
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
    done = set()
    donefile = os.path.join(OUT, "chunks_done.txt")
    if os.path.exists(donefile):
        done = set(open(donefile).read().split())
    tasks = []
    alld = set()
    for (kind, si), lib in sorted(libs.items()):
        days = sorted(lib.files)
        alld.update(days)
        for i in range(0, len(days), CHUNK_DAYS):
            ch = days[i:i + CHUNK_DAYS]
            cid = "%s|%d|%s" % (kind.replace(" ", "_"), si, ch[0].isoformat())
            if cid in done:
                continue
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
                f.write(cid + "\n")
            el = time.time() - t0
            log("chunk %d of %d done (%s; %d station-days) - %.0f min so far, about %.0f min left" % (
                i + 1, len(tasks), cid, len(out["days"]), el / 60, el / (i + 1) * (len(tasks) - i - 1) / 60))
    for h in handles.values():
        h.close()
    log("FINISHED")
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
