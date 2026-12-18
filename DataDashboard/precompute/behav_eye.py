"""Per-run behaviour + eye summary -> cache/behav/<day>.json.   python precompute/behav_eye.py [days] [--force] [--no-eye]

Behaviour (only runs whose Log has trial events, i.e. ct classic/fgdots; other paradigms are passive):
  n trials started / correct / error / no-outcome (fixation break or abort), % correct, rewards, duration,
  running % correct in 20-trial blocks, % correct by target (targ_idx) and, if present, by condition fields.
Eye (every run that matches an OpenEphys recording; NI analog AI0/AI1 = eye X/Y, AI2 = pupil, see PIPELINE_REPORT 4.3):
  * run -> recording by closest start time (as rfmap.py); window = run start .. next run start in the same
    recording (or recording end), capped at MAX_MIN minutes.
  * NI stream read STRIDED (0.1 s bursts at 100 Hz every BURST_EVERY_S s, read in parallel; whole-file reads are too slow over the network): enough for fixation
    distribution / blink fraction / pupil drift, NOT for saccade kinematics (traces are one median per burst).
  * volts -> dva via the day's saccade-pipeline affine (eyeCalib.M) when that day has a valid one, else volts only.
    Treat dva on non-saccade runs as approximate (calibration is from the saccade run, same day).
"""
import json, re, sys, datetime as dt
from pathlib import Path
from zoneinfo import ZoneInfo
import numpy as np
import h5py, scipy.io as sio
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config as C
from rfmap import rec_start

OUT = C.CATALOG.parent / "behav"
NI_FS, BURST_EVERY_S, BURST_N, SUB, MAX_MIN, RAIL = 30000, 10, 3000, 300, 30, -5.0
BIT_V = 0.0003051851


# ---------- behaviour ------------------------------------------------------------------
def read_events(g):
    """-> (types, t, trialn, trial_fields dict of arrays indexed by trial number-1) or None if no events."""
    try:
        f = h5py.File(g, "r")
    except OSError:
        m = sio.loadmat(g, squeeze_me=True, struct_as_record=False, variable_names=["Log"])
        L = m["Log"]
        if not hasattr(L, "events") or not hasattr(L.events, "type"):
            return None
        ty = [str(x) for x in np.atleast_1d(L.events.type)]
        t = np.atleast_1d(L.events.t).astype(float)
        tn = np.atleast_1d(L.events.trialn).astype(float) if hasattr(L.events, "trialn") else np.full(len(t), np.nan)
        tr = {}
        if hasattr(L, "trial") and hasattr(L.trial, "_fieldnames"):
            for k in ("targ_idx", "dist_idx", "motiondir"):
                if hasattr(L.trial, k):
                    try: tr[k] = np.array([float(np.ravel(x)[0]) if np.size(x) else np.nan for x in np.atleast_1d(getattr(L.trial, k))])
                    except Exception: pass
        return ty, t, tn, tr
    with f:
        if "Log" not in f or "events" not in f["Log"] or "type" not in f["Log"]["events"]:
            return None
        ev = f["Log"]["events"]
        s = lambda r: "".join(chr(c) for c in f[r][()].ravel())
        fl = lambda r: float(f[r][()].ravel()[0]) if f[r].size else np.nan
        ty = [s(r) for r in ev["type"][:, 0]]
        t = np.array([fl(r) for r in ev["t"][:, 0]])
        tn = np.array([fl(r) for r in ev["trialn"][:, 0]])
        tr = {}
        if "trial" in f["Log"]:
            for k in ("targ_idx", "dist_idx", "motiondir"):
                if k in f["Log"]["trial"]:
                    try: tr[k] = np.array([fl(r) for r in f["Log"]["trial"][k][:, 0]])
                    except Exception: pass
        return ty, t, tn, tr


def behaviour(g):
    r = read_events(g)
    if r is None: return None
    ty, t, tn, tr = r
    ty = np.array(ty)
    starts = np.where(np.char.lower(ty) == "trial_start")[0]
    if len(starts) == 0: return None
    n = len(starts)
    # outcome per trial = first correct/error event before the next trial_start
    bounds = list(starts) + [len(ty)]
    out, tnum = [], []
    for a, b in zip(bounds[:-1], bounds[1:]):
        seg = set(ty[a:b])
        out.append("correct" if "correct" in seg else "error" if "error" in seg else "none")
        tnum.append(int(tn[a]) if not np.isnan(tn[a]) else len(tnum) + 1)
    out = np.array(out); tnum = np.array(tnum)
    ok = out == "correct"
    res = {"n_started": n, "n_correct": int(ok.sum()), "n_error": int((out == "error").sum()),
           "n_none": int((out == "none").sum()),
           "pct_correct_of_started": round(100 * ok.mean(), 1),
           "pct_correct_of_completed": round(100 * ok.sum() / max(1, (out != "none").sum()), 1),
           "n_reward": int((np.char.lower(ty) == "reward_start").sum()),
           "duration_min": round((np.nanmax(t) - np.nanmin(t)) / 60, 1),
           "blocks": [round(100 * ok[i:i + 20].mean(), 1) for i in range(0, n, 20)]}
    for k, arr in tr.items():
        idx = tnum - 1
        good = (idx >= 0) & (idx < len(arr))
        if good.sum() < n * 0.9: continue
        v = np.full(n, np.nan); v[good] = arr[idx[good]]
        res["by_" + k] = {str(int(u)): {"n": int((v == u).sum()), "pct_correct": round(100 * ok[v == u].mean(), 1),
                                        "pct_none": round(100 * (out[v == u] == "none").mean(), 1)}
                          for u in np.unique(v[~np.isnan(v)])}
    return res


# ---------- eye ------------------------------------------------------------------------
def day_calib(day):
    for f in sorted(C.SACCADE_DATA.glob(f"{day}_run-*_extracted.mat")):
        try:
            with h5py.File(f, "r") as h:
                c = h["eyeCalib"]
                if int(c["valid"][()].ravel()[0]):
                    return np.array(c["M"][()]), float(c["r2X"][()].ravel()[0]), float(c["r2Y"][()].ravel()[0])
        except Exception:
            pass
    return None


def run_start_local(day, folder):
    m = re.search(r"T-(\d{6})", folder)
    return dt.datetime.strptime(day + m.group(1), "%Y%m%d%H%M%S").replace(tzinfo=ZoneInfo("Europe/Amsterdam"))


def eye_windows(dayp, day, runs):
    """{run: (recpath, t0_s, t1_s)} -- closest recording start within 90 s; window ends at the next run's start
    when that run lies in the same recording (>0 s later), else recording end."""
    recs = []
    for rp in dayp.glob("**/recording*"):
        s = rp / "sync_messages.txt"
        if rp.is_dir() and s.exists() and re.match(r"experiment\d+$", rp.parent.name):
            recs.append((rec_start(s), rp))
    starts = {r["run"]: run_start_local(day, r["folder"]) for r in runs}
    # run -> recording (closest)
    asg = {}
    for r in runs:
        c = [(abs((rs - starts[r["run"]]).total_seconds()), rs, rp) for rs, rp in recs]
        c = [x for x in c if x[0] <= 90]
        if c:
            _, rs, rp = min(c, key=lambda x: x[0]); asg[r["run"]] = (rs, rp)
    out = {}
    for r in runs:
        if r["run"] not in asg: continue
        rs, rp = asg[r["run"]]
        t0 = max(0.0, (starts[r["run"]] - rs).total_seconds())
        later = [(starts[q["run"]] - rs).total_seconds() for q in runs
                 if q["run"] in asg and asg[q["run"]][1] == rp and starts[q["run"]] > starts[r["run"]]]
        t1 = min(later) if later else None
        out[r["run"]] = (rp, t0, t1)
    return out


def eye(rp, t0, t1, calib):
    d = next(rp.glob("continuous/NI-DAQmx*/continuous.dat"))
    nfr = d.stat().st_size // 16
    i0 = int(t0 * NI_FS); i1 = nfr if t1 is None else min(nfr, int(t1 * NI_FS))
    i1 = min(i1, i0 + MAX_MIN * 60 * NI_FS)
    if i1 - i0 < NI_FS * 5: return None
    mm = np.memmap(d, dtype="int16", mode="r", shape=(nfr, 8))
    starts = np.arange(i0, i1 - BURST_N, BURST_EVERY_S * NI_FS)
    from concurrent.futures import ThreadPoolExecutor
    rd = lambda i: np.asarray(mm[i:i + BURST_N:SUB, :3]).astype(float) * BIT_V
    with ThreadPoolExecutor(16) as ex: bx = list(ex.map(rd, starts))
    x = np.concatenate(bx); nper = len(bx[0])
    bid = np.repeat(np.arange(len(bx)), nper)
    blink = (np.abs(x[:, 0] - RAIL) < .5) | (np.abs(x[:, 1] - RAIL) < .5)
    pup = x[:, 2]
    res = {"t0_s": round(t0, 1), "dur_s": round((i1 - i0) / NI_FS, 1), "burst_every_s": BURST_EVERY_S,
           "blink_frac": round(float(blink.mean()), 4)}
    v = x[~blink, :2]
    if len(v) < 50: return res
    def conv(w):
        if calib is None: return w
        return np.c_[w, np.ones(len(w))] @ calib[0].T
    p_all = conv(x[:, :2])
    if calib is not None:
        M, r2x, r2y = calib
        A = np.c_[v, np.ones(len(v))]
        p = A @ M.T          # M stored (2,3): [dva_x; dva_y] = M @ [Vx,Vy,1]
        res["calib"] = {"r2": [round(r2x, 2), round(r2y, 2)]}
        unit = "dva"
    else:
        p = v; unit = "V"
    res["unit"] = unit
    lo, hi = np.percentile(p, [1, 99], axis=0)
    ext = float(max(5, np.ceil(np.max(np.abs(np.r_[lo, hi])) / 5) * 5)) if unit == "dva" else float(np.ceil(np.max(np.abs(np.r_[lo, hi])) + .5))
    nb = 40
    H, _, _ = np.histogram2d(p[:, 0], p[:, 1], bins=nb, range=[[-ext, ext], [-ext, ext]])
    res["hist"] = {"ext": ext, "nb": nb, "counts": H.astype(int).T.tolist()}   # [y][x]
    res["median"] = [round(float(np.median(p[:, 0])), 2), round(float(np.median(p[:, 1])), 2)]
    res["mad"] = [round(float(1.4826 * np.median(np.abs(p[:, 0] - np.median(p[:, 0])))), 2),
                  round(float(1.4826 * np.median(np.abs(p[:, 1] - np.median(p[:, 1])))), 2)]
    # trace: one median per burst (every BURST_EVERY_S)
    tr, pp = [], []
    for i in range(len(bx)):
        m = bid == i; ok = m & ~blink
        tr.append(None if ok.sum() < 3 else [round(float(a), 2) for a in np.median(p_all[ok], axis=0)])
        pp.append(round(float(np.median(pup[m])), 2))
    res["trace"] = tr
    res["pupil"] = pp
    res["pupil_rail_frac"] = round(float((pup < -9.5).mean()), 4)
    return res


# ---------- main -----------------------------------------------------------------------
def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    force, noeye = "--force" in sys.argv, "--no-eye" in sys.argv
    OUT.mkdir(exist_ok=True)
    cat = json.loads(C.CATALOG.read_text())
    for day in (args or sorted(cat["days"])):
        f = OUT / f"{day}.json"
        if f.exists() and not force: continue
        dayp = C.DATA_COLLECTION / day
        runs = cat["days"][day]["runs"]
        if not runs: continue
        calib = day_calib(day)
        win = {} if noeye else eye_windows(dayp, day, runs)
        res = {"day": day, "calibrated": calib is not None, "runs": []}
        for r in runs:
            ent = {"run": r["run"], "dataset": r.get("dataset"), "stim": r.get("stim")}
            try:
                lg = next((dayp / r["folder"]).glob("sub-*task-*.mat"), None)
                ent["behaviour"] = behaviour(lg) if lg else None
            except Exception as e:
                ent["behaviour"] = None; ent["behaviour_err"] = str(e)[:80]
            if r["run"] in win:
                rp, t0, t1 = win[r["run"]]
                try:
                    ent["eye"] = eye(rp, t0, t1, calib)
                    ent["recording"] = rp.parent.name + "/" + rp.name
                except Exception as e:
                    ent["eye"] = None; ent["eye_err"] = str(e)[:80]
            res["runs"].append(ent)
            print(day, r["run"], r.get("stim"), "beh" if ent.get("behaviour") else "-", "eye" if ent.get("eye") else "-", flush=True)
        f.write_text(json.dumps(res))


if __name__ == "__main__":
    main()
