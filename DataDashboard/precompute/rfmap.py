"""Spike-based receptive fields from KS4-sorted units (barsweep + sparsenoise runs).

Per day -> cache/rfmap/<day>.json with one entry per RF run:
  {run, stim, rec:{exp,rec}, sort:<sort folder>, n_trials, status, units:[...]}
Method:
  * run folder (local time) -> OpenEphys recording by closest 'Software Time' in sync_messages.txt (<=90 s)
  * NI-DAQmx TTL line 4 rising edges <-> Log 'trial_start' (1:1, order); completed trial = followed by 'targ_start'
  * spikes from the whole-experiment sort (exp<N>/spikes.npz) -- OE timestamp domain, same as the TTLs
  * barsweep (Xinyu's geometry, getrf_barsweep.m): per direction Gaussian fit of the PSTH -> on/off times ->
    RF box from the 4 directions (latency cancels between opposite directions). y up, dva.
  * sparsenoise: 8 squares/trial (1 dva) shown 200 ms from line-4 onset; per-unit map = mean (spikes in
    30-230 ms minus baseline) over (trial, square) pairs per 2-dva bin, Gaussian-smoothed.
PROVISIONAL: screen y sign / dir->motion convention taken from Xinyu's script, not independently verified.
"""
import json, re, sys, datetime as dt
from pathlib import Path
from zoneinfo import ZoneInfo
import numpy as np, pandas as pd
import scipy.io as sio
from scipy.ndimage import gaussian_filter
from scipy.optimize import curve_fit
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config as C

OUT = C.CATALOG.parent / "rfmap"
TTL_ONSET_LINE = 4

# ---------- run -> recording -------------------------------------------------------------
def rec_start(sync):
    m = re.search(r"Software Time.*?:\s*(\d+)", sync.read_text().splitlines()[0])
    return dt.datetime.fromtimestamp(int(m.group(1)) / 1000, dt.timezone.utc)

def match_recordings(dayp, day, hhmmss):
    """All recordings within 90 s of the run start, closest first (aborted starts can be closer than the real one)."""
    run = dt.datetime.strptime(day + hhmmss, "%Y%m%d%H%M%S").replace(tzinfo=ZoneInfo("Europe/Amsterdam"))
    c = []
    for rp in dayp.glob("**/recording*"):
        s = rp / "sync_messages.txt"
        if not (rp.is_dir() and s.exists()): continue
        m = re.match(r"experiment(\d+)$", rp.parent.name)
        if not m: continue
        d = abs((rec_start(s) - run).total_seconds())
        if d <= 90: c.append((d, (int(m.group(1)), int(rp.name[9:]), rp)))
    return [x[1] for x in sorted(c, key=lambda x: x[0])]

# ---------- TTL / log ---------------------------------------------------------------------
def ttl_rises(recp, line):
    d = next(recp.glob("events/NI-DAQmx*/TTL"))
    st = np.load(d / "states.npy"); ts = np.load(d / "timestamps.npy")
    if ts.size and ts.max() < 0:     # older OE version: timestamps not stored (-1); time = sample / NI sample rate
        fs = float(re.search(r"NI-DAQmx.*?@\s*(\d+)\s*Hz", (recp / "sync_messages.txt").read_text()).group(1))
        ts = np.load(d / "sample_numbers.npy").astype(float) / fs
    return ts[st == line]

def load_log(runp):
    f = next(runp.glob("sub-*task-rfmap*.mat"))
    m = sio.loadmat(f, squeeze_me=True, struct_as_record=False)
    return m["Log"], m["Stm"], m["Par"]

def trial_table(Log, n_ttl):
    ev = list(Log.events)
    trials = []  # (dir, pos, completed)
    for e in ev:
        if e.type == "trial_start": trials.append(dict(dir=getattr(e, "dir", np.nan), pos=getattr(e, "pos", None), ok=False))
        elif e.type == "targ_start" and trials: trials[-1]["ok"] = True
    return trials

# ---------- spikes --------------------------------------------------------------------------
def find_sort(day, exp, rec):
    base = C.SORT_ROOT / day
    for name in (f"exp{exp}",):
        p = base / name
        if (p / "spikes.npz").exists():
            z = np.load(p / "spikes.npz")
            if f"recording{rec}" in [str(x) for x in z["seg_recording"]]: return p, z
    return None, None

def unit_spikes(z):
    ids, su, st = z["unit_ids"], z["spike_unit"], z["spike_time_s"]
    o = np.argsort(su, kind="stable"); su, st = su[o], st[o]
    b = np.searchsorted(su, ids); e = np.searchsorted(su, ids, side="right")
    return {int(i): np.sort(st[x:y]) for i, x, y in zip(ids, b, e)}

def counts_in(spk, onsets, t0, t1):
    return np.searchsorted(spk, onsets + t1) - np.searchsorted(spk, onsets + t0)

# ---------- barsweep --------------------------------------------------------------------------
def gauss(t, a, mu, sd, b): return b + a * np.exp(-0.5 * ((t - mu) / sd) ** 2)

def fit_dir(spk, on, dt_=0.01, T=1.8):
    edges = np.arange(-0.2, T + 0.2 + 1e-9, dt_); c = np.zeros(len(edges) - 1)
    for o in on:
        c += np.histogram(spk - o, edges)[0]
    r = c / (len(on) * dt_); t = edges[:-1] + dt_ / 2
    r = gaussian_filter(r, 1.0)
    base = r[(t > -0.1) & (t < 0)]; b0, bs = base.mean(), base.std() + 1e-3
    m = t > 0
    i = np.argmax(np.where(m & (t < T), r, -1)); a0 = r[i] - b0
    if a0 <= 0: return None
    try:
        p, _ = curve_fit(gauss, t[m], r[m], p0=[a0, t[i], 0.08, b0],
                         bounds=([0, 0, 0.01, 0], [np.inf, T, 0.2, np.inf]), maxfev=2000)
    except Exception: return None
    return dict(a=p[0], mu=p[1], sd=p[2], b=p[3], snr=(p[0]) / bs)

def barsweep(Log, Stm, Par, onsets, trials, spikes, units):
    pxdeg = float(Par.PixPerDeg); spd = float(Stm.BarSpeed); D = float(Stm.BarDist)
    dirs = np.array([t["dir"] for t in trials]); ok = np.array([t["ok"] for t in trials])
    sel = {d: onsets[ok & (dirs == d)] for d in (0, 90, 180, 270)}
    out = []
    for uid, row in units.iterrows():
        spk = spikes[uid]
        if len(spk) < 300: continue
        f = {d: fit_dir(spk, sel[d]) for d in sel}
        if any(v is None for v in f.values()): continue
        # on/off distance along the sweep path (px from the start point, which is D/2 before the RF centre)
        on = {d: spd * (f[d]["mu"] - 1.95 * f[d]["sd"]) for d in f}; off = {d: spd * (f[d]["mu"] + 1.95 * f[d]["sd"]) for d in f}
        x0, y0 = float(Stm.RFx), float(Stm.RFy)
        # dir 0: rightwards from x0-D/2 ; 180: leftwards from x0+D/2 ; 90: upwards from y0-D/2 ; 270: downwards from y0+D/2
        left = ((x0 - D / 2 + on[0]) + (x0 + D / 2 - off[180])) / 2; right = ((x0 - D / 2 + off[0]) + (x0 + D / 2 - on[180])) / 2
        bot = ((y0 - D / 2 + on[90]) + (y0 + D / 2 - off[270])) / 2; top = ((y0 - D / 2 + off[90]) + (y0 + D / 2 - on[270])) / 2
        snr = min(v["snr"] for v in f.values())
        out.append(dict(unit=int(uid), snr=round(float(snr), 2), cx=round(float((left + right) / 2 / pxdeg), 2),
                        cy=round(float((bot + top) / 2 / pxdeg), 2), w=round(float(abs(right - left) / pxdeg), 2),
                        h=round(float(abs(top - bot) / pxdeg), 2),
                        lat_ms=round(float(1000 * (f[0]["mu"] + f[180]["mu"] - D / spd) / 2), 0),  # not used for position; sanity only
                        peak_hz=[round(float(f[d]["a"] + f[d]["b"]), 1) for d in (0, 90, 180, 270)]))
    return out

# ---------- sparsenoise -----------------------------------------------------------------------
XE = np.arange(-40, 40.01, 2.0); YE = np.arange(-24, 24.01, 2.0)
def sparsenoise(Par, onsets, trials, spikes, units):
    pxdeg = float(Par.PixPerDeg)
    ok = np.array([t["ok"] and isinstance(t["pos"], np.ndarray) and t["pos"].shape == (8, 2) for t in trials])
    if ok.sum() < 100: return None, 0
    P = np.stack([trials[i]["pos"] for i in np.where(ok)[0]]) / pxdeg            # T x 8 x 2 (dva)
    on = onsets[ok]; T = len(on)
    xb = np.clip(np.digitize(P[..., 0], XE) - 1, 0, len(XE) - 2); yb = np.clip(np.digitize(P[..., 1], YE) - 1, 0, len(YE) - 2)
    A = np.zeros((T, (len(XE) - 1) * (len(YE) - 1)))
    for k in range(8): np.add.at(A, (np.arange(T), xb[:, k] * (len(YE) - 1) + yb[:, k]), 1)
    cnt = gaussian_filter(A.sum(0).reshape(len(XE) - 1, -1), 0.8)
    out = []
    for uid in units.index:
        spk = spikes[uid]
        if len(spk) < 300: continue
        R = (counts_in(spk, on, 0.03, 0.23) - counts_in(spk, on, -0.2, 0.0)) / 0.2
        R = R - R.mean()
        if R.std() == 0: continue
        m = gaussian_filter((A.T @ R).reshape(len(XE) - 1, -1), 0.8) / np.maximum(cnt, 1e-6)
        m[cnt < 0.5] = 0
        i = np.unravel_index(np.argmax(m), m.shape); z = (m[i] - m.mean()) / (m.std() + 1e-9)
        out.append(dict(unit=int(uid), snr=round(float(z), 2), cx=round(float((XE[i[0]] + XE[i[0] + 1]) / 2), 1),
                        cy=round(float((YE[i[1]] + YE[i[1] + 1]) / 2), 1), peak=round(float(m[i]), 2),
                        map=np.round(m, 2).tolist() if z > 6 else None))
    return out, int(T)

# ---------- driver ----------------------------------------------------------------------------
def process_day(day):
    dayp = C.DATA_COLLECTION / day; res = []
    for runp in sorted(dayp.glob("run-*")):
        js = list(runp.glob("*_session.json"))
        if not js: continue
        meta = json.loads(js[0].read_text())
        if meta.get("dataset") != "RFmap" or meta.get("stimulus") not in ("barsweep", "sparsenoise"): continue
        stim = meta["stimulus"]; r = dict(run=int(runp.name[4:7]), stim=stim)
        m = re.match(r"run-\d+_T-(\d{6})", runp.name)
        cands = match_recordings(dayp, day, m.group(1)) if m else []
        if not cands: r["status"] = "no recording match"; res.append(r); continue
        try: Log, Stm, Par = load_log(runp); trials = trial_table(Log, 0)
        except Exception as e: r["status"] = f"load error: {e}"; res.append(r); continue
        mr = None
        for cand in cands:       # first candidate whose line-4 count equals the log's trial_start count
            try:
                on = ttl_rises(cand[2], TTL_ONSET_LINE)
                if len(on) == len(trials): mr, onsets = cand, on; break
            except Exception: pass
        if mr is None: r["status"] = f"no candidate recording with matching TTL count ({len(trials)} trials)"; res.append(r); continue
        exp, rec, recp = mr; r.update(exp=exp, rec=rec)
        sp, z = find_sort(day, exp, rec)
        if sp is None: r["status"] = "no sort covering this recording"; res.append(r); continue
        units = pd.read_csv(sp / "units.csv").set_index("unit_id"); spikes = unit_spikes(z)
        # restrict to the recording's time span
        t0 = float(z["seg_first_timestamp_s"][list(map(str, z["seg_recording"])).index(f"recording{rec}")])
        lo, hi = onsets[0] - 5, onsets[-1] + 5
        spikes = {k: v[(v > lo) & (v < hi)] for k, v in spikes.items()}
        if stim == "barsweep": res_u = barsweep(Log, Stm, Par, onsets, trials, spikes, units); nt = int(sum(t["ok"] for t in trials))
        else: res_u, nt = sparsenoise(Par, onsets, trials, spikes, units)
        if res_u is None: r["status"] = "too few usable trials"; res.append(r); continue
        for u in res_u:
            row = units.loc[u["unit"]]
            u.update(y_um=float(row.peak_channel_y_um), x_um=float(row.x_um), ch=str(row.peak_channel_id),
                     good=int(row.good), tier=str(row.tier), rate=round(float(row.firing_rate), 2))
        r.update(status="ok", sort=sp.name, n_trials=nt, units=res_u); res.append(r)
        print(day, "run", r["run"], stim, "rec", f"{exp}/{rec}", nt, "trials", len(res_u), "units", flush=True)
    return res

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    days = [a for a in sys.argv[1:] if a.isdigit()] or sorted(p.name for p in C.DATA_COLLECTION.iterdir() if p.name.isdigit())
    for day in days:
        dest = OUT / f"{day}.json"
        if dest.exists() and "--force" not in sys.argv: continue
        res = process_day(day)
        if res: dest.write_text(json.dumps(dict(day=day, runs=res)))
        else: print(day, "no RF runs")

if __name__ == "__main__":
    main()
