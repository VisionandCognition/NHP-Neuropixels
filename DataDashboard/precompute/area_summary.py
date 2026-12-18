"""Cross-day per-area summary -> cache/areas.json.

Joins per-channel area labels (cache/saccade/<day>.json, L6) with per-channel metrics
(saccade screening/planexec, checkerboard) and RF units (cache/rfmap, unit y_um -> channel
by nearest chDepthUm).  Only days with a saccade cache have area labels, so only those
days enter.  Run: python precompute/area_summary.py
"""
import json, re, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import config as C

CACHE = C.CATALOG.parent
RF_SNR = {"barsweep": 4.0, "sparsenoise": 6.0}   # same provisional gates as the RF panel
AMBIG = re.compile(r"\bor\b|\band\b|\?|UNKNOWN|WhiteMatter|Ventricle", re.I)


def tf(v):
    return np.array([x is True or str(x).lower() == "true" for x in v])


def load(kind, day):
    f = CACHE / kind / f"{day}.json"
    return json.loads(f.read_text()) if f.exists() else None


EXTRA = Path(__file__).resolve().parents[1] / "anatomy_extra" / "labels.csv"


def extra_days():
    """Days labelled by hand in anatomy_extra/labels.csv (rows: day,chan_start,chan_end,label;
    channel rows 1-based, row 1 = probe tip, same convention as the anatomy CSV).
    Returns {day: [label per row]} for days with at least one non-empty label."""
    import pandas as pd
    if not EXTRA.exists():
        return {}
    t = pd.read_csv(EXTRA, dtype={"day": str}).dropna(subset=["label"])
    out = {}
    for day, g in t.groupby("day"):
        cb = load("checkerboard", day)
        n = len(cb["order"]) if cb else 384
        L = ["?"] * n
        for _, r in g.iterrows():
            for i in range(int(r.chan_start) - 1, min(int(r.chan_end), n)):
                L[i] = str(r.label).strip()
        out[day] = L
    return out


def synth_saccade(day, L):
    """Stand-in for a saccade cache on days with no saccade run: labels only."""
    return {"L6": L, "chDepthUm": None, "depthBelowSurfaceMm": [None] * len(L),
            "screening": {"responsive": [False] * len(L)}, "planexec": {}, "_labels_only": True}


def rf_rows(day, cb, n):
    """RF unit -> channel row for days without chDepthUm: AP<k> channel name -> position in checkerboard order."""
    order = cb["order"] if cb else None
    def f(u):
        k = int(u["ch"][2:]) + 1
        return order.index(k) if k in order else int(np.argmin(np.abs(np.array(order) - k)))
    return f


def main():
    areas = {}
    extra = extra_days()
    srcs = [(f.stem, json.loads(f.read_text())) for f in sorted((CACHE / "saccade").glob("*.json"))]
    srcs += [(d, synth_saccade(d, L)) for d, L in sorted(extra.items()) if d not in {x for x, _ in srcs}]
    for day, s in srcs:
        L = [x or "?" for x in s["L6"]]
        n = len(L)
        depth = np.array(s["chDepthUm"], float) if s["chDepthUm"] else None
        scr = tf(s["screening"]["responsive"])
        pe = (s["planexec"].get("saclocked") or s["planexec"].get("gocue") or {})
        per = {ep: (tf(pe[ep]["responsive"]), tf(pe[ep]["tuned"]), np.array(pe[ep]["effect"], float))
               for ep in ("visual", "plan", "exec") if ep in pe}
        cb = load("checkerboard", day)
        cbr = tf(cb["responsive"]) if cb else None
        cbe = np.array(cb["effect"], float) if cb else None
        rf = load("rfmap", day)
        units_by_ch = {}
        if rf:
            for r in rf["runs"]:
                if r.get("status") != "ok":
                    continue
                for u in r["units"]:
                    if u["snr"] is None or u["snr"] < RF_SNR.get(r["stim"], 4):
                        continue
                    ch = int(np.argmin(np.abs(depth - u["y_um"]))) if depth is not None else rf_rows(day, cb, n)(u)
                    units_by_ch.setdefault(ch, []).append(
                        [round(u["cx"], 2), round(u["cy"], 2), r["stim"][0], u["good"]])
        for name in set(L):
            idx = np.array([i for i in range(n) if L[i] == name])
            a = areas.setdefault(name, {"name": name, "ambiguous": bool(AMBIG.search(name)), "days": []})
            rec = {"day": day, "n": int(len(idx)),
                   "scr": None if s.get("_labels_only") else float(scr[idx].mean())}
            rec["labels_only"] = bool(s.get("_labels_only"))
            dm = [s["depthBelowSurfaceMm"][i] for i in idx if s["depthBelowSurfaceMm"][i] is not None]
            rec["depth_mm"] = [round(min(dm), 2), round(max(dm), 2)] if dm else None
            for ep, (rs, tu, ef) in per.items():
                rec[f"{ep}_resp"] = float(rs[idx].mean())
                rec[f"{ep}_tuned"] = float(tu[idx].mean())
                rec[f"{ep}_eff"] = float(np.nanmean(ef[idx]))
            if cb:
                rec["cb_resp"] = float(cbr[idx].mean())
                rec["cb_eff"] = float(np.nanmean(cbe[idx]))
            us = [u for i in idx for u in units_by_ch.get(int(i), [])]
            if rf:
                rec["rf_n"] = len(us)
                rec["rf"] = us
            a["days"].append(rec)
    out = sorted(areas.values(), key=lambda a: -sum(d["n"] for d in a["days"]))
    for a in out:
        a["n_ch"] = sum(d["n"] for d in a["days"])
        a["n_days"] = len(a["days"])
    (CACHE / "areas.json").write_text(json.dumps({"areas": out, "rf_snr": RF_SNR}))
    print(len(out), "areas;", sum(not a["ambiguous"] for a in out), "unambiguous")


if __name__ == "__main__":
    main()
