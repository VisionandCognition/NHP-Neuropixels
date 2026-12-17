"""Per-channel visual responsiveness from checkerboard-flash MUA (Xinyu's MUA/checkerboard files).

Writes cache/checkerboard/<day>.json:
  responsive window effect (d), Wilcoxon p, BH-FDR q, PSTH (10 ms bins, baseline-subtracted).
Channel index = depth-sorted row, same as saccade extraction (checkerboard channelOrder is 1-based, saccade CHorder 0-based; verified identical sequence).
"""
import json, re, sys
from pathlib import Path
import h5py, numpy as np
from scipy.stats import wilcoxon
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import config as C

SRC = C.ROOT / "Data_collection" / "MUA" / "checkerboard"
OUT = C.CATALOG.parent / "checkerboard"
BASE, RESP, BIN = (-0.15, 0.0), (0.03, 0.15), 0.01

def bh(p):
    n = len(p); o = np.argsort(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.minimum(q, 1)

def one(f):
    with h5py.File(f) as h:
        M = h["MUA"][()]                    # (time, trial, ch) as read by h5py
        tb = h["tb"][()].ravel(); valid = h["validTrial"][()].ravel().astype(bool)
        m = h["metadata"]
        meta = {k: int(m[k][()].ravel()[0]) for k in ("ExpN", "RecN", "RunN")}
        order = m["channelOrderOriginalOneBased"][()].ravel().astype(int).tolist()
    M = M[:, valid, :]
    bi = (tb >= BASE[0]) & (tb < BASE[1]); ri = (tb >= RESP[0]) & (tb < RESP[1])
    b = M[bi].mean(0); r = M[ri].mean(0)              # trial x ch
    d = r - b; sd = b.std(0).clip(1e-6)
    eff = d.mean(0) / sd
    p = np.array([wilcoxon(d[:, c]).pvalue if np.ptp(d[:, c]) > 0 else 1.0 for c in range(d.shape[1])])
    q = bh(p)
    nb = int(round((tb[-1] - tb[0]) / BIN)); k = int(round(BIN / (tb[1] - tb[0])))
    n = (len(tb) // k) * k
    psth = (M[:n].mean(1) - M[bi].mean((0, 1))).reshape(n // k, k, -1).mean(1)   # bins x ch
    return dict(meta=meta, n_trials=int(valid.sum()), order=order, window=RESP, baseline=BASE,
                effect=np.round(eff, 3).tolist(), p=p.tolist(), q=q.tolist(),
                responsive=((q < 0.05) & (eff > 0.5)).tolist(),
                psth_t0=float(tb[0]), psth_dt=BIN, psth=np.round(psth.T, 2).tolist())

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    for f in sorted(SRC.glob("mua*E*Rec*.mat")):
        day = re.match(r"mua(\d{8})", f.name).group(1)
        dest = OUT / f"{day}.json"
        if dest.exists() and "--force" not in sys.argv: continue
        r = one(f); r["source"] = f.name
        dest.write_text(json.dumps(r)); print(day, r["n_trials"], "trials,", sum(r["responsive"]), "responsive ch")

if __name__ == "__main__":
    main()
