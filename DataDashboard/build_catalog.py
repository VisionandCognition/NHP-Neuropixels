"""Scan the server once -> cache/catalog.json (fast to serve; rerun after new data).

Catalog: {days: {day: {runs:[{run,dataset,task,stim,folder}], recordings:[...],
                         sorted:[{exp,rec,n_units,n_good,path}], has_mua:[...]}}}
"""
import json, re
import pandas as pd
import config as C

def scan_day(d):
    runs = []
    for rd in sorted(d.glob("run-*")):
        js = list(rd.glob("*_session.json"))
        meta = json.loads(js[0].read_text()) if js else {}
        m = re.match(r"run-(\d+)", rd.name)
        runs.append(dict(run=int(m.group(1)), folder=rd.name,
                         dataset=meta.get("dataset", "?"), stim=meta.get("stimulus", "?"),
                         comment=meta.get("comment", "")))
    exps = []
    for ed in sorted(d.glob("experiment*")):
        recs = sorted(int(p.name[9:]) for p in ed.glob("recording*") if p.name[9:].isdigit())
        mua = sorted(p.name for p in ed.glob("*mua*.mat"))
        exps.append(dict(exp=int(ed.name[10:]), recordings=recs, mua_files=mua))
    return dict(runs=runs, experiments=exps)

def scan_sorting(day):
    out = []
    sd = C.SORT_ROOT / day
    if not sd.is_dir(): return out
    for p in sorted(sd.iterdir()):
        u = p / "units.csv"
        if u.exists():
            df = pd.read_csv(u, usecols=["good"])
            out.append(dict(name=p.name, n_units=len(df), n_good=int(df.good.sum())))
    return out

def main():
    cat = {}
    for d in sorted(C.DATA_COLLECTION.iterdir()):
        if not (d.is_dir() and d.name.isdigit()): continue
        info = scan_day(d); info["sorted"] = scan_sorting(d.name)
        cat[d.name] = info
        print(d.name, len(info["runs"]), "runs", len(info["sorted"]), "sorted")
    C.CATALOG.parent.mkdir(exist_ok=True)
    C.CATALOG.write_text(json.dumps(dict(monkey=C.MONKEY, days=cat)))

if __name__ == "__main__":
    main()
