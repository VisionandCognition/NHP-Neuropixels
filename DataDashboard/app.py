"""DataDashboard server.  Run: python app.py  -> http://localhost:8050"""
import json
import pandas as pd
from flask import Flask, jsonify, send_from_directory, abort
import config as C

app = Flask(__name__, static_folder="static")
_anat = pd.read_csv(C.ANATOMY_CSV) if C.ANATOMY_CSV.exists() else pd.DataFrame()

@app.get("/")
def index(): return send_from_directory("static", "index.html")

@app.get("/api/catalog")
def catalog():
    if not C.CATALOG.exists(): abort(404, "run build_catalog.py first")
    cat = json.loads(C.CATALOG.read_text())
    for kind in ("saccade", "checkerboard", "rfmap", "behav"):
        have = {p.stem for p in (C.CATALOG.parent / kind).glob("*.json")}
        for d, v in cat["days"].items(): v.setdefault("have", []).extend([kind] if d in have else [])
    cat["anatomy_days"] = sorted(set(map(str, _anat.Day))) if len(_anat) else []
    return jsonify(cat)

@app.get("/api/anatomy/<day>")
def anatomy(day):
    """Channel-range -> area clusters for a day (from the hand-assigned template table)."""
    a = _anat[_anat.Day.astype(str) == day]
    cols = ["RunN","BurrHole","ChannelSelection","ClusterID","ChanIdxStart","ChanIdxEnd",
            "DepthMM_start","DepthMM_end","NChan","PctResponsive","PctDirectional",
            "AssignedArea","Confidence","L6","L5","L4","L3"]
    return jsonify(a[cols].astype(object).where(a[cols].notna(), None).to_dict("records"))

def _cached(kind, day):
    f = C.CATALOG.parent / kind / f"{day}.json"
    if not f.exists(): abort(404)
    return send_from_directory(f.parent, f.name, mimetype="application/json")

@app.get("/api/saccade/<day>")
def saccade(day): return _cached("saccade", day)

@app.get("/api/checkerboard/<day>")
def checkerboard(day): return _cached("checkerboard", day)

@app.get("/api/behav/<day>")
def behav(day): return _cached("behav", day)

@app.get("/api/rfmap/<day>")
def rfmap(day): return _cached("rfmap", day)

@app.get("/api/areas")
def areas():
    f = C.CATALOG.parent / "areas.json"
    if not f.exists(): abort(404, "run precompute/area_summary.py first")
    return send_from_directory(f.parent, f.name, mimetype="application/json")

@app.get("/api/units/<day>/<name>")
def units(day, name):
    f = C.SORT_ROOT / day / name / "units.csv"
    if not f.exists(): abort(404)
    df = pd.read_csv(f, usecols=["unit_id","firing_rate","snr","x_um","y_um","peak_channel_id","good","tier"])
    return jsonify(df.astype(object).where(df.notna(), None).to_dict("records"))

if __name__ == "__main__":
    app.run(port=8050, debug=True)
