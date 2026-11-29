#!/usr/bin/env python3
"""Inject reference/incidence_hist.json and sample_tracks_B85_baseline.json into page/template.html -> page/index.html."""
import json
import os

H = os.path.dirname(os.path.abspath(__file__))
R = os.path.join(H, "..", "reference")
t = open(os.path.join(H, "template.html")).read()
hist = json.load(open(os.path.join(R, "incidence_hist.json")))
for c in hist["configs"].values():
    for w in c["wheels"]:
        w["z"] = round(w["z"], 3)
tracks = json.load(open(os.path.join(R, "sample_tracks_B85_baseline.json")))
t = t.replace("/*HIST*/null", json.dumps(hist, separators=(",", ":")))
t = t.replace("/*TRACKS*/null", json.dumps(tracks, separators=(",", ":")))
open(os.path.join(H, "index.html"), "w").write(t)
print("index.html", len(t) // 1024, "KB")
