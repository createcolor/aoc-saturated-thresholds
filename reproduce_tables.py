"""Reproduce Tables 2-5 of the paper from data/thresholds.csv.

    python reproduce_tables.py            # write output/table2.csv ... table5.csv and output/tables.md
    python reproduce_tables.py --check    # also compare every value with expected/ (the printed tables)

Table 3 needs the published data of Gladilin et al. (2025) and Witt (1999): run fetch_published_data.py
once first. Without them Table 3 is skipped.
"""
import json
import os
import sys
from statistics import median

import colour
import numpy as np
import pandas as pd

import analysis as a

OUT = os.path.join(a.HERE, "output")
EXPECTED = os.path.join(a.HERE, "expected")
PUBLISHED = os.path.join(a.DATA, "published")


def f2(v):
    return "--" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.2f}"


# ---------------------------------------------------------------- group thresholds per direction

def ours(d, dev, observers):
    """Per observer: {(centre, angle): (centre xyY, median threshold xyY)} at the standard centres."""
    out = {}
    for o in observers:
        g = d[(d.device == dev) & (d.observer == o) & d.centre.isin(a.STANDARD)]
        prof = {}
        for (k, ang), gg in g.groupby(["centre", "angle"]):
            origin = [gg.cx.iloc[0], gg.cy.iloc[0], gg.cY.iloc[0]]
            prof[(k, int(ang))] = (origin, [gg.x.median(), gg.y.median(), origin[2]])
        out[o] = prof
    return out


def _xyz(q):
    return colour.xyY_to_XYZ(np.asarray(q, float)) / 100.0


def consensus(profiles):
    """Group threshold in each direction: median over observers, taken in XYZ (as Gladilin et al. 2025)."""
    keys = set.intersection(*(set(p) for p in profiles.values()))
    out = {}
    for key in keys:
        o = np.median([_xyz(p[key][0]) for p in profiles.values()], axis=0)
        t = np.median([_xyz(p[key][1]) for p in profiles.values()], axis=0)
        out[key] = (colour.XYZ_to_xyY(o) * [1, 1, 100], colour.XYZ_to_xyY(t) * [1, 1, 100])
    return out


def _dist(p):
    o, t = p
    return float(np.hypot(t[0] - o[0], t[1] - o[1]))


def compare(ref, cmp, centre=None, measure=a.stress):
    """NRMSE or STRESS between the threshold lengths in xy of two sets, at one centre or all."""
    keys = sorted(k for k in set(ref) & set(cmp) if centre is None or k[0] == centre)
    if len(keys) < 2:
        return np.nan
    return measure([_dist(ref[k]) for k in keys], [_dist(cmp[k]) for k in keys])


# ---------------------------------------------------------------- Table 2

def table2(d):
    obs = a.paired_observers(d)
    disp, aoc = (consensus(ours(d, dev, obs)) for dev in ("display", "aoc"))
    rows = [{"Centre": a.LABEL[k] if k else "All standard",
             "NRMSE": f2(compare(disp, aoc, k, a.nrmse)), "STRESS": f2(compare(disp, aoc, k))}
            for k in a.STANDARD + [None]]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Table 3

def load_gladilin():
    obs = {}
    for i in range(1, 5):
        payload = json.load(open(os.path.join(PUBLISHED, f"Participant_{i}.json")))
        prof = {}
        for cc in payload["color_centers"]:
            name = next((k for k, v in a.STANDARD_XYY.items() if abs(cc["center_x"] - v[0]) < 1e-3
                         and abs(cc["center_y"] - v[1]) < 1e-3), None)
            if name is None:
                continue                                # their three centres not measured here
            by = {}
            for m in cc["measurements"]:
                if m["angle_2"] == 0:                   # the eight directions in the chromaticity plane
                    by.setdefault(m["angle_1"], []).append([m["x"], m["y"], m["Y"]])
            origin = [cc["center_x"], cc["center_y"], cc["center_Y"]]
            for ang, v in by.items():
                v = np.asarray(v)
                prof[(name, ang)] = (origin, [median(v[:, 0]), median(v[:, 1]), median(v[:, 2])])
        obs[f"Participant_{i}.json"] = prof
    return obs


def load_witt():
    """Witt's chromatic pairs (lightness share <= 0.2) within ΔE00 2 of a standard centre."""
    payload = json.load(open(os.path.join(PUBLISHED, "witt.json")))
    pairs = (np.asarray(payload["xyz"]) / 100.0)[np.asarray(payload["pairs"])]
    dv = np.asarray(payload["dv"], float)
    lab = colour.XYZ_to_Lab(pairs, illuminant=a.D65_XY)
    light = np.abs(lab[:, 0, 0] - lab[:, 1, 0])
    chroma = np.hypot(lab[:, 0, 1] - lab[:, 1, 1], lab[:, 0, 2] - lab[:, 1, 2])
    chromatic = light / np.maximum(np.hypot(light, chroma), 1e-12) <= 0.2
    xyY = colour.XYZ_to_xyY(pairs)
    groups = {}
    for name, centre in a.STANDARD_XYY.items():
        org = colour.XYZ_to_Lab(colour.xyY_to_XYZ(np.asarray(centre)) / 100.0, illuminant=a.D65_XY)
        near = np.all([colour.difference.delta_E_CIE2000(colour.XYZ_to_Lab(pairs[:, i], illuminant=a.D65_XY),
                                                         org) < 2.0 for i in (0, 1)], axis=0)
        keep = near & chromatic
        if keep.any():
            groups[name] = (xyY[keep, 1, :2] - xyY[keep, 0, :2], dv[keep])
    return groups


def compare_witt(profile, witt, centre=None):
    """STRESS of Witt's visual differences against those an ellipse predicts, sqrt(d' G d)."""
    pred, obs = [], []
    for k, (off, dv) in witt.items():
        if centre and k != centre:
            continue
        pts = np.array([[t[0] - o[0], t[1] - o[1]] for (kk, _), (o, t) in profile.items() if kk == k])
        if len(pts) < 3:
            continue
        G = a.metric_tensor(pts[:, 0], pts[:, 1])
        pred.append(np.sqrt(np.maximum(np.einsum("ij,jk,ik->i", off, G, off), 0)))
        obs.append(dv)
    if not pred:
        return np.nan
    return a.stress(np.concatenate(obs), np.concatenate(pred))


def table3(d):
    obs = a.paired_observers(d)
    gl = load_gladilin()
    glc = consensus(gl)
    per_aoc = ours(d, "aoc", obs)
    aoc, disp = consensus(per_aoc), consensus(ours(d, "display", obs))
    witt = load_witt()

    def floor(profiles):
        return lambda k: np.mean([compare(consensus(profiles), p, k) for p in profiles.values()])

    lines = [("AOC vs Gladilin et al. (2025)", lambda k: compare(glc, aoc, k)),
             ("Display vs Gladilin et al. (2025)", lambda k: compare(glc, disp, k)),
             ("AOC vs Witt (1999)", lambda k: compare_witt(aoc, witt, k)),
             ("Display vs Witt (1999)", lambda k: compare_witt(disp, witt, k)),
             ("Gladilin et al. vs Witt (1999)", lambda k: compare_witt(glc, witt, k)),
             ("One observer vs group, Gladilin et al.", floor(gl)),
             ("One observer vs group, AOC", floor(per_aoc))]
    rows = [{"Comparison": label, **{a.LABEL[k] if k else "All": f2(fn(k)) for k in a.STANDARD + [None]}}
            for label, fn in lines]
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Table 4

def intra_nrmse(g):
    """One observer: NRMSE of the repeats against their mean in each direction."""
    mean_dir = g.groupby(["centre", "angle"]).radius.transform("mean")
    return a.nrmse(mean_dir.values, g.radius.values)


def inter(g, measure):
    """Each observer's mean over repeats against the mean over observers, averaged over observers."""
    df = g.groupby(["centre", "angle", "observer"]).radius.mean().unstack()
    mean = df.mean(axis=1)
    return np.mean([measure(mean[df[o].notna()].values, df[o].dropna().values) for o in df.columns])


def table4(d):
    obs = a.paired_observers(d)
    rows = []
    for label, centres in ([(a.LABEL[k], [k]) for k in a.STANDARD] + [("All standard", a.STANDARD)]
                           + [(a.LABEL[k], [k]) for k in a.SATURATED] + [("All saturated", a.SATURATED)]):
        row = {"Centre": label}
        for dev, lab in (("aoc", "AOC"), ("display", "Display")):
            g = d[(d.device == dev) & d.centre.isin(centres)]
            if centres[0] in a.STANDARD:
                g = g[g.observer.isin(obs)]
            v = ([np.mean([intra_nrmse(gg) for _, gg in g.groupby("observer")]), inter(g, a.nrmse),
                  inter(g, a.stress)] if g.observer.nunique() > 1 else [None] * 3)
            for name, x in zip(("intra (NRMSE)", "inter (NRMSE)", "inter (STRESS)"), v):
                row[f"{lab} {name}"] = f2(x)
        rows.append(row)
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Table 5

def metric_lengths(g):
    """Group thresholds of one centre expressed as distances in every metric (test colour at the centre's Y)."""
    prof = a.group_profile(g)
    cx, cy, cY = g[["cx", "cy", "cY"]].iloc[0]
    return {m: np.array([fn((cx, cy, cY), (cx + p.dx, cy + p.dy, cY)) for p in prof.itertuples()])
            for m, fn in a.METRICS.items()}


def uniformity(d, centres):
    """STRESS of the lengths against equal lengths (v_i = 1), centres pooled."""
    e = [metric_lengths(d[d.centre == k]) for k in centres]
    return {m: a.stress(np.ones(sum(len(x[m]) for x in e)), np.concatenate([x[m] for x in e])) for m in a.METRICS}


def lengths_2015(d):
    """Group thresholds of all ten AOC centres in one observer, CIE 2015 2 deg, in every metric. The test
    colour keeps its own luminance (dY)."""
    conv = a.to_2015(d)
    out = {}
    for k in a.STANDARD + a.SATURATED:
        g = conv[conv.centre == k]
        cx, cy, cY = g[["cx", "cy", "cY"]].iloc[0]
        prof = a.group_profile(g)
        out[k] = {m: np.array([fn((cx, cy, cY), (cx + p.dx, cy + p.dy, cY + p.dY)) for p in prof.itertuples()])
                  for m, fn in a.METRICS.items()}
    return out


def stress_k(e, k):
    """STRESS of lengths e against equal lengths with a given scale k (not fitted to e)."""
    e = np.asarray(e, float)
    return float(np.sqrt(np.mean((1 - k * e) ** 2)))


def metric_fits(d):
    """The scale k fitted on all ten centres ("All ten centres"), and the k of the standard centres applied
    to the saturated ones ("Scale from standard"). 1/k is the best common length, D = sum(e^2) / sum(e)."""
    L = lengths_2015(d)
    out = {}
    for m in a.METRICS:
        std = np.concatenate([L[k][m] for k in a.STANDARD])
        sat = np.concatenate([L[k][m] for k in a.SATURATED])
        D = float(np.sum(std ** 2) / np.sum(std))
        out[m] = dict(ten=a.stress(np.ones(len(std) + len(sat)), np.r_[std, sat]), from_standard=stress_k(sat, 1 / D))
    return out


def table5(d):
    aoc = d[d.device == "aoc"]
    fits = metric_fits(d)
    display = uniformity(d[(d.device == "display") & d.observer.isin(a.paired_observers(d))], a.STANDARD)
    rows = []
    for title, centres in (("Standard centres", a.STANDARD), ("Saturated centres", a.SATURATED)):
        rows.append({"Centre": title, **{m: "" for m in a.METRICS}})
        pooled = {m: [] for m in a.METRICS}
        for k in centres:
            r = {"Centre": a.LABEL[k]}
            for m, dist in metric_lengths(aoc[aoc.centre == k]).items():
                pooled[m].append(dist)
                r[m] = f2(a.stress(np.ones(len(dist)), dist))
            rows.append(r)
        rows.append({"Centre": "All, AOC",
                     **{m: f2(a.stress(np.ones(sum(map(len, v))), np.concatenate(v))) for m, v in pooled.items()}})
        if title.startswith("Standard"):
            rows.append({"Centre": "All, display", **{m: f2(v) for m, v in display.items()}})
        else:
            rows.append({"Centre": "Scale from standard", **{m: f2(v["from_standard"]) for m, v in fits.items()}})
            rows.append({"Centre": "All ten centres", **{m: f2(v["ten"]) for m, v in fits.items()}})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- output

TITLES = {2: "Differences between the thresholds on the AOC and on the display",
          3: "Agreement with published data at the standard centres (STRESS)",
          4: "Intra- and interobserver variability",
          5: "Uniformity of colour-difference metrics at threshold (STRESS)"}


def to_md(df):
    lines = ["| " + " | ".join(df.columns) + " |", "|" + "---|" * len(df.columns)]
    lines += ["| " + " | ".join(str(v) for v in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join(lines)


def check(n, df):
    want = pd.read_csv(os.path.join(EXPECTED, f"table{n}.csv"), dtype=str, keep_default_na=False)
    if list(want.columns) != list(df.columns) or want.shape != df.shape:
        return [f"columns or size differ: {list(df.columns)} {df.shape} vs {list(want.columns)} {want.shape}"]
    got = df.astype(str)
    return [f"{got.iloc[i, 0]} / {col}: {got.iloc[i][col]} (paper {want.iloc[i][col]})"
            for i in range(len(df)) for col in df.columns[1:] if got.iloc[i][col] != want.iloc[i][col]]


def main(do_check):
    d = a.load()
    os.makedirs(OUT, exist_ok=True)
    have_published = all(os.path.exists(os.path.join(PUBLISHED, f))
                         for f in [f"Participant_{i}.json" for i in range(1, 5)] + ["witt.json"])
    makers = {2: table2, 3: table3 if have_published else None, 4: table4, 5: table5}
    md, failed = [], False
    for n, make in makers.items():
        if make is None:
            print(f"Table {n}: skipped (run fetch_published_data.py first)")
            continue
        df = make(d)
        df.to_csv(os.path.join(OUT, f"table{n}.csv"), index=False)
        md.append(f"## Table {n}. {TITLES[n]}\n\n{to_md(df)}\n")
        print(f"\nTable {n}. {TITLES[n]}\n{df.to_string(index=False)}")
        if do_check:
            diff = check(n, df)
            failed |= bool(diff)
            print(f"Table {n}: " + ("matches the paper" if not diff else "DIFFERS from the paper:\n  " + "\n  ".join(diff)))
    with open(os.path.join(OUT, "tables.md"), "w", encoding="utf-8") as f:
        f.write("# Tables 2-5 (reproduce_tables.py)\n\n" + "\n".join(md))
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main("--check" in sys.argv[1:]))
