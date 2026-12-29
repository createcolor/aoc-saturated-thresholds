"""Shared definitions for reproduce_tables.py: data, threshold ellipses, NRMSE and STRESS (Eq. 1 of the
paper), the colour-difference metrics of Table 5, and the conversion of the standard centres from the
CIE 1964 10-degree to the CIE 2015 2-degree observer.

Coordinates are xyY with Y in cd/m2. Each centre is given in the observer it was specified in (column
`frame`): CIE 1964 10 deg for the standard centres, CIE 2015 2 deg for the saturated centres.
"""
import os

import colour
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")

STANDARD = ["white", "red", "yellow", "green", "blue"]
SATURATED = ["sat_green", "sat_cyan", "sat_violet_blue", "sat_purple", "sat_bright_red"]
LABEL = {"white": "Grey", "red": "Red", "yellow": "Yellow", "green": "Green", "blue": "Blue",
         "sat_green": "Sat green", "sat_cyan": "Sat cyan", "sat_violet_blue": "Sat violet-blue",
         "sat_purple": "Sat purple", "sat_bright_red": "Sat bright red"}
# standard centres, xyY (CIE 1964 10 deg), as in Table 1 of the paper and in Gladilin et al. (2025)
STANDARD_XYY = {"white": (0.314, 0.331, 30.0), "red": (0.484, 0.342, 14.1), "yellow": (0.388, 0.428, 69.3),
                "green": (0.248, 0.362, 24.0), "blue": (0.219, 0.216, 8.8)}


# ---------------------------------------------------------------- data

def load():
    """All thresholds: one row per setting (one observer, device, centre, direction and repeat)."""
    d = pd.read_csv(os.path.join(DATA, "thresholds.csv"))
    d["angle"] = d.direction * 45
    d["dx"], d["dy"] = d.x - d.cx, d.y - d.cy
    d["radius"] = np.hypot(d.dx, d.dy)
    return d


def paired_observers(d, centres=STANDARD):
    """Observers measured on both devices at every one of `centres`."""
    sets = []
    for dev in ("aoc", "display"):
        g = d[(d.device == dev) & d.centre.isin(centres)].groupby("observer").centre.nunique()
        sets.append(set(g[g == len(centres)].index))
    return sorted(sets[0] & sets[1])


# ---------------------------------------------------------------- ellipses

def metric_tensor(dx, dy):
    """Centred ellipse g11 dx^2 + 2 g12 dx dy + g22 dy^2 = 1, fitted by linear least squares."""
    A = np.column_stack([dx ** 2, 2 * dx * dy, dy ** 2])
    (g11, g12, g22), *_ = np.linalg.lstsq(A, np.ones(len(dx)), rcond=None)
    if g11 <= 0 or g22 <= 0 or g11 * g22 - g12 ** 2 <= 0:
        return None
    return np.array([[g11, g12], [g12, g22]])


def group_profile(d):
    """Group threshold in each direction: median over observers of each observer's median over repeats."""
    cols = ["dx", "dy"] + [v for v in ("dY",) if v in d]
    per = d.groupby(["observer", "angle"])[cols].median().reset_index()
    return per.groupby("angle")[cols].median()


# ---------------------------------------------------------------- agreement (Eq. 1)

def stress(v, e):
    """STRESS of e against the reference v, with the fitted scale k = sum(e v) / sum(e^2)."""
    v, e = np.asarray(v, float), np.asarray(e, float)
    k = np.sum(e * v) / np.sum(e ** 2)
    return float(np.sqrt(np.sum((v - k * e) ** 2) / np.sum(v ** 2)))


def nrmse(v, e):
    """NRMSE of e against the reference v (no scale factor)."""
    v, e = np.asarray(v, float), np.asarray(e, float)
    return float(np.sqrt(np.sum((v - e) ** 2) / np.sum(v ** 2)))


# ---------------------------------------------------------------- colour-difference metrics (Table 5)

D65_XY = colour.XYZ_to_xy(np.array([0.95047, 1.0, 1.08883]))   # white of Witt's samples (Table 3)
WHITE_XY = np.array([0.3389, 0.3520])            # the booth lamp, measured (CIE 1964 10 deg)
WHITE_XYZ = colour.xyY_to_XYZ([*WHITE_XY, 1.0])   # relative: Y = 1 is 100 cd/m2
L_A, Y_B = 100.0, 70.0                            # adapting luminance (cd/m2) and relative background
SURROUND = colour.appearance.VIEWING_CONDITIONS_CAM16["Average"]


def _rel(xyY):
    return colour.xyY_to_XYZ(np.asarray(xyY, float)) / 100.0


def _abs(xyY):
    return colour.xyY_to_XYZ(np.asarray(xyY, float))


def _lab(xyY):
    return colour.XYZ_to_Lab(_rel(xyY), illuminant=WHITE_XY)


def _euclid(f):
    return lambda c, p: float(np.linalg.norm(f(p) - f(c)))


# distance between two colours, centre c and test colour p, each xyY with Y in cd/m2
METRICS = {
    "u'v'": _euclid(lambda q: colour.xy_to_Luv_uv(np.asarray(q[:2], float))),
    "CIELAB": lambda c, p: float(colour.difference.delta_E_CIE1976(_lab(c), _lab(p))),
    "CIE94": lambda c, p: float(colour.difference.delta_E_CIE1994(_lab(c), _lab(p))),
    "ΔE00": lambda c, p: float(colour.difference.delta_E_CIE2000(_lab(c), _lab(p))),
    "CAM16-UCS": _euclid(lambda q: colour.XYZ_to_CAM16UCS(_rel(q), XYZ_w=WHITE_XYZ, L_A=L_A, Y_b=Y_B,
                                                          surround=SURROUND)),
    "Jzazbz": _euclid(lambda q: colour.XYZ_to_Jzazbz(_abs(q))),
    "ICtCp (ΔE ITP)": lambda c, p: float(colour.difference.delta_E_ITP(colour.XYZ_to_ICtCp(_abs(c)),
                                                                      colour.XYZ_to_ICtCp(_abs(p)))),
    "OKLab": _euclid(lambda q: colour.XYZ_to_Oklab(_rel(q))),
}


# ---------------------------------------------------------------- CIE 1964 10 deg -> CIE 2015 2 deg (AOC)
# The AOC shows every colour as a mixture of four primaries, so a colour specified for one standard observer
# has a definite colour for another once the drive levels of the primaries are known. data/aoc_primaries.csv
# gives the drive levels at each standard centre and data/aoc_primary_spectra.csv the measured spectrum of
# each primary per unit of drive. A test colour is the exact solution with the least relative change of the
# drive levels from the centre, the rule the AOC software uses.

CMFS = {"1964_10": colour.MSDS_CMFS["CIE 1964 10 Degree Standard Observer"],
        "2015_2": colour.MSDS_CMFS["CIE 2015 2 Degree Standard Observer"]}


def _xyz(x, y, Y):
    return np.array([x / y * Y, Y, (1 - x - y) / y * Y])


def _least_change(A, ref, want):
    """Drive levels p with A p = want and the least relative change from ref; a nearly-off primary
    counts as at least 5 % of the strongest one."""
    D = np.diag(np.maximum(ref, 0.05 * ref.max()) ** 2)
    p = ref + D @ A.T @ np.linalg.solve(A @ D @ A.T, want - A @ ref)
    assert (p >= 0).all(), "a primary would need negative drive"
    return p


class ToCIE2015:
    """xyY (CIE 1964 10 deg) of a colour shown on the AOC at one standard centre -> xyY (CIE 2015 2 deg)."""

    def __init__(self, centre):
        prim = pd.read_csv(os.path.join(DATA, "aoc_primaries.csv"), float_precision="round_trip")
        spec = pd.read_csv(os.path.join(DATA, "aoc_primary_spectra.csv"), float_precision="round_trip")
        g = prim[prim.centre == centre].sort_values("channel")
        grid = spec.wavelength_nm.values
        S = np.array([spec[f"{centre}_ch{ch}"].values for ch in g.channel])        # 4 x wavelengths

        def unit_xyz(frame):
            cm = CMFS[frame]
            M = np.column_stack([np.interp(grid, cm.wavelengths, cm.values[:, i], left=0, right=0)
                                 for i in range(3)])
            return S @ M                                                         # 4 x 3

        X, Z = unit_xyz("1964_10"), unit_xyz("2015_2")
        target = np.array(STANDARD_XYY[centre], float)
        ref = g.reference_drive.values
        ref = ref * target[2] / (ref @ X)[1]
        self.A, self.B = X.T, Z.T
        self.centre = _least_change(self.A, ref, _xyz(*target))

    def __call__(self, x, y, Y):
        q = self.B @ _least_change(self.A, self.centre, _xyz(x, y, Y))
        return np.array([q[0] / q.sum(), q[1] / q.sum(), q[1]])


def to_2015(d):
    """AOC rows with every colour in CIE 2015 2 deg. Adds tY, the luminance of the test colour, and dY, its
    difference from the centre: equal luminance for one observer is not quite equal for the other."""
    d = d[d.device == "aoc"].copy()
    d["tY"] = d.cY
    for k in [k for k in STANDARD if k in set(d.centre)]:
        conv, sel = ToCIE2015(k), d.centre == k
        g = d[sel]
        d.loc[sel, ["x", "y", "tY"]] = np.array([conv(x, y, Y) for x, y, Y in zip(g.x, g.y, g.cY)])
        d.loc[sel, ["cx", "cy", "cY"]] = conv(*g[["cx", "cy", "cY"]].iloc[0])
        d.loc[sel, "frame"] = "2015_2"
    d["dx"], d["dy"], d["dY"] = d.x - d.cx, d.y - d.cy, d.tY - d.cY
    d["radius"] = np.hypot(d.dx, d.dy)
    return d
