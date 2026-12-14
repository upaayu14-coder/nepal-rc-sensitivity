"""check_elastic.py - independent verification of frame3.py, with no OpenSees in the check.

Two things are checked from first principles:

1. ELASTIC LATERAL STIFFNESS.  The frame is re-analysed with a plane-frame direct
   stiffness solver written here, using section EI obtained by integrating the
   same fibre layout and the same material laws (Concrete01 E0 = 2fc/eps_c0,
   Steel01 E = 200 GPa).  It must reproduce K0 from the OpenSees model, which is
   measured at 0.05% roof drift, i.e. inside the elastic range.

2. SEISMIC WEIGHT.  Wt is re-derived by hand from the load pattern
   (DL + 0.25 LL, roof 0.6 DL + 0.25*1.5) and compared with the model's own Wt.

Neither check proves the physics is right.  They prove the geometry, section
properties, units, storey heights, boundary conditions and diaphragm restraint
are transcribed correctly, which is where silent errors live.

Run:  python check_elastic.py
"""
import math
import numpy as np
from frame3 import run_frame3, FR

A16 = math.pi * 0.016 ** 2 / 4          # m^2, one 16 mm bar
A12 = math.pi * 0.012 ** 2 / 4
BAY = 4.5                               # m, two bays
LL = 4.0                                # kN/m, floor live load


# ---------------------------------------------------------------- sections ---
def section_EA_EI(b, h, cover, tie, bars, fc, k_conf, eps_c0=0.002):
    """EA, EI about the in-plane bending axis, in kN and kN.m^2.

    b, h in mm; cover, tie in mm; bars = [(y_mm, z_mm, area_mm2), ...].
    Concrete01 stores its initial slope as E0 = 2*fc/eps_c0, so the effective
    modulus is not 4700*sqrt(fc); the check must use the model's law.
    """
    cc = (cover + tie / 2) / 1000.0
    b, h = b / 1000.0, h / 1000.0
    a_core = max(b - 2 * cc, 0.0) * max(h - 2 * cc, 0.0)
    i_core = max(b - 2 * cc, 0.0) * max(h - 2 * cc, 0.0) ** 3 / 12.0
    i_gross = b * h ** 3 / 12.0
    e_unconf = 2 * fc * 1e3 / eps_c0                       # kPa
    e_conf = 2 * k_conf * fc * 1e3 / (1.5 * eps_c0)        # kPa
    e_s = 2.0e8                                            # kPa, 200 GPa
    ei = e_conf * i_core + e_unconf * (i_gross - i_core)
    ea = e_conf * a_core + e_unconf * (b * h - a_core)
    for y, _z, a in bars:
        ei += e_s * (a * 1e-6) * (y / 1000.0) ** 2
        ea += e_s * (a * 1e-6)
    return ea, ei


def col_bars(b_mm, spec, scale):
    """Re-derive the bar layout of frame3._col_bars: (corner dia, mid dia)."""
    dc, dm = spec
    out = []
    if dc:
        y = b_mm / 2 - (40 + 8 + dc / 2)
        out += [(y, y, A16 * 1e6 if dc == 16 else A12 * 1e6)] * 0
        a = (A16 if dc == 16 else A12) * 1e6 * scale
        out += [(y, y, a), (y, -y, a), (-y, y, a), (-y, -y, a)]
    if dm:
        y = b_mm / 2 - (40 + 8 + dm / 2)
        a = (A16 if dm == 16 else A12) * 1e6 * scale
        out += [(y, 0.0, a), (-y, 0.0, a), (0.0, y, a), (0.0, -y, a)]
    return out


def beam_bars(b_mm, h_mm, cover, tie, top, bot, scale):
    """Re-derive frame3._beam_bars."""
    out = []
    for row, sign in ((top, 1), (bot, -1)):
        zz = b_mm / 2 - (cover + tie + max(row) / 2)
        zs = np.linspace(-zz, zz, len(row)) if len(row) > 1 else [0.0]
        for d, z in zip(row, zs):
            y = sign * (h_mm / 2 - (cover + tie + d / 2))
            out.append((float(y), float(z), (A16 if d == 16 else A12) * 1e6 * scale))
    return out


def frame_sections(name, fc, k_conf, cover_mm=40.0):
    """Per-storey column and per-floor beam (EA, EI) for frame A or B."""
    cfg = FR[name]
    sc = cfg["scale"]
    cols, beams = [], []
    for s in range(3):
        b = cfg["col_b"][s] * 1000.0
        # exterior column governs the stiffness check; interior is stiffer, so
        # report the exterior one and note the mixing is in the model itself.
        bars = col_bars(b, cfg["col_ext"][s], sc)
        cols.append(section_EA_EI(b, b, cover_mm, cfg["col_tie"] * 1000, bars, fc, k_conf))
    for f in range(3):
        bars = beam_bars(cfg["beam_b"] * 1000, cfg["beam_h"] * 1000,
                         cfg["beam_cover"] * 1000, cfg["beam_tie"] * 1000,
                         cfg["beam_top"][f], cfg["beam_bot"][f], sc)
        beams.append(section_EA_EI(cfg["beam_b"] * 1000, cfg["beam_h"] * 1000,
                                   cfg["beam_cover"] * 1000, cfg["beam_tie"] * 1000,
                                   bars, fc, k_conf))
    return cols, beams


# ------------------------------------------------------------- direct stiffness
def k_local(ea, ei, Lg):
    a, b = ea / Lg, ei / Lg ** 3
    return np.array([
        [a, 0, 0, -a, 0, 0],
        [0, 12 * b, 6 * b * Lg, 0, -12 * b, 6 * b * Lg],
        [0, 6 * b * Lg, 4 * b * Lg ** 2, 0, -6 * b * Lg, 2 * b * Lg ** 2],
        [-a, 0, 0, a, 0, 0],
        [0, -12 * b, -6 * b * Lg, 0, 12 * b, -6 * b * Lg],
        [0, 6 * b * Lg, 2 * b * Lg ** 2, 0, -6 * b * Lg, 4 * b * Lg ** 2],
    ])


def t_local(c, s):
    T = np.zeros((6, 6))
    R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    T[:3, :3] = R
    T[3:, 3:] = R
    return T


def lateral_stiffness(hs, cols, beams, beam_scale=1.0, no_beams=False, Fi=None):
    """Lateral stiffness at the roof, in the same sense frame3.py measures K0.

    Fi=None applies one unit load at the roof (used for the closed-form limit
    tests).  Fi=[...] applies the NBC storey forces and returns total V / roof
    displacement, which is what run_frame3 reports as K0.
    """
    nfloor = len(hs)
    ys = np.concatenate(([0.0], np.cumsum(hs)))
    nid = lambda f, c: f * 3 + c
    xy = {nid(f, c): (c * BAY, ys[f]) for f in range(nfloor + 1) for c in range(3)}
    ndof = 4 * 3 * 3
    K = np.zeros((ndof, ndof))

    def add(n1, n2, ea, ei):
        x1, y1 = xy[n1]
        x2, y2 = xy[n2]
        Lg = math.hypot(x2 - x1, y2 - y1)
        c, s = (x2 - x1) / Lg, (y2 - y1) / Lg
        T = t_local(c, s)
        kg = T.T @ k_local(ea, ei, Lg) @ T
        idx = [3 * n1, 3 * n1 + 1, 3 * n1 + 2, 3 * n2, 3 * n2 + 1, 3 * n2 + 2]
        for i in range(6):
            for j in range(6):
                K[idx[i], idx[j]] += kg[i, j]

    for f in range(1, nfloor + 1):
        ea, ei = cols[f - 1]
        for c in range(3):
            add(nid(f - 1, c), nid(f, c), ea, ei)
    for f in range(1, nfloor + 1):
        ea, ei = beams[f - 1]
        if no_beams:
            continue
        for c in range(2):
            add(nid(f, c), nid(f, c + 1), ea, ei * beam_scale)

    # mapping: base fixed, floor ux tied to the left node of that floor
    m = np.full(ndof, -1)
    master = {}
    nxt = 0
    for f in range(nfloor + 1):
        for c in range(3):
            for d in (0, 1, 2):
                full = 3 * nid(f, c) + d
                if f == 0:
                    continue                      # fixed base
                if d == 0 and c > 0:              # rigid diaphragm
                    master[full] = 3 * nid(f, 0) + 0
                    continue
                m[full] = nxt
                nxt += 1
    for full, tgt in master.items():
        m[full] = m[tgt]
    keep = np.where(m >= 0)[0]
    Kred = np.zeros((nxt, nxt))
    for a in keep:
        for b in keep:
            Kred[m[a], m[b]] += K[a, b]
    F = np.zeros(nxt)
    if Fi is None:
        F[m[3 * nid(nfloor, 0) + 0]] = 1.0
        total = 1.0
    else:
        for f in range(1, nfloor + 1):
            F[m[3 * nid(f, 0) + 0]] = Fi[f - 1]
        total = float(np.sum(Fi))
    u = np.linalg.solve(Kred, F)
    return total / u[m[3 * nid(nfloor, 0) + 0]]


# ------------------------------------------------------------------- results --
MEAN = {"A": dict(fc=15.7, fy=554.0, k_conf=1.25), "B": dict(fc=12.0, fy=460.0, k_conf=1.25)}
REF = {"A": dict(K0=2555.73, V1=125.12, V2=134.36), "B": dict(K0=757.74, V1=None, V2=None)}
DL0 = 25.0


def fi_pattern(name, DL=DL0):
    """NBC storey forces Fi proportional to W*h, normalised to 1 kN total."""
    hs = FR[name]["h"]
    w = [DL + 0.25 * LL, DL + 0.25 * LL, 0.6 * DL + 0.25 * 1.5]
    W = [wi * 2 * BAY for wi in w]
    hc = [hs[0], hs[0] + hs[1], sum(hs)]
    wh = [W[i] * hc[i] for i in range(3)]
    return [x / sum(wh) for x in wh]

print("=" * 74)
print("1. ELASTIC LATERAL STIFFNESS  (independent direct-stiffness solver)")
print("=" * 74)
print(f"{'frame':<6}{'K check':>12}{'K0 model':>12}{'diff %':>9}   note")
for name, p in MEAN.items():
    cols, beams = frame_sections(name, p["fc"], p["k_conf"])
    hs = FR[name]["h"]
    k = lateral_stiffness(hs, cols, beams, Fi=fi_pattern(name))
    print(f"{name:<6}{k:>12.0f}{REF[name]['K0']:>12.2f}{100*(k/REF[name]['K0']-1):>9.1f}"
          f"   unloaded, same Fi, no P-Delta")

def shear_building(hs, cols):
    """Exact roof stiffness of the shear-building idealisation (rigid beams)."""
    n = len(hs)
    ks = [3 * 12 * ei / h ** 3 for ei, h in zip([c[1] for c in cols], hs)]
    K = np.zeros((n, n))
    for i in range(n):
        K[i, i] += ks[i]                       # storey below floor i
        if i + 1 < n:
            K[i, i] += ks[i + 1]               # storey above floor i
            K[i, i + 1] -= ks[i + 1]
            K[i + 1, i] -= ks[i + 1]
    return 1.0 / np.linalg.inv(K)[n - 1, n - 1]


def cantilever(hs, cols):
    """Exact roof stiffness of the flexible-beam idealisation (no beams)."""
    ys = np.concatenate(([0.0], np.cumsum(hs)))
    H = ys[-1]
    d = sum(((H - ys[j]) ** 3 - (H - ys[j + 1]) ** 3) / (3.0 * cols[j][1])
            for j in range(len(hs)))
    return 1.0 / d


print()
print("1b. SOLVER LIMIT TESTS  (must approach the closed-form bounds)")
print(f"{'frame':<5}{'bound':>11}" + "".join(f"{'x'+str(s):>10}" for s in (1, 10, 100, 1000)))
for name in MEAN:
    cols, beams = frame_sections(name, MEAN[name]["fc"], MEAN[name]["k_conf"])
    hs = np.array(FR[name]["h"])
    row = "".join(f"{lateral_stiffness(hs, cols, beams, beam_scale=s):>10.0f}"
                  for s in (1, 10, 100, 1000))
    print(f"{name:<5}{'shear':>11}" + row + f"   bound {shear_building(hs, cols):.0f}")
    k_free = lateral_stiffness(hs, cols, beams, no_beams=True)
    print(f"{name:<5}{'no beams':>11}{k_free:>10.0f}" + " " * 30
          + f"   bound {cantilever(hs, cols):.0f}")

print()
print("1c. SECTION STIFFNESS USED  (EI, kN.m^2)")
for name in MEAN:
    cols, beams = frame_sections(name, MEAN[name]["fc"], MEAN[name]["k_conf"])
    print(f"{name}: column EI per storey  " + "  ".join(f"{c[1]:>9.0f}" for c in cols))
    print(f"{name}: beam   EI per floor   " + "  ".join(f"{b[1]:>9.0f}" for b in beams))


# ------------------------------------------------- is K0 tangent or secant? --
def opensees_stiffness(name, fc, fy, DL, k_conf, cover=0.04, dU=0.0025, steps=40,
                       gravity_scale=1.0, pdelta=True):
    """Rebuild the frame3.py model and return (drift %, shear kN) pairs.

    Used to separate the initial tangent stiffness from the secant value that
    run_frame3 reports as K0.  With the model's own dU the first pair must
    reproduce the published K0, which is what validates this harness.
    """
    import openseespy.opensees as ops
    import frame3 as f3
    cfg = f3.FR[name]
    hs = cfg["h"]; H = sum(hs); L = f3.BAY; sc = cfg["scale"]
    ys = [0.0, hs[0], hs[0] + hs[1], H]
    nid = lambda f, c: 10 * f + c + 1
    ops.wipe()
    ops.model("basic", "-ndm", 2, "-ndf", 3)
    for f in range(4):
        for c in range(3):
            ops.node(nid(f, c), c * L, ys[f])
    for c in range(3):
        ops.fix(nid(0, c), 1, 1, 1)
    for f in range(1, 4):
        for c in (1, 2):
            ops.equalDOF(nid(f, 0), nid(f, c), 1)
    ops.uniaxialMaterial("Concrete01", 1, -fc * 1e3, -0.002, -0.2 * fc * 1e3, -0.006)
    ops.uniaxialMaterial("Concrete01", 2, -k_conf * fc * 1e3, -0.003, -0.8 * k_conf * fc * 1e3, -0.012)
    ops.uniaxialMaterial("Steel01", 3, fy * 1e3, 2.0e8, 0.01)
    ops.geomTransf("PDelta" if pdelta else "Linear", 1); ops.geomTransf("Linear", 2)
    for s in range(1, 4):
        b = cfg["col_b"][s - 1]
        for k, spec in ((1, cfg["col_ext"][s - 1]), (2, cfg["col_int"][s - 1])):
            f3._fiber_section(10 * s + k, b, b, cover, cfg["col_tie"],
                              f3._col_bars(b, cover, cfg["col_tie"], spec, sc))
            ops.beamIntegration("Lobatto", 10 * s + k, 10 * s + k, 5)
        for c in range(3):
            tag = 10 * s + (2 if c == 1 else 1)
            ops.element("forceBeamColumn", 100 * s + c + 1, nid(s - 1, c), nid(s, c), 1, tag)
    for f in range(1, 4):
        bars = f3._beam_bars(cfg["beam_b"], cfg["beam_h"], cfg["beam_cover"], cfg["beam_tie"],
                             cfg["beam_top"][f - 1], cfg["beam_bot"][f - 1], sc)
        f3._fiber_section(40 + f, cfg["beam_b"], cfg["beam_h"], cfg["beam_cover"],
                          cfg["beam_tie"], bars)
        ops.beamIntegration("Lobatto", 40 + f, 40 + f, 5)
        for bi in range(2):
            ops.element("forceBeamColumn", 1000 + 10 * f + bi, nid(f, bi), nid(f, bi + 1), 2, 40 + f)
    w0 = [DL + 0.25 * 4.0, DL + 0.25 * 4.0, 0.6 * DL + 0.25 * 1.5]
    w = [gravity_scale * wi for wi in w0]
    ops.timeSeries("Linear", 1); ops.pattern("Plain", 1, 1)
    for f in range(1, 4):
        for bi in range(2):
            ops.eleLoad("-ele", 1000 + 10 * f + bi, "-type", "-beamUniform", -w[f - 1])
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-8, 10); ops.algorithm("Newton")
    ops.integrator("LoadControl", 0.1); ops.analysis("Static")
    if ops.analyze(10) != 0:
        return []
    ops.loadConst("-time", 0.0)
    W = [wi * 2 * L for wi in w0]
    hc = [hs[0], hs[0] + hs[1], H]
    wh = [W[i] * hc[i] for i in range(3)]
    Fi = [x / sum(wh) for x in wh]
    ops.timeSeries("Linear", 2); ops.pattern("Plain", 2, 2)
    for f in range(1, 4):
        for c in range(3):
            ops.load(nid(f, c), Fi[f - 1] / 3.0, 0.0, 0.0)
    ops.wipeAnalysis()
    ops.constraints("Transformation"); ops.numberer("RCM"); ops.system("BandGeneral")
    ops.test("NormDispIncr", 1e-5, 100); ops.algorithm("Newton")
    ops.integrator("DisplacementControl", nid(3, 0), 1, dU)
    ops.analysis("Static")
    out = [(0.0, 0.0)]
    for _ in range(steps):
        if ops.analyze(1) != 0:
            break
        ops.reactions()
        out.append((ops.nodeDisp(nid(3, 0), 1) / H * 100,
                    -sum(ops.nodeReaction(nid(0, c), 1) for c in range(3))))
    return out


print()
print("1d. WHERE THE RESIDUAL LIVES  (same load pattern throughout)")
print(f"{'frame':<6}{'solver':>8}{'g0 P0':>8}{'g1 P0':>8}{'g1 PD=K0':>10}   gravity   P-Delta")
for name, p in MEAN.items():
    H = sum(FR[name]["h"])
    cols, beams = frame_sections(name, p["fc"], p["k_conf"])
    k = lateral_stiffness(FR[name]["h"], cols, beams, Fi=fi_pattern(name))

    def tangent(g, pd):
        r = opensees_stiffness(name, p["fc"], p["fy"], DL0, p["k_conf"],
                               dU=1e-5, steps=2, gravity_scale=g, pdelta=pd)
        return r[1][1] / (r[1][0] / 100 * H) if len(r) > 1 else np.nan

    g0, g1p0, g1pd = tangent(0, False), tangent(1, False), tangent(1, True)
    print(f"{name:<6}{k:>8.0f}{g0:>8.0f}{g1p0:>8.0f}{g1pd:>10.0f}"
          f"{100*(g1p0/g0-1):>+10.1f}%{100*(g1pd/g1p0-1):>+9.1f}%")

print()
print("=" * 74)
print("2. SEISMIC WEIGHT  (hand sum of the load pattern)")
print("=" * 74)
for name in MEAN:
    hs = FR[name]["h"]
    DL = 25.0
    w = [DL + 0.25 * LL, DL + 0.25 * LL, 0.6 * DL + 0.25 * 1.5]
    W = [wi * 2 * BAY for wi in w]
    print(f"{name}: floor loads {w[0]:.1f} / {w[1]:.1f} / {w[2]:.1f} kN/m"
          f"  ->  Wt = {sum(W):.1f} kN")

print()
print("=" * 74)
print("3. CROSS-CHECK AGAINST OPENSEES AT MEAN INPUTS")
print("=" * 74)
print(f"{'frame':<6}{'K0':>10}{'V1':>10}{'V2':>10}{'Wt':>10}{'end drift':>11}")
for name, p in MEAN.items():
    r = run_frame3(name, p["fc"], p["fy"], 25.0, k_conf=p["k_conf"])
    print(f"{name:<6}{r['K0']:>10.1f}{r['V1']:>10.2f}{r['V2']:>10.2f}"
          f"{r['Wt']:>10.1f}{r['end_drift']:>10.2f}%")
