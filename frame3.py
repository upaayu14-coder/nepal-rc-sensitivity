"""frame3.py - two-bay, three-storey OpenSeesPy frames: NBC 205:2012 (A) and NBC 205:1994 (B).

ASSUMPTIONS TO VERIFY AGAINST THE PRINTED CODE TABLES (see FR below):
  A: columns 300x300, 4-16 + 4-12 in all storeys; beam steel read from NBC 205:2012 Fig 7.2 (span 4.0-4.5 m)
  B: columns 270 (storey 1) / 230 (storeys 2, 3); bars from NBC 205:1994 Table 7.3 reading; beams 230x325
  Storey height for B (3.2 m in all storeys), roof dead load (0.6 x floor) and roof live load (1.5 kN/m) are assumptions.
"""
import os, time
import numpy as np
import pandas as pd
import openseespy.opensees as ops
from frame_model import lognorm_ppf, _fiber_section, make_inputs

BAY = 4.5                                   # m, two bays
FR = {
    'A': dict(h=[2.75, 2.75, 2.75], scale=415/500, Cd=0.09,
              col_b=[0.30, 0.30, 0.30],
              col_ext=[(16, 12)] * 3, col_int=[(16, 12)] * 3, col_tie=0.008,
              beam_b=0.23, beam_h=0.355, beam_cover=0.025, beam_tie=0.008,
              beam_top=[[16, 16, 16], [12] * 5, [12] * 3],      # floors 1, 2, roof (support section)
              beam_bot=[[16, 16], [12] * 3, [12] * 2]),
    'B': dict(h=[3.2, 3.2, 3.2], scale=1.0, Cd=0.08,
              col_b=[0.27, 0.23, 0.23],
              col_ext=[(16, None), (16, None), (12, None)],      # (corner dia, mid-face dia) in mm
              col_int=[(12, 12), (12, 12), (12, None)], col_tie=0.008,
              beam_b=0.23, beam_h=0.325, beam_cover=0.025, beam_tie=0.006,
              beam_top=[[16, 12, 12, 12, 16], [16, 16, 16], [12] * 3],
              beam_bot=[[16, 16], [16, 16], [12, 12]]),
}
SCEN3 = {'A': dict(frame='A', fc=(15.7, 0.24), fy=(554.0, 0.047)),
         'B': dict(frame='B', fc=(12.0, 0.30), fy=(460.0, 0.06))}
PROBLEM = {'num_vars': 6, 'names': ['fc', 'fy', 'DL', 'k_conf', 'b_hard', 'cover'],
           'bounds': [[0, 1]] * 6}
OUTPUTS = ['K0', 'V1', 'V2', 'ISD2']


def _area(d_mm):
    return np.pi * (d_mm / 1000.0) ** 2 / 4


def _col_bars(b, cover, tie, spec, scale):
    dc, dm = spec
    bars = []
    if dc:
        y = b/2 - (cover + tie + dc/2000.0)
        bars += [(y, y, _area(dc)), (y, -y, _area(dc)), (-y, y, _area(dc)), (-y, -y, _area(dc))]
    if dm:
        y = b/2 - (cover + tie + dm/2000.0)
        bars += [(y, 0.0, _area(dm)), (-y, 0.0, _area(dm)), (0.0, y, _area(dm)), (0.0, -y, _area(dm))]
    return [(y, z, a*scale) for y, z, a in bars]


def _beam_bars(b, h, cover, tie, top, bot, scale):
    bars = []
    for row, sign in ((top, 1), (bot, -1)):
        zz = b/2 - (cover + tie + max(row)/2000.0)
        zs = np.linspace(-zz, zz, len(row)) if len(row) > 1 else [0.0]
        for d, z in zip(row, zs):
            y = sign * (h/2 - (cover + tie + d/2000.0))
            bars.append((y, float(z), _area(d)*scale))
    return bars


def _res(reason, **kw):
    r = dict(K0=np.nan, V1=np.nan, V2=np.nan, ISD2=np.nan, ISDstorey=np.nan, Vpeak=np.nan,
             Wt=np.nan, end_drift=np.nan, reason=reason, post_bad=0, V_end=np.nan, ISD_end=np.nan)
    r.update(kw)
    return r


def run_frame3(frame, fc_cyl, fy, DL, k_conf=1.25, b_hard=0.01, eps_c0=0.002, cover=0.04,
               LL=4.0, max_drift=0.025, dU=0.0025):
    """fc_cyl, fy in MPa; DL, LL in kN/m; cover in m (column cover). dU: roof displacement step (m)."""
    cfg = FR[frame]
    hs = cfg['h']; H = sum(hs); L = BAY; sc = cfg['scale']
    ys = [0.0, hs[0], hs[0] + hs[1], H]
    nid = lambda f, c: 10*f + c + 1
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    for f in range(4):
        for c in range(3):
            ops.node(nid(f, c), c*L, ys[f])
    for c in range(3):
        ops.fix(nid(0, c), 1, 1, 1)
    for f in range(1, 4):                                  # rigid floor diaphragm (horizontal)
        for c in (1, 2):
            ops.equalDOF(nid(f, 0), nid(f, c), 1)
    ops.uniaxialMaterial('Concrete01', 1, -fc_cyl*1e3, -eps_c0, -0.2*fc_cyl*1e3, -0.006)
    ops.uniaxialMaterial('Concrete01', 2, -k_conf*fc_cyl*1e3, -1.5*eps_c0,
                         -0.8*k_conf*fc_cyl*1e3, -0.012)
    ops.uniaxialMaterial('Steel01', 3, fy*1e3, 2.0e8, b_hard)
    ops.geomTransf('PDelta', 1); ops.geomTransf('Linear', 2)
    for s in range(1, 4):
        b = cfg['col_b'][s-1]
        for k, spec in ((1, cfg['col_ext'][s-1]), (2, cfg['col_int'][s-1])):
            _fiber_section(10*s + k, b, b, cover, cfg['col_tie'], _col_bars(b, cover, cfg['col_tie'], spec, sc))
            ops.beamIntegration('Lobatto', 10*s + k, 10*s + k, 5)
        for c in range(3):
            tag = 10*s + (2 if c == 1 else 1)
            ops.element('forceBeamColumn', 100*s + c + 1, nid(s-1, c), nid(s, c), 1, tag)
    for f in range(1, 4):
        bars = _beam_bars(cfg['beam_b'], cfg['beam_h'], cfg['beam_cover'], cfg['beam_tie'],
                          cfg['beam_top'][f-1], cfg['beam_bot'][f-1], sc)
        _fiber_section(40 + f, cfg['beam_b'], cfg['beam_h'], cfg['beam_cover'], cfg['beam_tie'], bars)
        ops.beamIntegration('Lobatto', 40 + f, 40 + f, 5)
        for bi in range(2):
            ops.element('forceBeamColumn', 1000 + 10*f + bi, nid(f, bi), nid(f, bi+1), 2, 40 + f)
    # gravity: dead + 25% live (roof assumptions: 0.6 DL, LL 1.5 kN/m)
    w = [DL + 0.25*LL, DL + 0.25*LL, 0.6*DL + 0.25*1.5]
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
    for f in range(1, 4):
        for bi in range(2):
            ops.eleLoad('-ele', 1000 + 10*f + bi, '-type', '-beamUniform', -w[f-1])
    ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 10); ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1); ops.analysis('Static')
    if ops.analyze(10) != 0:
        return _res(5)
    ops.loadConst('-time', 0.0)
    W = [wi * 2 * L for wi in w]
    hc = [hs[0], hs[0] + hs[1], H]
    wh = [W[i] * hc[i] for i in range(3)]
    Fi = [x / sum(wh) for x in wh]                         # NBC 205: Fi proportional to Wi*hi
    ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2)
    for f in range(1, 4):
        for c in range(3):
            ops.load(nid(f, c), Fi[f-1]/3.0, 0.0, 0.0)
    ops.wipeAnalysis()
    ops.constraints('Transformation'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-5, 100); ops.algorithm('Newton')
    ops.integrator('DisplacementControl', nid(3, 0), 1, dU)
    ops.analysis('Static')
    drift, shear, isd = [0.0], [0.0], [[0.0, 0.0, 0.0]]
    for _ in range(int(max_drift*H/dU)):
        ok = ops.analyze(1)
        if ok != 0:
            ops.integrator('DisplacementControl', nid(3, 0), 1, dU/10)
            ops.algorithm('KrylovNewton')
            ok = ops.analyze(1)
            ops.integrator('DisplacementControl', nid(3, 0), 1, dU)
            ops.algorithm('Newton')
        if ok != 0:
            break
        ops.reactions()
        u = [ops.nodeDisp(nid(f, 0), 1) for f in range(4)]
        drift.append(u[3]/H*100)
        shear.append(-sum(ops.nodeReaction(nid(0, c), 1) for c in range(3)))
        isd.append([(u[s+1]-u[s])/hs[s]*100 for s in range(3)])
    drift, shear, isd = np.array(drift), np.array(shear), np.array(isd)
    Wt = float(sum(W))
    if drift[-1] < 2.0:                                    # stopped before 2% roof drift
        K0 = np.interp(0.05, drift, shear)/(0.05/100*H) if drift[-1] >= 0.05 else np.nan
        V1 = np.interp(1.0, drift, shear) if drift[-1] >= 1.0 else np.nan
        return _res(4, end_drift=drift[-1], Wt=Wt, Vpeak=shear.max(), V_end=shear[-1],
                    ISD_end=float(isd[-1].max()), K0=K0, V1=V1)
    k = int(np.argmax(drift >= 2.0)) + 1
    d, s = drift[:k], shear[:k]
    post = shear[k-1:]
    post_bad = int(np.any(post[1:] <= 0) or np.any(np.diff(post) < -0.2*shear.max()))
    base = dict(end_drift=drift[-1], post_bad=post_bad, Wt=Wt, Vpeak=shear.max())
    if len(s) < 4 or np.any(s[1:] <= 0):
        return _res(1, **base)
    if np.any(np.diff(d) <= 0):
        return _res(2, **base)
    if np.any(np.diff(s) < -0.2*s.max()):
        return _res(3, **base)
    isd2 = [np.interp(2.0, d, isd[:k, j]) for j in range(3)]
    return _res(0, K0=np.interp(0.05, d, s)/(0.05/100*H), V1=np.interp(1.0, d, s), V2=np.interp(2.0, d, s),
                ISD2=max(isd2), ISDstorey=int(np.argmax(isd2)) + 1, **base)


def run_frame3_safe(frame, *args, **kw):
    """Retry with smaller displacement steps (1, 1/2, 1/4, 1/10 of dU) until the run is valid."""
    dU0 = kw.pop('dU', 0.0025)
    r = None
    for n, f in enumerate((1.0, 0.5, 0.25, 0.1)):
        r = run_frame3(frame, *args, dU=dU0*f, **kw)
        if r['reason'] == 0:
            break
    r['retried'] = n                                       # number of retries used (0 to 3)
    return r


def run_sobol3(scenario, N=256, fc=None, fy=None, cover_sd=8.0, tag=None):
    from SALib.analyze import sobol
    try:
        from SALib.sample import sobol as sobol_sample
    except ImportError:
        from SALib.sample import saltelli as sobol_sample
    try:
        ops.logFile('opensees_log.txt', '-noEcho')
    except Exception:
        pass
    cfg = SCEN3[scenario]
    fc, fy, tag = fc or cfg['fc'], fy or cfg['fy'], tag or ('3s_' + scenario)
    U = sobol_sample.sample(PROBLEM, N, calc_second_order=False)
    X = make_inputs(U, fc, fy, cover_sd)
    print(f"{tag}: {len(U)} runs, fc={fc}, fy={fy}, cover SD={cover_sd} mm")
    out, t0 = [], time.time()
    for i in range(len(U)):
        out.append(run_frame3_safe(cfg['frame'], X['fc'][i], X['fy'][i], X['DL'][i],
                                   k_conf=X['k_conf'][i], b_hard=X['b_hard'][i], cover=X['cover'][i]))
        if (i + 1) % 500 == 0:
            print(f"  {i+1}/{len(U)} done, {time.time()-t0:.0f} s")
    df = pd.DataFrame(out)
    for key, v in X.items():
        df[key] = v
    m4 = df['reason'] == 4          # could not reach 2% roof drift
    for col in ('V2', 'V1'):        # shear: last converged value
        df.loc[m4 & df[col].isna(), col] = df.loc[m4 & df[col].isna(), 'V_end']
    # inter-storey drift: last converged value scaled up to 2% roof drift (proportional extrapolation)
    df.loc[m4, 'ISD2'] = df.loc[m4, 'ISD_end'] * 2.0 / df.loc[m4, 'end_drift']
    os.makedirs('data', exist_ok=True)
    df.to_csv(f'data/sobol_{tag}_N{N}_samples.csv', index=False)
    print("  reason codes:", df['reason'].value_counts().sort_index().to_dict(),
          "| runs retried:", int((df['retried'] > 0).sum()),
          "| assigned last converged values:", int(m4.sum()))
    rows = []
    for name in OUTPUTS:
        Y = df[name].values.astype(float)
        Y = np.where(np.isnan(Y), np.nanmean(Y), Y)
        Si = sobol.analyze(PROBLEM, Y, calc_second_order=False, print_to_console=False)
        for j, v in enumerate(PROBLEM['names']):
            rows.append(dict(output=name, input=v, S1=Si['S1'][j], S1_conf=Si['S1_conf'][j],
                             ST=Si['ST'][j], ST_conf=Si['ST_conf'][j]))
    res = pd.DataFrame(rows).round(3)
    res.to_csv(f'data/sobol_{tag}_N{N}_indices.csv', index=False)
    return df, res


def recompute(tag, N):
    """Recompute Sobol indices from a saved samples file, applying the current treatment of runs
    that stopped before 2% roof drift (last converged shear; drift scaled to 2% roof drift).
    Writes data/sobol_<tag>_N<N>_indices_final.csv. Needs a samples file written by run_sobol3."""
    from SALib.analyze import sobol
    df = pd.read_csv(f'data/sobol_{tag}_N{N}_samples.csv')
    m4 = df['reason'] == 4
    for col in ('V2', 'V1'):
        df.loc[m4 & df[col].isna(), col] = df.loc[m4 & df[col].isna(), 'V_end']
    df.loc[m4, 'ISD2'] = df.loc[m4, 'ISD_end'] * 2.0 / df.loc[m4, 'end_drift']
    rows = []
    for name in OUTPUTS:
        Y = df[name].values.astype(float)
        Y = np.where(np.isnan(Y), np.nanmean(Y), Y)
        Si = sobol.analyze(PROBLEM, Y, calc_second_order=False, print_to_console=False)
        for j, v in enumerate(PROBLEM['names']):
            rows.append(dict(output=name, input=v, S1=Si['S1'][j], S1_conf=Si['S1_conf'][j],
                             ST=Si['ST'][j], ST_conf=Si['ST_conf'][j]))
    res = pd.DataFrame(rows).round(3)
    res.to_csv(f'data/sobol_{tag}_N{N}_indices_final.csv', index=False)
    return res
