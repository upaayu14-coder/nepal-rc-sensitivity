"""frame_model.py - OpenSeesPy portal-frame models for NBC 205:2012 (A) and NBC 205:1994 (B)."""
import os, time
import numpy as np
import pandas as pd
import openseespy.opensees as ops
from scipy import stats

A16, A12 = 2.011e-4, 1.131e-4                     # one 16 mm / 12 mm bar, m^2
FRAMES = {'A': dict(L=4.0, H=2.75, scale=415/500),   # Fe500 with area scaled by 415/500 (NBC 205:2012)
          'B': dict(L=4.0, H=3.2,  scale=1.0)}       # Fe415, full areas (NBC 205:1994)
SCENARIOS = {'A': dict(frame='A', fc=(15.7, 0.24), fy=(554.0, 0.047)),   # (mean MPa, CoV)
             'B': dict(frame='B', fc=(12.0, 0.30), fy=(460.0, 0.06))}
PROBLEM = {'num_vars': 6, 'names': ['fc', 'fy', 'DL', 'k_conf', 'b_hard', 'cover'],
           'bounds': [[0, 1]] * 6}


def lognorm_ppf(u, mean, cov):
    s = np.sqrt(np.log(1 + cov**2))
    return stats.lognorm.ppf(u, s=s, scale=mean / np.sqrt(1 + cov**2))


def _column(frame, cover, scale):
    tie = 0.008
    if frame == 'A':
        b = h = 0.30
        yc = h/2 - (cover + tie + 0.008)          # 16 mm bars at corners
        ym = h/2 - (cover + tie + 0.006)          # 12 mm bars at mid-face
        bars = [(yc, yc, A16), (yc, -yc, A16), (-yc, yc, A16), (-yc, -yc, A16),
                (ym, 0, A12), (-ym, 0, A12), (0, ym, A12), (0, -ym, A12)]
    else:
        b = h = 0.27
        yc = h/2 - (cover + tie + 0.008)
        bars = [(yc, yc, A16), (yc, -yc, A16), (-yc, yc, A16), (-yc, -yc, A16)]
    return b, h, tie, [(y, z, a*scale) for y, z, a in bars]


def _beam(frame, scale):
    if frame == 'A':
        b, h, cover, tie = 0.23, 0.355, 0.025, 0.008
        yt = h/2 - (cover + tie + 0.008)
        zz = b/2 - (cover + tie + 0.008)
        bars = [(yt, z, A16) for z in (-zz, 0.0, zz)] + [(-yt, z, A16) for z in (-zz, 0.0, zz)]
    else:
        b, h, cover, tie = 0.23, 0.325, 0.025, 0.006
        yt = h/2 - 0.039
        bars = [(yt, -0.076, A16), (yt, -0.0253, A12), (yt, 0.0253, A12), (yt, 0.076, A16),
                (-yt, -0.076, A16), (-yt, 0.076, A16)]
    return b, h, cover, tie, [(y, z, a*scale) for y, z, a in bars]


def _fiber_section(tag, b, h, cover, tie, bars):
    y1, z1 = h/2, b/2
    cc = cover + tie/2
    ops.section('Fiber', tag)
    ops.patch('rect', 2, 10, 10, -y1+cc, -z1+cc, y1-cc, z1-cc)
    ops.patch('rect', 1, 10, 2, -y1, z1-cc, y1, z1)
    ops.patch('rect', 1, 10, 2, -y1, -z1, y1, -z1+cc)
    ops.patch('rect', 1, 2, 10, -y1, -z1+cc, -y1+cc, z1-cc)
    ops.patch('rect', 1, 2, 10, y1-cc, -z1+cc, y1, z1-cc)
    for y, z, a in bars:
        ops.fiber(y, z, a, 3)


def _res(reason, end_drift=np.nan, post_bad=0, end_ratio=np.nan, K0=np.nan, V1=np.nan, V2=np.nan):
    return dict(K0=K0, V1=V1, V2=V2, end_drift=end_drift,
                reason=reason, post_bad=post_bad, end_ratio=end_ratio)


def run_frame(frame, fc_cyl, fy, DL, k_conf=1.25, b_hard=0.01, eps_c0=0.002, cover=0.04,
              LL=4.0, max_drift=0.04, dU=0.001, area_scale=None):
    """fc_cyl, fy in MPa; DL, LL in kN/m; cover in m (column cover only)."""
    cfg = FRAMES[frame]
    L, H = cfg['L'], cfg['H']
    scale = cfg['scale'] if area_scale is None else area_scale
    ops.wipe()
    ops.model('basic', '-ndm', 2, '-ndf', 3)
    ops.node(1, 0, 0); ops.node(2, L, 0); ops.node(3, 0, H); ops.node(4, L, H)
    ops.fix(1, 1, 1, 1); ops.fix(2, 1, 1, 1)
    ops.uniaxialMaterial('Concrete01', 1, -fc_cyl*1e3, -eps_c0, -0.2*fc_cyl*1e3, -0.006)
    ops.uniaxialMaterial('Concrete01', 2, -k_conf*fc_cyl*1e3, -1.5*eps_c0,
                         -0.8*k_conf*fc_cyl*1e3, -0.012)
    ops.uniaxialMaterial('Steel01', 3, fy*1e3, 2.0e8, b_hard)
    b, h, tie, cbars = _column(frame, cover, scale)
    _fiber_section(1, b, h, cover, tie, cbars)
    bb, bh, bcov, btie, bbars = _beam(frame, scale)
    _fiber_section(2, bb, bh, bcov, btie, bbars)
    ops.geomTransf('PDelta', 1); ops.geomTransf('Linear', 2)
    ops.beamIntegration('Lobatto', 1, 1, 5); ops.beamIntegration('Lobatto', 2, 2, 5)
    ops.element('forceBeamColumn', 1, 1, 3, 1, 1)
    ops.element('forceBeamColumn', 2, 2, 4, 1, 1)
    ops.element('forceBeamColumn', 3, 3, 4, 2, 2)
    ops.timeSeries('Linear', 1); ops.pattern('Plain', 1, 1)
    ops.eleLoad('-ele', 3, '-type', '-beamUniform', -(DL + 0.25*LL))
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-8, 10); ops.algorithm('Newton')
    ops.integrator('LoadControl', 0.1); ops.analysis('Static')
    if ops.analyze(10) != 0:
        return _res(5)
    ops.loadConst('-time', 0.0)
    ops.timeSeries('Linear', 2); ops.pattern('Plain', 2, 2)
    ops.load(3, 0.5, 0, 0); ops.load(4, 0.5, 0, 0)
    ops.wipeAnalysis()
    ops.constraints('Plain'); ops.numberer('RCM'); ops.system('BandGeneral')
    ops.test('NormDispIncr', 1e-5, 100); ops.algorithm('Newton')
    ops.integrator('DisplacementControl', 3, 1, dU)
    ops.analysis('Static')
    drift, shear = [0.0], [0.0]
    for _ in range(int(max_drift*H/dU)):
        ok = ops.analyze(1)
        if ok != 0:
            ops.integrator('DisplacementControl', 3, 1, dU/10)
            ops.algorithm('KrylovNewton')
            ok = ops.analyze(1)
            ops.integrator('DisplacementControl', 3, 1, dU)
            ops.algorithm('Newton')
        if ok != 0:
            break
        ops.reactions()
        drift.append(ops.nodeDisp(3, 1)/H*100)
        shear.append(-(ops.nodeReaction(1, 1) + ops.nodeReaction(2, 1)))
    drift, shear = np.array(drift), np.array(shear)
    end_ratio = shear[-1]/shear.max() if shear.max() > 0 else np.nan
    if drift[-1] < 2.0:
        return _res(4, drift[-1], 0, end_ratio)
    k = int(np.argmax(drift >= 2.0)) + 1          # curve up to the first point at or beyond 2%
    d, s = drift[:k], shear[:k]
    post = shear[k-1:]
    post_bad = int(np.any(post[1:] <= 0) or np.any(np.diff(post) < -0.2*shear.max()))
    if len(s) < 4 or np.any(s[1:] <= 0):
        return _res(1, drift[-1], post_bad, end_ratio)
    if np.any(np.diff(d) <= 0):
        return _res(2, drift[-1], post_bad, end_ratio)
    if np.any(np.diff(s) < -0.2*s.max()):
        return _res(3, drift[-1], post_bad, end_ratio)
    return _res(0, drift[-1], post_bad, end_ratio,
                K0=np.interp(0.05, d, s)/(0.05/100*H),
                V1=np.interp(1.0, d, s), V2=np.interp(2.0, d, s))


def run_frame_safe(frame, *args, **kw):
    r = run_frame(frame, *args, **kw)
    r['retried'] = 0
    if r['reason'] != 0:                           # retry once with a finer step
        kw2 = dict(kw); kw2['dU'] = 0.0005
        r = run_frame(frame, *args, **kw2)
        r['retried'] = 1
    return r


def make_inputs(U, fc, fy, cover_sd=8.0):
    """U in [0,1]^6 -> physical inputs. fc, fy = (mean MPa, CoV). Cover: truncated normal, mean 40 mm."""
    U = np.clip(U, 1e-6, 1 - 1e-6)
    cov_mm = stats.truncnorm.ppf(U[:, 5], (20-40)/cover_sd, (60-40)/cover_sd, loc=40, scale=cover_sd)
    return dict(fc=lognorm_ppf(U[:, 0], *fc), fy=lognorm_ppf(U[:, 1], *fy),
                DL=stats.norm.ppf(U[:, 2], 25.0, 2.5),
                k_conf=np.clip(stats.norm.ppf(U[:, 3], 1.25, 0.125), 1.0, None),
                b_hard=0.005 + 0.015*U[:, 4], cover=cov_mm/1000.0)


def run_sobol(scenario, N=1024, fc=None, fy=None, cover_sd=8.0, tag=None):
    from SALib.analyze import sobol
    try:
        from SALib.sample import sobol as sobol_sample
    except ImportError:
        from SALib.sample import saltelli as sobol_sample
    try:
        ops.logFile('opensees_log.txt', '-noEcho')
    except Exception:
        pass
    cfg = SCENARIOS[scenario]
    fc, fy, tag = fc or cfg['fc'], fy or cfg['fy'], tag or scenario
    U = sobol_sample.sample(PROBLEM, N, calc_second_order=False)
    X = make_inputs(U, fc, fy, cover_sd)
    print(f"{tag}: {len(U)} runs, fc={fc}, fy={fy}, cover SD={cover_sd} mm")
    out, t0 = [], time.time()
    for i in range(len(U)):
        out.append(run_frame_safe(cfg['frame'], X['fc'][i], X['fy'][i], X['DL'][i],
                                  k_conf=X['k_conf'][i], b_hard=X['b_hard'][i], cover=X['cover'][i]))
        if (i + 1) % 2000 == 0:
            print(f"  {i+1}/{len(U)} done, {time.time()-t0:.0f} s")
    df = pd.DataFrame(out)
    for key, v in X.items():
        df[key] = v
    os.makedirs('data', exist_ok=True)
    df.to_csv(f'data/sobol_{tag}_N{N}_samples.csv', index=False)
    print("  reason codes:", df['reason'].value_counts().sort_index().to_dict(),
          "| retried:", int(df['retried'].sum()))
    rows = []
    for name in ['K0', 'V1', 'V2']:
        Y = df[name].values.astype(float)
        Y = np.where(np.isnan(Y), np.nanmean(Y), Y)
        Si = sobol.analyze(PROBLEM, Y, calc_second_order=False, print_to_console=False)
        for j, v in enumerate(PROBLEM['names']):
            rows.append(dict(output=name, input=v, S1=Si['S1'][j], S1_conf=Si['S1_conf'][j],
                             ST=Si['ST'][j], ST_conf=Si['ST_conf'][j]))
    res = pd.DataFrame(rows).round(3)
    res.to_csv(f'data/sobol_{tag}_N{N}_indices.csv', index=False)
    return df, res
