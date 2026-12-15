"""Usage:  python run_sobol3.py A|B N [equal] [sd=<mm>] [dist=A|B]
  python run_sobol3.py A 256            scenario A, N = 256 base samples (N must be a power of 2)
  python run_sobol3.py B 256 equal      scenario B frame and means, but with scenario A's input spreads
  python run_sobol3.py A 256 sd=12      cover standard deviation 12 mm instead of 8 mm
  python run_sobol3.py B 256 dist=A     scenario B frame with the concrete and steel distributions of scenario A
  python run_sobol3.py A 256 dist=B     scenario A frame with the distributions of scenario B
Results go to data/sobol_<tag>_N<N>_samples.csv and ..._indices.csv"""
import sys
import frame3 as f3

USAGE = "Usage: python run_sobol3.py A|B N [equal] [sd=<mm>] [dist=A|B]   (example: python run_sobol3.py B 256 equal)"
if len(sys.argv) < 3 or sys.argv[1] not in ('A', 'B'):
    sys.exit(USAGE)
scenario, N = sys.argv[1], int(sys.argv[2])
fc = fy = None
cover_sd = 8.0
tag = '3s_' + scenario
for a in sys.argv[3:]:
    if a == 'equal' and scenario == 'B':
        fc = (f3.SCEN3['B']['fc'][0], f3.SCEN3['A']['fc'][1])    # B mean, A coefficient of variation
        fy = (f3.SCEN3['B']['fy'][0], f3.SCEN3['A']['fy'][1])
        tag += '_Aspreads'
    elif a.startswith('dist=') and a[5:] in ('A', 'B') and a[5:] != scenario:
        src = a[5:]
        fc, fy = f3.SCEN3[src]['fc'], f3.SCEN3[src]['fy']
        tag += '_' + src + 'dist'
    elif a.startswith('sd='):
        cover_sd = float(a[3:])
        tag += '_sd' + a[3:]
    else:
        sys.exit(USAGE)

df, res = f3.run_sobol3(scenario, N=N, fc=fc, fy=fy, cover_sd=cover_sd, tag=tag)
failed = int(df[f3.OUTPUTS].isna().any(axis=1).sum())
print("runs still invalid after retries (filled with the mean unless stopped before 2% drift):", failed)
print("storey with the largest inter-storey drift:", df['ISDstorey'].value_counts().sort_index().to_dict())
print(res.to_string(index=False))
