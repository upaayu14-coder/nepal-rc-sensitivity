"""Usage:  python run_sobol3.py A 256      (scenario A or B, N base samples; N must be a power of 2)
Results are written to data/sobol_3s_<scenario>_N<N>_samples.csv and ..._indices.csv"""
import sys
import frame3 as f3

if len(sys.argv) != 3 or sys.argv[1] not in ('A', 'B'):
    sys.exit("Usage: python run_sobol3.py A|B N   (example: python run_sobol3.py A 256)")

scenario, N = sys.argv[1], int(sys.argv[2])
df, res = f3.run_sobol3(scenario, N=N)

failed = int(df[f3.OUTPUTS].isna().any(axis=1).sum())
print("failed runs (filled with the mean):", failed)
print("storey with the largest inter-storey drift:", df['ISDstorey'].value_counts().sort_index().to_dict())
print(res.to_string(index=False))
