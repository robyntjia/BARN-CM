"""Independent Python recomputation of key BARN-CM results, for comparison with R.

Run from the repository folder after knitting the Rmd (or with the shipped outputs):

    python python/compare_with_R.py

Needs: numpy, pandas, openpyxl, rdata  (pip install numpy pandas openpyxl rdata)
"""
import hashlib
import io
import sys
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd
import rdata

ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
OUT = ROOT / "BARN-CM_outputs"
PREM_ARCHIVE = ROOT / "pcbi.1005697.s002.zip"
PREM_CLEAN = ROOT / "MUestimates_Indonesia_clean.xlsx"
SETTINGS = ["home", "work", "school", "other_locations"]
BASELINES = {
    "B0: none (R1 analysis)":                 dict(home=1, work=1.0, school=1.0, other=1.0),
    "B1: schools closed":                     dict(home=1, work=1.0, school=0.1, other=1.0),
    "B2: schools closed, work and other 70%": dict(home=1, work=0.7, school=0.1, other=0.7),
    "B3: schools closed, work and other 50%": dict(home=1, work=0.5, school=0.1, other=0.5),
}
results = []


def check(name, value, ok):
    results.append((name, value, ok))
    print(f"{'PASS' if ok else 'FAIL'}  {name}: {value}")


def rho(m):
    return float(np.max(np.linalg.eigvals(m).real))


def reciprocity(m, n):
    t = n[:, None] * m
    return np.abs(t - t.T).sum() / t.sum()


def final_size(k):
    """Complete final size by age, z = 1 - exp(-K z), by Newton's method (0 if rho(K) <= 1)."""
    if rho(k) <= 1:
        return np.zeros(k.shape[0])
    z = np.full(k.shape[0], 0.9)
    for _ in range(200):
        e = np.exp(-k @ z)
        dz = np.linalg.solve(np.eye(len(z)) - e[:, None] * k, z - 1 + e)
        z = z - dz
        if np.max(np.abs(dz)) < 1e-14:
            break
    return np.clip(z, 0, 1)


def read_rds(path):
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return rdata.read_rds(path)


# 1. Prem et al. (2017): archive, file used, setting sums -------------------------------
md5 = hashlib.md5(PREM_ARCHIVE.read_bytes()).hexdigest()
check("MD5 of the Prem archive", md5, md5 == "f5fbd72327806a88943f7a1f39680c11")
zf = zipfile.ZipFile(PREM_ARCHIVE)
prem = {}
for s in ["all_locations"] + SETTINGS:
    inner = [n for n in zf.namelist() if n.endswith(f"MUestimates_{s}_1.xlsx")][0]
    raw = pd.read_excel(io.BytesIO(zf.read(inner)), sheet_name="Indonesia", header=0).to_numpy(float)
    used = pd.read_excel(PREM_CLEAN, sheet_name=f"MUestimates_{s}", header=None)
    used = used.apply(pd.to_numeric, errors="coerce").to_numpy(float)
    if np.isnan(used[0]).any():
        used = used[1:]
    if used.shape[1] == 17:
        used = used[:, 1:]
    prem[s] = raw
    check(f"Prem {s}: file used equals archive sheet 'Indonesia'", f"max |diff| {np.abs(raw - used).max():.1e}",
          np.abs(raw - used).max() < 1e-12)
d = np.abs(sum(prem[s] for s in SETTINGS) - prem["all_locations"]).max()
check("Prem settings sum to all locations", f"max |diff| {d:.1e}", d < 1e-10)

# 2. conmat matrices, population, orientation -------------------------------------------
xg = pd.ExcelFile(OUT / "data" / "conmat_Indonesia_2020_generated.xlsx")
conm = {s.replace("MUestimates_", ""): pd.read_excel(xg, sheet_name=s, header=None).to_numpy(float)
        for s in xg.sheet_names}
d = np.abs(sum(conm[s] for s in SETTINGS) - conm["all_locations"]).max()
check("conmat settings sum to all locations", f"max |diff| {d:.1e}", d < 1e-8)
pop = pd.read_csv(OUT / "tables" / "D_population_2020.csv")
N = pop["population"].to_numpy(float)
check("Population total 2020", f"{N.sum():,.0f}", round(N.sum()) == 272890093)
for src, mats in [("Prem", prem), ("conmat", conm)]:
    for s, m in mats.items():
        a, b = reciprocity(m, N), reciprocity(m.T, N)
        check(f"Orientation {src} {s}: reciprocity error as used < transposed", f"{a:.3f} vs {b:.3f}", a < b)

# 3. Layer 1 summary ---------------------------------------------------------------------
Cp, Cc = prem["all_locations"], conm["all_locations"]
l1 = pd.read_csv(OUT / "tables" / "L1_matrix_summary.csv").set_index("matrix")
for nm, m in [("Prem 2017", Cp), ("conmat", Cc)]:
    py = [(m.sum(1) * N).sum() / N.sum(), rho(m), np.trace(m), np.linalg.norm(m), reciprocity(m, N)]
    r = l1.loc[nm, ["mean_contacts_per_person", "dominant_eigenvalue", "trace", "frobenius_norm", "reciprocity_error"]]
    d = np.max(np.abs(np.array(py) - r.to_numpy(float)))
    check(f"Layer 1 summary, {nm}", f"max |Python - R| {d:.1e}", d < 1e-3)
sc = pd.read_csv(OUT / "tables" / "L1_scale_vs_structure.csv").set_index("quantity")["value"]
fro = np.linalg.norm(Cc / rho(Cc) - Cp / rho(Cp)) / np.linalg.norm(Cp / rho(Cp))
check("Structural difference after rescaling", f"{fro:.4f} (R {sc.iloc[2]})", abs(fro - sc.iloc[2]) < 1e-3)

# 4. Weekly case series --------------------------------------------------------------------
cv = read_rds(OUT / "data" / "covid19_IDN_level1.rds")
cv["date"] = pd.Timestamp("1970-01-01") + pd.to_timedelta(cv["date"].astype(float), unit="D")
c = cv[["date", "confirmed"]].dropna().sort_values("date")
c["new"] = c["confirmed"].astype(float).diff()
c = c[c["new"].notna() & (c["new"] >= 0)]
fw = c[(c["date"] >= "2020-03-02") & (c["date"] <= "2021-01-31")].copy()
fw["week"] = (fw["date"] - fw["date"].min()).dt.days // 7
wk = fw.groupby("week").agg(date=("date", "min"), cases=("new", "sum")).query("cases > 0").head(30)
ref = pd.read_csv(OUT / "data" / "weekly_cases_fit_window.csv")
same = np.array_equal(wk["cases"].round().to_numpy(), ref["cases"].to_numpy())
check("Weekly series rebuilt from the raw download", f"{int(wk['cases'].sum()):,} cases, from {wk['date'].min().date()}",
      same and int(wk["cases"].sum()) == 278720)

# 5. Layer 4, baseline B0: Re and final size for every posterior draw ----------------------
port = pd.read_csv(OUT / "tables" / "L4_portfolios.csv").set_index("portfolio_id")
nb = read_rds(OUT / "intermediate" / "npi_base_draws.rds")
draws = nb[["draw", "pi", "R0"]].drop_duplicates().sort_values("draw")
yidx, Ny = slice(1, 4), N[1:4]
P = {"home": prem["home"], "work": prem["work"], "school": prem["school"], "other": prem["other_locations"]}
Cn = {"home": conm["home"], "work": conm["work"], "school": conm["school"], "other": conm["other_locations"]}
rows = []
for d_, pi, r0 in draws.itertuples(index=False):
    S = {s: pi * Cn[s] + (1 - pi) * P[s] for s in P}
    rb = rho(sum(S.values()))
    for pid, p in port.iterrows():
        ce = sum(p[s] * S[s] for s in S)
        rows.append((d_, pid, r0 * rho(ce) / rb))
py = pd.DataFrame(rows, columns=["draw", "portfolio_id", "Re_py"]).merge(nb, on=["draw", "portfolio_id"])
d = np.abs(py["Re_py"] - py["Re"]).max()
check(f"Re, {len(draws)} draws x {len(port)} portfolios (B0)", f"max |Python - R| {d:.1e}", d < 1e-8)
sub = nb.drop_duplicates("draw").sample(200, random_state=1)["draw"]
dmax = 0.0
for d_ in sub:
    row = draws[draws["draw"] == d_].iloc[0]
    S = {s: row.pi * Cn[s] + (1 - row.pi) * P[s] for s in P}
    rb = rho(sum(S.values()))
    for pid, p in port.iterrows():
        z = final_size(row.R0 * sum(p[s] * S[s] for s in S) / rb)
        ref_f = nb[(nb["draw"] == d_) & (nb["portfolio_id"] == pid)]["final_size"].iloc[0]
        dmax = max(dmax, abs((z * N).sum() / N.sum() - ref_f))
check("Complete final size, 200 draws x 9 portfolios (B0)", f"max |Python - R| {dmax:.1e}", dmax < 1e-6)

# 6. Baselines B0 to B3: mean Re and Pr(Re < 1) at full compliance --------------------------
tab = pd.read_csv(OUT / "tables" / "R21_table_portfolios_by_baseline.csv")
for bn, mpre in BASELINES.items():
    out = []
    for d_, pi, r0 in draws.itertuples(index=False):
        S = {s: pi * Cn[s] + (1 - pi) * P[s] for s in P}
        rpre = rho(sum(mpre[s] * S[s] for s in S))
        for pid, p in port.iterrows():
            out.append((pid, r0 * rho(sum(p[s] * S[s] for s in S)) / rpre))
    o = pd.DataFrame(out, columns=["portfolio_id", "Re"]).groupby("portfolio_id")["Re"]
    t = tab[tab["baseline"] == bn].set_index("portfolio_id")
    d1 = np.abs(o.mean() - t["mean_Re"]).max()
    d2 = np.abs(o.apply(lambda x: (x < 1).mean()) - t["pr_elim"]).max()
    check(f"{bn.split(':')[0]}: mean Re and Pr(Re<1) by portfolio", f"max |diff| {d1:.1e} and {d2:.1e}",
          d1 < 1e-4 and d2 < 1e-4)

n_fail = sum(not ok for *_, ok in results)
print(f"\n{len(results) - n_fail} of {len(results)} comparisons passed")
sys.exit(1 if n_fail else 0)
