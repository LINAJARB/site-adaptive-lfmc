"""Test fixe a l'avance (plan_de_confirmation.md) : heterogeneite du paysage et couverture des sites de Californie."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import zipfile, gzip, json, collections
from scipy.stats import spearmanr, rankdata
B = ["b%02d" % i for i in range(1, 8)]; H = collections.defaultdict(dict); xy = {}
z = zipfile.ZipFile(os.path.join(RAW, "modis_californie_resultats.zip"))
for n in z.namelist():
    if not n.endswith(".json.gz"): continue
    d = json.loads(gzip.decompress(z.read(n))); s = d["lfmc_site"]["site"]; xy[s] = (d["latitude"], d["longitude"]); by = collections.defaultdict(dict)
    for x in d["subset"]: by[x["calendar_date"]][x["band"].replace("sur_refl_", "")] = np.array(x["data"], float)
    for j, b in by.items():
        if not all(k in b for k in B + ["state_500m"]) or len(b["b01"]) != 25: continue
        st = b["state_500m"].astype(int); R = np.stack([b[k] for k in B]) / 1e4; ok = ((st & 3) == 0) & ((st >> 2 & 1) == 0) & ((st >> 10 & 1) == 0) & ((st >> 12 & 1) == 0) & ((R > 0) & (R < 1)).all(0)
        if ok.sum() >= 10: v = (R[1] - R[0]) / (R[1] + R[0]); H[s][j] = (v[ok].std(), v[ok].mean())
s = pd.DataFrame({k: dict(het=np.median([a[0] for a in v.values()]), ndvi=np.median([a[1] for a in v.values()]), n_images=len(v), lat=xy[k][0], lon=xy[k][1]) for k, v in H.items()}).T
o = pd.read_csv(os.path.join(ICI, "donnees_derivees", "californie_meteo.csv.gz")); o["c"] = ((o.y - o.pred).abs() <= o.h) * 1.; c = o.groupby("sid").agg(c=("c", "mean"), y=("y", "mean")); s = s.join(c, how="inner")
r, p = spearmanr(s.het, s.c); s["bloc"] = np.floor(s.lat).astype(int).astype(str) + "_" + np.floor(s.lon).astype(int).astype(str); ic = ic_blocs(lambda t: spearmanr(t.het, t.c)[0], s)
print("sites", len(s), "| rho", round(r, 3), "p", p, "IC 95 % par blocs", ic.round(3)); print("REGLE rho <= -0.20 et p < 0.05 :", "CONFIRME" if r <= -.2 and p < .05 else "NON CONFIRME")
s["tiers"] = pd.qcut(s.het, 3, labels=["homogene", "moyen", "heterogene"]); T = s.groupby("tiers", observed=True).agg(sites=("c", "size"), het=("het", "median"), couverture=("c", "mean"), part_mal=("c", lambda x: (x < SEUIL).mean())); print(T.round(3).to_string())
rk = s[["het", "c", "ndvi", "y"]].apply(rankdata); res = lambda a: a - np.polyval(np.polyfit(rk.ndvi, a, 1), rk.ndvi); print("hors plan, a ndvi egal : rho", round(np.corrcoef(res(rk.het), res(rk.c))[0, 1], 3))
s.to_csv(os.path.join(RES, "paysage_californie.csv")); T.to_csv(os.path.join(RES, "paysage_californie_tiers.csv"))
