"""Ajoute Caceres (Majadas, Espagne) : parcelles d'arbres d'un meme lieu reunies en un seul site, meteo de Globe-LFMC, images MOD09A1. Memes regles que les autres sites."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import collections, gzip, json, zipfile
D = os.path.join(ICI, "donnees_derivees"); M = pd.read_csv(os.path.join(D, "mediterranee_modis_sans_caceres.csv.gz"), parse_dates=["date"]); M = M[~M.site.astype(str).str.startswith("Majadas")]
g = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name="LFMC data"); g.columns = [str(c).strip() for c in g.columns]; g = g[(g["Country"].astype(str).str.strip() == "Spain") & g["State/Region"].astype(str).str.contains("ceres") & g["Species functional type"].isin(["Tree", "Shrub"])]
g = g.rename(columns={"Latitude (WGS84, EPSG:4326)": "lat", "Longitude (WGS84, EPSG:4326)": "lon", "Sampling date (YYYYMMDD)": "date", "LFMC value (%)": "y", "Elevation (m.a.s.l)": "elev"}); g["date"] = pd.to_datetime(g.date.astype(str).str[:10]); MET = [c for c in M if c.startswith(("Precip", "2m ", "Vapour", "10m"))]
e = g.groupby("date", as_index=False).agg({**{c: "mean" for c in MET}, "y": "mean", "elev": "mean", "lat": "size"}).rename(columns={"lat": "parcelles"}); print("dates", len(e), "parcelles par date", e.parcelles.median(), "secs", int((e.y < 79).sum())); e["lat"], e["lon"] = 39.9405, -5.7745; e["elev"] = e.elev.fillna(M[M.country == "Spain"].elev.median() if e.elev.isna().all() else e.elev.mean())
B = ["b%02d" % i for i in range(1, 8)]; IN = np.array([r * 5 + c for r in (1, 2, 3) for c in (1, 2, 3)]); C = {}; z = zipfile.ZipFile(os.path.join(RAW, "modis_caceres_resultats.zip"))
for n in z.namelist():
    if not n.endswith(".json.gz"): continue
    by = collections.defaultdict(dict)
    for x in json.loads(gzip.decompress(z.read(n)))["subset"]: by[x["calendar_date"]][x["band"].replace("sur_refl_", "")] = np.array(x["data"], float)
    for day, b in by.items():
        if not all(k in b for k in B + ["state_500m"]) or len(b["b01"]) != 25: continue
        st = b["state_500m"].astype(int); R = np.stack([b[k] for k in B]) / 1e4; C[pd.Timestamp(day)] = (R, ((st & 3) == 0) & ((st >> 2 & 1) == 0) & ((st >> 10 & 1) == 0) & ((st >> 12 & 1) == 0) & ((R > 0) & (R < 1)).all(0))
def ix(m): b1, b2, b3, b4, b5, b6, b7 = m; return dict(zip(B, m)) | dict(ndvi=(b2 - b1) / (b2 + b1), ndwi=(b2 - b5) / (b2 + b5), ndii6=(b2 - b6) / (b2 + b6), ndii7=(b2 - b7) / (b2 + b7), vari=(b4 - b1) / (b4 + b1 - b3), evi=2.5 * (b2 - b1) / (b2 + 6 * b1 - 7.5 * b3 + 1))
def summ(k):
    if k not in C: return None
    R, ok = C[k]; i = IN[ok[IN]]; return ix(R[:, i].mean(1)) if len(i) >= 3 else None
L = []
for d in e.date:
    c = pd.Timestamp(d.year, 1, 1) + pd.Timedelta(days=(d.dayofyear - 1) // 8 * 8); q, pv = c, []
    for _ in range(2): q = q - pd.Timedelta(days=8) if q.dayofyear > 1 else pd.Timestamp(q.year - 1, 1, 1) + pd.Timedelta(days=360); pv.append(summ(q))
    a = summ(c); pv = [x for x in pv if x]; o = dict(have=c in C, lag=0)
    if a is None and pv: a = pv[0]; o["lag"] = 1
    if a: o.update({"m_" + k: v for k, v in a.items()}); o.update({"d_" + k: a[k] - np.mean([x[k] for x in pv]) for k in ("ndvi", "ndwi", "ndii6", "ndii7", "vari")} if pv else {})
    L.append(o)
e = pd.concat([e, pd.DataFrame(L)], axis=1); e = e[e.m_ndvi.notna()].copy(); j = e.date.dt.dayofyear * 2 * np.pi / 365.25; e["doy_s"], e["doy_c"] = np.sin(j), np.cos(j); e["country"], e["site"], e["type"], e["is_Tree"], e["is_Shrub"], e["year"] = "Spain", "Majadas (Caceres)", "Tree", 1, 0, e.date.dt.year
print("dates avec image claire", len(e), "NDVI", e.m_ndvi.describe().round(2).to_dict(), "correlation y et ndii7 %.2f" % e.y.corr(e.m_ndii7, method="spearman")); pd.concat([M, e[[c for c in M if c in e]]]).to_csv(os.path.join(D, "mediterranee_modis.csv.gz"), index=False)
