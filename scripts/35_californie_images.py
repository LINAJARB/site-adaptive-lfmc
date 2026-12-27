"""Californie avec la recette de l'Europe : memes variables, memes modeles, memes blocs. Lit tous les zip raw/modis_californie*.zip."""
import os, sys, glob, json, gzip, zipfile, collections; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
import datetime as dt
S = 79; U = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), parse_dates=["date"], low_memory=False); U = U[(U.zone == "California") & (U.date >= "2000-02-18")]; ll = U.groupby("sid")[["lat", "lon"]].first(); N = ["sid", "date"]
g = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name="LFMC data", engine="calamine"); g.columns = [str(c).strip() for c in g.columns]
g = g.rename(columns={"Latitude (WGS84, EPSG:4326)": "lat", "Longitude (WGS84, EPSG:4326)": "lon", "Sampling date (YYYYMMDD)": "date", "LFMC value (%)": "y", "Elevation (m.a.s.l)": "elev", "Species functional type": "type"}); g = g[(g.y > 0) & (g.y < 400) & g.type.isin(["Tree", "Shrub"]) & g.lat.between(32, 42.5) & g.lon.between(-125, -114)].copy()
g["date"] = pd.to_datetime(g.date.astype(str).str[:10]); g["sid"] = g.lat.round(4).astype(str) + "_" + g.lon.round(4).astype(str); g = g[g.sid.isin(ll.index)]; MET = [c for c in g if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; g["is_Tree"], g["is_Shrub"] = (g.type == "Tree") * 1., (g.type == "Shrub") * 1.
e = g.groupby(N, as_index=False)[MET + ["y", "elev", "is_Tree", "is_Shrub"]].mean(); e = e.merge(U[N + ["y", "pred"]].rename(columns={"y": "y_us", "pred": "duarte"}), on=N); print("ecart avec la valeur de terrain des analyses americaines : plus de 1 point pour", int(((e.y - e.y_us).abs() > 1).sum()), "visites"); e["y"] = e.pop("y_us"); e[["lat", "lon"]] = ll.loc[e.sid].values
B = ["b%02d" % i for i in range(1, 8)]; IN = np.array([r * 5 + c for r in (1, 2, 3) for c in (1, 2, 3)]); C = {}
for f in sorted(glob.glob(os.path.join(RAW, "modis_californie*.zip"))):
    z = zipfile.ZipFile(f)
    for n in z.namelist():
        if not n.endswith(".json.gz"): continue
        j = json.loads(gzip.decompress(z.read(n))); la, lo = float(j["lfmc_site"]["lat"]), float(j["lfmc_site"]["lon"]); h = np.hypot(ll.lat - la, ll.lon - lo); by = collections.defaultdict(dict)
        if h.min() > .002: continue
        for x in j["subset"]: by[x["calendar_date"]][x["band"].replace("sur_refl_", "")] = np.array(x["data"], float)
        for day, b in by.items():
            if not all(k in b for k in B + ["state_500m"]) or len(b["b01"]) != 25: continue
            st = b["state_500m"].astype(int); R = np.stack([b[k] for k in B]) / 1e4; C[(h.idxmin(), pd.Timestamp(day))] = (R, ((st & 3) == 0) & ((st >> 2 & 1) == 0) & ((st >> 10 & 1) == 0) & ((st >> 12 & 1) == 0) & ((R > 0) & (R < 1)).all(0))
def ix(m): b1, b2, b3, b4, b5, b6, b7 = m; return dict(zip(B, m)) | dict(ndvi=(b2 - b1) / (b2 + b1), ndwi=(b2 - b5) / (b2 + b5), ndii6=(b2 - b6) / (b2 + b6), ndii7=(b2 - b7) / (b2 + b7), vari=(b4 - b1) / (b4 + b1 - b3), evi=2.5 * (b2 - b1) / (b2 + 6 * b1 - 7.5 * b3 + 1))
def summ(k):
    if k not in C: return None
    R, ok = C[k]; i = IN[ok[IN]]; return ix(R[:, i].mean(1)) if len(i) >= 3 else None
L = []
for s, d in zip(e.sid, e.date):
    c = pd.Timestamp(d.year, 1, 1) + pd.Timedelta(days=(d.dayofyear - 1) // 8 * 8); q, pv = c, []
    for _ in range(2): q = q - pd.Timedelta(days=8) if q.dayofyear > 1 else pd.Timestamp(q.year - 1, 1, 1) + pd.Timedelta(days=360); pv.append(summ((s, q)))
    a = summ((s, c)); pv = [x for x in pv if x]
    if a is None and pv: a = pv[0]
    o = {}
    if a: o.update({"m_" + k: v for k, v in a.items()}); o.update({"d_" + k: a[k] - np.mean([x[k] for x in pv]) for k in ("ndvi", "ndwi", "ndii6", "ndii7", "vari")} if pv else {})
    L.append(o)
e = pd.concat([e, pd.DataFrame(L, index=e.index)], axis=1); j = e.date.dt.dayofyear * 2 * np.pi / 365.25; e["doy_s"], e["doy_c"] = np.sin(j), np.cos(j); tot = len(e); e = e[e.m_ndvi.notna()].reset_index(drop=True); e["elev"] = e.elev.fillna(e.elev.median()); e["b"] = np.floor(e.lat).astype(int).astype(str) + "_" + np.floor(e.lon).astype(int).astype(str)
print("visites", tot, "avec image claire", len(e), "sites", e.sid.nunique(), "blocs", e.b.nunique(), "secs", int((e.y < S).sum()))
SAT = [c for c in e if c.startswith(("m_", "d_"))]; e[SAT] = e[SAT].fillna(0); e[MET] = e[MET].fillna(e[MET].median()); BASE = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"]; e.to_csv(os.path.join(DATA, "californie_modis.csv.gz"), index=False); CFG = {"meteo": BASE + MET, "MODIS": BASE + SAT, "meteo + MODIS": BASE + MET + SAT}; P = {c: np.zeros(len(e)) for c in CFG}; xy = e.groupby("sid")[["lat", "lon"]].first(); RP = 5
for gr in range(RP):
    r = np.random.default_rng(gr); n = e.groupby("b").size(); ch = np.zeros(5); F = {}
    for b in r.permutation(e.b.unique()): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
    fold = e.b.map(F).values
    for k in range(5):
        i = np.where(fold == k)[0]; T = xy.loc[e.sid.iloc[i].unique()].values; pres = {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}; a = e[(fold != k) & ~e.sid.isin(pres)]
        for c, V in CFG.items(): P[c][i] += (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=gr).fit(a[V], a.y).predict(e.loc[i, V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=gr).fit(a[V], a.y).predict(e.loc[i, V])) / 2 / RP
P["Duarte (publie)"] = e.duarte.values; w = (e.y < S).values; bl = e.b.values; ub = np.unique(bl); I = {b: np.where(bl == b)[0] for b in ub}; r = np.random.default_rng(0)
m = lambda p, i: (np.sqrt(((p[i] - e.y.values[i])**2).mean()), 100 * (p[i][w[i]] >= S).mean(), 100 * (p[i][~w[i]] >= S).mean(), 1 - ((p[i] - e.y.values[i])**2).sum() / ((e.y.values[i] - e.y.values[i].mean())**2).sum()); A = np.arange(len(e))
T = pd.DataFrame({c: dict(zip(("rmse", "secs_rates", "humides_reconnus", "R2"), m(p, A))) for c, p in P.items()}).T; print(T.round(2).to_string()); T.to_csv(os.path.join(RES, "californie_images.csv"))
D = []
for _ in range(2000): i = np.concatenate([I[b] for b in r.choice(ub, len(ub))]); a, b = m(P["meteo"], i), m(P["meteo + MODIS"], i); D.append((a[0] - b[0], a[1] - b[1], b[2] - a[2]))
D = np.array(D); a, b = m(P["meteo"], A), m(P["meteo + MODIS"], A)
for q, n in enumerate(("erreur en moins", "secs rates en moins", "humides reconnus en plus")): print(n, "%.2f (%.2f a %.2f)" % ((a[0] - b[0], a[1] - b[1], b[2] - a[2])[q], *np.percentile(D[:, q], [2.5, 97.5])))
e[N + ["y", "lat", "lon"]].assign(**{c: p for c, p in P.items()}).to_csv(os.path.join(DATA, "californie_images.csv.gz"), index=False)
