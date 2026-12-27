"""Intervalles conformes a 90 % autour des predictions publiees (Zenodo 10.5281/zenodo.24986238, CC BY 4.0).
Calibration : leurs releves de validation. Test : leurs cinq plis de cellules meteo jamais vues."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import io, zipfile
from sklearn.neighbors import BallTree
d = pd.read_csv(os.path.join(DATA, "terrain.csv.gz"), index_col=0, low_memory=False)
D = zipfile.ZipFile(os.path.join(RAW, "duarte_2026.zip")); P = {}
for n in D.namelist():
    if n.startswith("pred"):
        k = zipfile.ZipFile(io.BytesIO(D.read(n))); P.update({m: np.load(io.BytesIO(k.read(m))) for m in k.namelist()})
pub = {"xgboost": [29.95, 31.21, 26.99, 26.95, 25.37], "reseau": [27.63, 30.97, 28.21, 26.29, 25.63], "hybride": [28.16, 30.62, 26.99, 26.15, 24.85]}
y, tst, cal = d.y.values, [], []
for k in range(5):
    X, R = P["pred_xgb_ajustado_power_pliegue%d.npz" % k], P["pred_red_ajustada_pliegue%d.npz" % k]; te, va = X["te"], X["val"]
    tr = np.setdiff1d(np.arange(len(d)), np.r_[te, va]); assert not set(d.sid.values[te]) & set(d.sid.values[np.r_[tr, va]])
    s = d.iloc[tr].drop_duplicates("sid"); arbre = BallTree(np.radians(s[["lat", "lon"]].values), metric="haversine"); freq = d.espece.iloc[tr].value_counts()
    for m in pub:
        f = {"xgboost": lambda t: X["pred_" + t], "reseau": lambda t: R["red_" + t], "hybride": lambda t: (X["pred_" + t] + R["red_" + t]) / 2}[m]
        assert abs(np.sqrt(((y[te] - f("t")) ** 2).mean()) - pub[m][k]) < 0.011          # erreurs publiees retrouvees
        for nom, idx, p, L in [("test", te, f("t"), tst), ("cal", va, f("v"), cal)]:
            if nom == "cal" and m != "hybride": continue
            t = d.iloc[idx][["y", "lat", "lon", "fecha", "year", "sid", "bloc", "pays", "region", "z", "type", "sol"]].copy(); t["i"] = idx; t["modele"], t["pli"], t["pred"] = m, k, p
            if m == "hybride":
                sd = "t" if nom == "test" else "v"; t["ecart_modeles"] = np.abs(X["pred_" + sd] - R["red_" + sd]); t["ecart_graines"] = R["semillas_" + sd].std(0)
                t["dist_km"] = arbre.query(np.radians(t[["lat", "lon"]].values))[0][:, 0] * 6371; t["log_espece"] = np.log1p(d.espece.iloc[idx].map(freq).fillna(0).values)
            t["h"] = quantile_conforme(np.abs(y[va] - f("v"))); L.append(t)
for L, n in [(tst, "test"), (cal, "calibration")]:
    o = pd.concat(L); o = o[o.type.isin(LIGNEUX) & ~o.pays.isin(EXCLUS)]; o["err"] = o.pred - o.y; o["cov"] = (o.err.abs() <= o.h) * 1.0
    o.to_csv(os.path.join(DATA, n + ".csv.gz"), index=False); print(n, len(o), "sites", o.sid.nunique(), "couverture", o.groupby("modele")["cov"].mean().round(3).to_dict())
