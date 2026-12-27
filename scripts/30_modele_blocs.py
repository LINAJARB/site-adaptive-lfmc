"""Modele Europe, validation par blocs : aucun site d'apprentissage a moins de 0,25 degre (environ 25 km) d'un site teste. Cinq repetitions."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str); M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str)
MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; SAT = [c for c in M if c.startswith(("m_", "d_"))]; M[SAT] = M[SAT].fillna(0); B = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"]; out = []; xy = M.groupby("sid")[["lat", "lon"]].first()
for gr in range(5):
    r = np.random.default_rng(gr); p = r.permutation(M.b.unique()); n = M.groupby("b").size(); charge = np.zeros(5); F = {}
    for b in p: k = int(np.argmin(charge)); F[b] = k; charge[k] += n[b]
    fold = M.b.map(F).values
    for k in range(5):
        z = M[fold == k]; T = xy.loc[z.sid.unique()].values; pres = {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}; a = M[(fold != k) & ~M.sid.isin(pres)]
        for nom, V in {"meteo": B + MET, "MODIS": B + SAT, "meteo + MODIS": B + MET + SAT}.items():
            pr = (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=gr).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=gr).fit(a[V], a.y).predict(z[V])) / 2
            out.append(z[["country", "sid", "date", "y"]].assign(cfg=nom, gr=gr, pred=pr))
    print(gr, "ok", flush=True)
pd.concat(out).to_csv(os.path.join(DATA, "satellite_blocs.csv.gz"), index=False)
