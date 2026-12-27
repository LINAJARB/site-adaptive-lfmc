"""Le modele manque-t-il encore les memes places quand il a appris sur le passe de ces places ? Meme modele, memes entrees, apprentissage sur toutes les visites d'avant la coupure, sites juges compris."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
S = 79; J = pd.read_csv(os.path.join(DATA, "marge_suivie_visites.csv.gz"), parse_dates=["date"]); L = []
E = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); E = E[~E.country.isin(EXCLUS)].reset_index(drop=True); E["sid"] = E.country + "|" + E.site.astype(str); K = pd.read_csv(os.path.join(DATA, "californie_modis.csv.gz"), parse_dates=["date"])
CE = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]).query("zone != 'Italy'").date.median(); CU = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), usecols=["date"], parse_dates=["date"]).date.median()
for M, C, Z in ((E, CE, ("France", "Spain")), (K, CU, ("California",))):
    V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel", "m_", "d_"))]; M[V] = M[V].fillna(0); a, z = M[M.date < C], M[(M.date >= C) & M.sid.isin(J.sid)]
    p = np.mean([(RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2 for g in range(5)], axis=0)
    k = J[J.zone.isin(Z)].merge(z[["sid", "date"]].assign(vu=p).groupby(["sid", "date"], as_index=False).mean(), on=["sid", "date"])
    for n, q in k.groupby("zone"):
        w = q.y < S
        for m, c in (("jamais vu", "pred"), ("passe appris", "vu")): g = (q[c][w] >= S).groupby(q.sid[w]).agg(["mean", "size"]).query("size >= 5"); L.append(dict(zone=n, modele=m, visites=len(q), rmse=((q[c] - q.y)**2).mean()**.5, manquees=100 * (q[c][w] >= S).mean(), sites=len(g), surtout_manques=int((g["mean"] > .5).sum())))
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "modele_avec_passe.csv"), index=False); print(L.round(1).to_string())
