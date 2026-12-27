"""Le choix des reglages tient-il si les modeles eux-memes n'ont rien vu apres la coupure interne ? Europe et Californie : le passe est coupe a la moitie de ses visites, les modeles sont appris avant cette date, sans le site juge, et les reglages compares apres elle. Rien de ce qui suit la coupure de l'article n'est utilise."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); L = []
E = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); E = E[~E.country.isin(EXCLUS)].reset_index(drop=True); E["sid"] = E.country + "|" + E.site.astype(str); K = pd.read_csv(os.path.join(DATA, "californie_modis.csv.gz"), parse_dates=["date"])
for num, (M, ref, C) in enumerate(((E, m.O, m.CE), (K, m.K0, m.CU))):
    c = ref.date[ref.date < C].quantile(.5); M = M[M.date < C].reset_index(drop=True); V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + [k for k in M if k.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel", "m_", "d_"))]; M[V] = M[V].fillna(0); M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str); xy = M.groupby("sid")[["lat", "lon"]].first(); n = M.groupby("b").size(); D = []
    for gr in range(5):
        r = np.random.default_rng(gr); ch = np.zeros(5); F = {}
        for b in r.permutation(M.b.unique()): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
        fold = M.b.map(F).values
        for k in range(5): z = M[fold == k]; t = xy.loc[z.sid.unique()].values; pres = {s for s, q in xy.iterrows() if (np.abs(t - q.values).max(1) <= .25).any()}; a = M[(fold != k) & ~M.sid.isin(pres) & (M.date < c)]; D.append(z[["sid", "date", "y"]].assign(pred=(RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=gr).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=gr).fit(a[V], a.y).predict(z[V])) / 2))
    x = pd.concat(D).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean(); ici = ref.groupby("sid")[["lat", "lon", "zone"]].first(); x = f.trie(x[x.sid.isin(ici.index)].join(ici, on="sid").assign(s=lambda d: d.pred - d.y)); Qc = m.marges(x, c, None)[1]; dc = Qc.individuelle.astype(float); x1 = x[x.sid.isin(Qc.index)].reset_index(drop=True); u = np.random.default_rng(num).random(len(x1))
    note = lambda d, r, v, g: L.append(f.un(d, "regle").assign(reglage=r, valeur=v, controles=g)); d0 = f.depart_site(f.departs(m, x, c, None), Qc)
    for g, t in (("toutes", None), ("un_sur_cinq", u < .2), ("aucun", u < 0)):
        note(f.suivre(x1, c, dc, mode="carte", cle=t), "carte", 0, g)
        for w in (0., .25, .5, .75, 1.): note(f.suivre(x1, c, f.depart_site(f.departs(m, x, c, None, poids=w), Qc), dc, poids=w, cle=t), "poids", w, g)
        for h in (10, 21, 35, 60): note(f.suivre(x1, c, d0, dc, age=h, cle=t), "age", h, g)
        for p in (2, 3, 5, 8, 10): note(f.suivre(x1, c, d0, dc, pas=p, cle=t), "pas", p, g)
    print("jeu", num, "coupure interne", c.date(), flush=True)
L = pd.concat(L); L.to_csv(os.path.join(RES, "choix_modeles_passes.csv"), index=False); pd.set_option("display.width", 250); print(L.groupby(["reglage", "valeur", "controles", "zone"])[["rmse", "non", "clairs"]].first().unstack(["controles", "zone"]).round(1).to_string())
