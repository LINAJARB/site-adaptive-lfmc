"""Autres dates de separation, separation complete : a chaque date, le modele, les erreurs de calibration et les marges sont appris sur les visites d'avant seulement, sans le bloc teste ni ses voisins.
Dates posterieures a la date principale, donc aux reglages choisis (script 45) : 2010, 2012 et 2014 en Europe, 2016 et 2018 en Californie, comme dans le tableau des dates."""
import os, sys, time, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n):
    sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, N = 79, 100; FI = lambda z, a, t: os.path.join(DATA, "date_%s_%d_%s.csv.gz" % (z, a, t)); DATES = (("europe", (2010, 2012, 2014)), ("californie", (2016, 2018)))
def donnees(zone):
    M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz") if zone == "europe" else os.path.join(DATA, "californie_modis.csv.gz"), parse_dates=["date"])
    if zone == "europe": M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str)
    M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str); SAT = [c for c in M if c.startswith(("m_", "d_"))]; M[SAT] = M[SAT].fillna(0); return M, ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))] + SAT
def construit(zone, an):
    if os.path.exists(FI(zone, an, "calibration")): return
    t0 = time.time(); M, V = donnees(zone); C = pd.Timestamp("%d-01-01" % an); xy = M.groupby("sid")[["lat", "lon"]].first(); n = M.groupby("b").size(); D, out, FO = [], [], {}
    def voisins(z): T = xy.loc[z.sid.unique()].values; return {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}
    def modele(a, z, g): return (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2
    for gr in range(5):
        r = np.random.default_rng(gr); ch = np.zeros(5); F = {}
        for b in r.permutation(M.b.unique()): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
        FO[gr] = F; fold = M.b.map(F).values
        for k in range(5):
            z = M[fold == k]; passe = (fold != k) & ~M.sid.isin(voisins(z)) & (M.date < C); D.append(z[["sid", "date", "y"]].assign(pred=modele(M[passe], z, gr)))
            for j in range(5):
                c = M[(fold == j) & passe]
                if j != k and len(c): out.append(c[["sid", "date", "y"]].assign(gr=gr, k=k, pred=modele(M[passe & (fold != j) & ~M.sid.isin(voisins(c))], c, gr)))
        print(zone, an, gr, "%.0f s" % (time.time() - t0), flush=True)
    O = pd.concat(out); pd.concat(D).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().to_csv(FI(zone, an, "coupe"), index=False)
    pd.concat([pd.concat([O[(O.gr == g) & (O.k == FO[g][b])] for g in range(5)]).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().assign(bt=b) for b in sorted(M.b.unique())]).to_csv(FI(zone, an, "calibration"), index=False)
def juge():
    m, f, co = mod("39_marge_individuelle"), mod("44_marge_suivie"), mod("51_effort_egal").court; L = []
    for num, (zone, AN) in enumerate(DATES):
        ref = m.O if zone == "europe" else m.K0; ici = ref.groupby("sid")[["lat", "lon", "zone"]].first()
        for an in AN:
            C = pd.Timestamp("%d-01-01" % an); x = pd.read_csv(FI(zone, an, "coupe"), parse_dates=["date"]); x = x[x.sid.isin(ici.index)].join(ici, on="sid"); x["s"] = x.pred - x.y; c = pd.read_csv(FI(zone, an, "calibration"), parse_dates=["date"]); c = c[c.sid.isin(ici.index)]; c["s"] = c.pred - c.y; T = {b: k.drop(columns="bt") for b, k in c.groupby("bt")}; cal = lambda la, lo: T[m.ps_.bloc(la, lo)]
            x = f.trie(x); Qc = m.marges(x, C, cal)[1]; d0, dc = f.depart_site(f.departs(m, x, C, cal), Qc), Qc.individuelle.astype(float); x1 = x[x.sid.isin(Qc.index)].reset_index(drop=True); std = f.suivre(x1, C, Qc.standard95.astype(float), pas=0., mode="carte")
            for n, d in (("standard95", std), ("regle", f.suivre(x1, C, d0, dc))): L.append(co(f, d).assign(date=an, solution=n, controles="toutes", secs=d[d.y < S].groupby("zone").size().reindex(sorted(d.zone.unique())).values, ratees=100 * d[d.y < S].groupby("zone").carte.apply(lambda p: (p >= S).mean()).values))
            K = pd.concat([co(f, f.suivre(x1, C, d0, dc, cle=np.random.default_rng([num, i]).random(len(x1)) < .2)) for i in range(N)]); L.append(K.groupby("zone")[["non", "sites", "non_sec", "faux", "clairs", "evitees"]].quantile(.5, interpolation="higher").reset_index().assign(date=an, solution="regle", controles="un_sur_cinq"))
    L = pd.concat(L); L.to_csv(os.path.join(RES, "autres_dates_completes.csv"), index=False); pd.set_option("display.width", 220); print(L.round(1).to_string())
if __name__ == "__main__":
    for zone, AN in DATES:
        for an in AN: construit(zone, an)
    juge()
