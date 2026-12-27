"""Californie, test strict : modele appris avant la date de coupure, sans le bloc teste ni ses voisins. Les erreurs de calibration de chaque bloc teste viennent de modeles qui ne l'ont jamais vu (meme recette que 36 pour l'Europe)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
F0, F1 = os.path.join(DATA, "californie_passe.csv.gz"), os.path.join(DATA, "californie_passe_separe.csv.gz"); _T = {}
def calibration(la, lo):
    if not _T: t = pd.read_csv(F1, parse_dates=["date"]); t["s"] = t.pred - t.y; _T.update({b: k.drop(columns="bt") for b, k in t.groupby("bt")})
    return _T[str(int(np.floor(la))) + "_" + str(int(np.floor(lo)))]
if __name__ == "__main__":
    from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
    M = pd.read_csv(os.path.join(DATA, "californie_modis.csv.gz"), parse_dates=["date"]); C = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), usecols=["date"], parse_dates=["date"]).date.median(); print("coupure", C)
    V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel", "m_", "d_"))]; xy = M.groupby("sid")[["lat", "lon"]].first(); out, FO, D = [], {}, []
    def voisins(z): T = xy.loc[z.sid.unique()].values; return {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}
    def modele(a, z, g): return (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2
    for gr in range(5):
        r = np.random.default_rng(gr); n = M.groupby("b").size(); ch = np.zeros(5); F = {}
        for b in r.permutation(M.b.unique()): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
        FO[gr] = F; fold = M.b.map(F).values
        for k in range(5):
            passe = (fold != k) & ~M.sid.isin(voisins(M[fold == k])) & (M.date < C); t = M[fold == k]; D.append(t[["sid", "date", "y", "lat", "lon"]].assign(pred=modele(M[passe], t, gr)))
            for j in range(5):
                c = M[(fold == j) & passe]
                if j == k or not len(c): continue
                out.append(c[["sid", "date", "y"]].assign(gr=gr, k=k, pred=modele(M[passe & (fold != j) & ~M.sid.isin(voisins(c))], c, gr)))
        print(gr, "ok", flush=True)
    pd.concat(D).groupby(["sid", "date"], as_index=False).mean().to_csv(F0, index=False); N = pd.concat(out)
    pd.concat([pd.concat([N[(N.gr == g) & (N.k == FO[g][b])] for g in range(5)]).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().assign(bt=b) for b in sorted(M.b.unique())]).to_csv(F1, index=False)
