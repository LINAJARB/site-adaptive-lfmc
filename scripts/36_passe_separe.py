"""Test strict, separation complete : pour chaque bloc teste, les erreurs de calibration viennent de modeles appris sans ce bloc, sans ses voisins et avant la date de coupure."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
F1 = os.path.join(DATA, "satellite_passe_separe.csv.gz"); _T = {}
def bloc(la, lo): return str(int(np.floor(la))) + "_" + str(int(np.floor(lo)))
def calibration(la, lo):
    """Visites passees des autres sites, avec les estimations qui n'ont rien vu du bloc teste."""
    if not _T: t = pd.read_csv(F1, parse_dates=["date"]); t["s"] = t.pred - t.y; _T.update({b: k.drop(columns="bt") for b, k in t.groupby("bt")})
    return _T[bloc(la, lo)]
def construit():
    from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
    M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str); M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str)
    MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; SAT = [c for c in M if c.startswith(("m_", "d_"))]; M[SAT] = M[SAT].fillna(0); V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + MET + SAT; xy = M.groupby("sid")[["lat", "lon"]].first()
    E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); E = E[E.zone != "Italy"]; C = E.date.median(); garde = set(E.sid); tests = sorted({bloc(a, b) for a, b in E.groupby("sid")[["lat", "lon"]].first().values}); out, FO = [], {}
    def voisins(z): T = xy.loc[z.sid.unique()].values; return {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}
    def modele(a, z, g): return (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2
    for gr in range(5):
        r = np.random.default_rng(gr); p = r.permutation(M.b.unique()); n = M.groupby("b").size(); charge = np.zeros(5); F = {}
        for b in p: k = int(np.argmin(charge)); F[b] = k; charge[k] += n[b]
        FO[gr] = F; fold = M.b.map(F).values
        for k in range(5):
            passe = (fold != k) & ~M.sid.isin(voisins(M[fold == k])) & (M.date < C)
            for j in range(5):
                c = M[(fold == j) & passe]
                if j == k or not len(c): continue
                out.append(c[["sid", "date", "y"]].assign(gr=gr, k=k, pred=modele(M[passe & (fold != j) & ~M.sid.isin(voisins(c))], c, gr)))
        print(gr, "ok", flush=True)
    N = pd.concat(out); N = N[N.sid.isin(garde)]; R = [pd.concat([N[(N.gr == g) & (N.k == FO[g][b])] for g in range(5)]).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().assign(bt=b) for b in tests]; pd.concat(R).to_csv(F1, index=False)
if __name__ == "__main__":
    construit(); t = pd.read_csv(F1); print("blocs testes", t.bt.nunique(), "sites de calibration", t.groupby("bt").sid.nunique().describe().round(0).to_dict())
