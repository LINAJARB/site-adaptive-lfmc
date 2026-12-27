"""Le modele ignore-t-il les especes ? Memes modeles pour l'Europe, avec l'espece prelevee et la couverture du sol en plus."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep = mod("26_europe_principal"); S = 79
M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str); M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str)
X = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name=None, nrows=2); f = [k for k, v in X.items() if "Species collected" in v][0]
X = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name=f, usecols=["Site name", "Country", "Sampling date (YYYYMMDD)", "Species collected", "IGBP Land Cover"]); X = X[X.Country.isin(M.country.unique())]; X["sid"] = X.Country + "|" + X["Site name"].astype(str); X["date"] = pd.to_datetime(X["Sampling date (YYYYMMDD)"].astype(str).str[:10], format="mixed"); X["sp"] = X["Species collected"]
nb = X.groupby("sp").sid.nunique(); garde = [s for s in X.sp.value_counts().sort_index().sort_values(ascending=False, kind="stable").index if nb[s] >= 3][:40]
A = pd.get_dummies(X.sp.where(X.sp.isin(garde))).astype(float); A.columns = ["sp_%d" % i for i in range(A.shape[1])]; A["sid"], A["date"] = X.sid.values, X.date.values; A = A.groupby(["sid", "date"]).mean()
B = pd.get_dummies(X["IGBP Land Cover"]).astype(float); B.columns = ["sol_%d" % i for i in range(B.shape[1])]; B["sid"] = X.sid.values; B = B.groupby("sid").max()
M = M.join(A, on=["sid", "date"]).join(B, on="sid"); SP = [c for c in M if c.startswith(("sp_", "sol_"))]; print("especes", len(garde), "sans correspondance %.3f" % M.sp_0.isna().mean()); M[SP] = M[SP].fillna(0)
MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; SAT = [c for c in M if c.startswith(("m_", "d_"))]; M[SAT] = M[SAT].fillna(0); V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + MET + SAT + SP; xy = M.groupby("sid")[["lat", "lon"]].first(); out = []
for gr in range(5):
    r = np.random.default_rng(gr); p = r.permutation(M.b.unique()); n = M.groupby("b").size(); charge = np.zeros(5); F = {}
    for b in p: k = int(np.argmin(charge)); F[b] = k; charge[k] += n[b]
    fold = M.b.map(F).values
    for k in range(5):
        z = M[fold == k]; T = xy.loc[z.sid.unique()].values; pres = {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}; a = M[(fold != k) & ~M.sid.isin(pres)]
        out.append(z[["country", "sid", "date", "y"]].assign(pred=(RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=gr).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=gr).fit(a[V], a.y).predict(z[V])) / 2))
E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); O = pd.concat(out).groupby(["country", "sid", "date"], as_index=False).mean(numeric_only=True); O = O[O.sid.isin(E.sid.unique())]; L = []
for nom, x in (("images et meteo", E.assign(country=E.zone)), ("avec especes et sol", O)):
    for z in ("France", "Spain"):
        k = x[x.country == z]; H = ep.moities(k, S); g = H.a > .5; w = k.y < S; L.append(dict(modele=nom, zone=z, rmse=np.sqrt(((k.pred - k.y)**2).mean()), r2=1 - ((k.pred - k.y)**2).sum() / ((k.y - k.y.mean())**2).sum(), ratees=100 * (k.pred[w] >= S).mean(), encore="%d/%d" % ((g & (H.b > .5)).sum(), g.sum()), ensuite="%d/%d" % ((~g & (H.b > .5)).sum(), (~g).sum()), rho=spearmanr(H.a, H.b)[0]))
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "especes.csv"), index=False); print(L.round(2).to_string())
