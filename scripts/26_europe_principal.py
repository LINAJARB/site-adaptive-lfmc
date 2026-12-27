"""Analyse principale recentree : estimations MODIS + meteo en France, Espagne et Italie, marge apprise en Europe.
Estimation = moyenne de cinq validations croisees, toujours sur des sites absents de l'apprentissage."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr
PAYS = ["France", "Spain", "Italy"]; ZONES = PAYS + ["Europe"]; G, B = .80, .10
qk = lambda e, s: pd.Series(np.asarray(e)).groupby(np.asarray(s)).apply(lambda x: np.sort(x.values)[int(np.ceil(G * len(x) - 1e-9)) - 1]).values
def qsite(e, s, b=B): return rang(qk(e, s), b)
def qrel(e, s=None, a=.10): return rang(e, a)
def charge():
    O = pd.read_csv(os.path.join(DATA, "satellite_blocs.csv.gz"), parse_dates=["date"]); O = O[O.country.isin(PAYS)].groupby(["cfg", "country", "sid", "date"], as_index=False).agg(y=("y", "mean"), pred=("pred", "mean")); O = O[O.groupby(["cfg", "sid"]).y.transform("size") >= NMIN].copy()
    M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz")); M["sid"] = M.country + "|" + M.site.astype(str); xy = M.groupby("sid")[["lat", "lon"]].first(); O["lat"], O["lon"] = O.sid.map(xy.lat), O.sid.map(xy.lon); O["bloc"] = np.floor(O.lat).astype(int).astype(str) + "_" + np.floor(O.lon).astype(int).astype(str); O["s"] = O.pred - O.y; return O
def marges(x):
    x = x.copy(); xy = x.groupby("sid")[["lat", "lon"]].first()
    for s in xy.index:
        a = x[~x.sid.isin(xy.index[(np.abs(xy - xy.loc[s]) <= .5).all(axis=1)])]; m = x.sid == s; x.loc[m, "Q"] = qsite(a.s, a.sid); x.loc[m, "Qr"] = qrel(a.s)
        for b in (5, 15, 20): x.loc[m, "Q%d" % b] = qsite(a.s, a.sid, b / 100)
    return x
def moities(x, S, pred="pred"):
    H = [(s, (z[pred].values[:len(z) // 2] >= S).mean(), (z[pred].values[len(z) // 2:] >= S).mean()) for s, z in x[x.y < S].sort_values("date").groupby("sid") if len(z) // 2 >= 5]; return pd.DataFrame(H, columns=["sid", "a", "b"])
def bilan(x, S, q="Q", ic=True):
    sec = x.y < S; nu = x.pred >= S; ok = x.pred - x[q] >= S; e = x.date.dt.month.between(6, 9); H = moities(x, S); f = H.a > .5; pr = (x.s <= x[q]).groupby(x.sid).mean() < G
    d = dict(seuil=S, sites=x.sid.nunique(), visites=len(x), seches=int(sec.sum()), rmse=np.sqrt((x.s**2).mean()), biais=x.s.mean(), rmse_seches=np.sqrt((x.s[sec]**2).mean()), biais_seches=x.s[sec].mean(), marge=x[q].mean(), non_proteges=int(pr.sum()), ratees_n=int((nu & sec).sum()), ratees=100 * (nu & sec).sum() / sec.sum(), avec_n=int((ok & sec).sum()), avec=100 * (ok & sec).sum() / sec.sum(), certifiees=100 * (ok & ~sec).sum() / (~sec).sum(), certif_dont_seches=100 * (ok & sec).sum() / max(ok.sum(), 1), averif=100 * (nu & ~ok).mean(), averif_dont_seches=100 * (nu & ~ok & sec).sum() / max((nu & ~ok).sum(), 1), ete_visites=int(e.sum()), ete_seches=100 * (~nu & e).sum() / e.sum(), ete_certif=100 * (ok & e).sum() / e.sum(), ete_averif=100 * (nu & ~ok & e).sum() / e.sum(), demi=len(H), rho=spearmanr(H.a, H.b)[0] if len(H) > 5 else np.nan, premiere=int(f.sum()), encore=int((H.b[f] > .5).sum()), autres=int((~f).sum()), autres_apres=int((H.b[~f] > .5).sum()))
    if ic and x.bloc.nunique() > 4:
        V = x.assign(a=nu & sec, b=ok & sec, c=sec, d_=ok & ~sec, h=~sec).groupby("bloc")[["a", "b", "c", "d_", "h"]].sum().values.astype(float); r = np.random.default_rng(0); T = np.array([(lambda m: [m[0] / m[2], m[1] / m[2], m[3] / m[4]])(V[r.integers(0, len(V), len(V))].sum(0)) for _ in range(2000)]) * 100
        for i, n in enumerate(("ratees_ic", "avec_ic", "certif_ic")): d[n] = "%.1f-%.1f" % tuple(np.nanpercentile(T[:, i], [2.5, 97.5]))
        hb = H.assign(bloc=H.sid.map(x.groupby("sid").bloc.first())); L = [k for _, k in hb.groupby("bloc")]; R = [(lambda k: spearmanr(k.a, k.b)[0])(pd.concat([L[i] for i in r.integers(0, len(L), len(L))])) for _ in range(500)]; d["rho_ic"] = "%.2f-%.2f" % tuple(np.nanpercentile(R, [2.5, 97.5]))
    return d
if __name__ == "__main__":
    O = charge(); X = {c: marges(x) for c, x in O.groupby("cfg")}; pd.concat(X.values()).to_csv(os.path.join(DATA, "europe_principal.csv.gz"), index=False)
    T = pd.DataFrame([dict(entrees=c, zone=z, **bilan(x if z == "Europe" else x[x.country == z], S)) for c, x in X.items() for S in (79, 100) for z in ZONES]); T.to_csv(os.path.join(RES, "europe_bilan.csv"), index=False); pd.set_option("display.width", 250); print(T.set_index(["entrees", "zone", "seuil"]).T.round(2).to_string())
