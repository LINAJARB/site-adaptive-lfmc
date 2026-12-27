"""Test strict : modele d'Europe et marge appris avant une seule date, juges apres cette date a d'autres sites. Etats-Unis : une seule date aussi (modele publie).
Reperes simples : calendrier. Points aveugles et marge locale appris sur le passe."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import binomtest, spearmanr
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep = mod("26_europe_principal"); ps_ = mod("36_passe_separe"); S, G, MINI = 79, .80, 10; pd.set_option("display.width", 260)
E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); E = E[E.zone != "Italy"]; U = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), parse_dates=["date"], low_memory=False)
CE, CU = E.date.median(), U.date.median(); print("coupures", CE.date(), CU.date())
F0 = os.path.join(DATA, "satellite_passe.csv.gz")
if not os.path.exists(F0):
    M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str); M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str)
    MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; SAT = [c for c in M if c.startswith(("m_", "d_"))]; M[SAT] = M[SAT].fillna(0); V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + MET + SAT; out = []; xy = M.groupby("sid")[["lat", "lon"]].first()
    for gr in range(5):
        r = np.random.default_rng(gr); p = r.permutation(M.b.unique()); n = M.groupby("b").size(); charge = np.zeros(5); F = {}
        for b in p: k = int(np.argmin(charge)); F[b] = k; charge[k] += n[b]
        fold = M.b.map(F).values
        for k in range(5):
            z = M[fold == k]; T = xy.loc[z.sid.unique()].values; pres = {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}; a = M[(fold != k) & ~M.sid.isin(pres) & (M.date < CE)]
            pr = (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=gr).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=gr).fit(a[V], a.y).predict(z[V])) / 2; out.append(z[["country", "sid", "date", "y"]].assign(pred=pr))
        print(gr, "ok", flush=True)
    pd.concat(out).groupby(["country", "sid", "date"], as_index=False).mean(numeric_only=True).to_csv(F0, index=False)
O = pd.read_csv(F0, parse_dates=["date"]); O = O[O.sid.isin(E.sid.unique())].copy(); O["zone"] = O.country; ll = E.groupby("sid")[["lat", "lon"]].first(); O["lat"], O["lon"] = O.sid.map(ll.lat), O.sid.map(ll.lon); O["s"] = O.pred - O.y
def par_site(x, m=MINI): x = x[x.groupby("sid").y.transform("size") >= m]; d = x.groupby("sid").agg(lat=("lat", "first"), lon=("lon", "first")); d["q"] = pd.Series(ep.qk(x.s, x.sid), index=sorted(x.sid.unique())); return d
L, W = [], []
for jeu, x, C in (("Europe", O, CE), ("Europe, modele toutes annees", E, CE), ("USA", U, CU)):
    av, ap = x[x.date < C], x[x.date >= C]; d = par_site(av); sec = av[av.y < S]; sec = sec[sec.groupby("sid").y.transform("size") >= 5]; ds = par_site(sec, 5); g = av[av.sid.isin(d.index)]; ap = ap[ap.groupby("sid").y.transform("size") >= MINI].copy(); Q = {}
    for s, r in ap.groupby("sid")[["lat", "lon"]].first().iterrows():
        dd, gg, dsd = d, g, ds
        if jeu == "Europe":  # separation complete
            c = ps_.calibration(r.lat, r.lon).join(ll, on="sid"); dd = par_site(c); gg = c[c.sid.isin(dd.index)]; h_ = c[c.y < S]; h_ = h_[h_.groupby("sid").y.transform("size") >= 5]; dsd = par_site(h_, 5)
        loin = lambda t: t[~((np.abs(t.lat - r.lat) <= .5) & (np.abs(t.lon - r.lon) <= .5))]; a = loin(dd); e = gg[gg.sid.isin(a.index)].s.values; Q[s] = (rang(a.q.values), rang(e), rang(e, .05), rang(loin(dsd).q.values))
    for i, n in enumerate(("site", "releves90", "releves95", "site_sec")): ap[n] = ap.sid.map({s: v[i] for s, v in Q.items()})
    # passe du site : point aveugle, marge locale
    h = sec.groupby("sid").pred.agg(lambda p: (p >= S).mean()); ap["passe"] = ap.sid.map(h); loc = d.q; ap["locale"] = np.maximum(ap.site, ap.sid.map(loc).fillna(-99)); ap["aveugle"] = ap.site.where(~(ap.passe > .5), 999.); W.append(ap.assign(jeu=jeu))
    for z, k in ap.groupby("zone"):
        k["sec_"] = k.y < S; sc = k[k.sec_]; ns = sc.groupby("sid").y.transform("size") >= 5
        for n in ("site", "releves90", "releves95", "site_sec", "locale", "aveugle"):
            p = (k.s <= k[n]).groupby(k.sid).mean() < G; t = sc[ns]; ps = (t.s <= t[n]).groupby(t.sid).mean() < G; ok = k.pred - k[n] >= S; ci = binomtest(int(p.sum()), len(p)).proportion_ci(); q = k[n][k[n] < 900].mean()
            L.append(dict(jeu=jeu, zone=z, marge=n, sites=len(p), Q=q, non_prot=int(p.sum()), pct=100 * p.mean(), bas=100 * ci.low, haut=100 * ci.high, sites_secs=len(ps), non_prot_sec=int(ps.sum()), secs=int(k.sec_.sum()), seul=100 * (k.sec_ & (k.pred >= S)).sum() / k.sec_.sum(), avec_n=int((k.sec_ & ok).sum()), avec=100 * (k.sec_ & ok).sum() / k.sec_.sum(), certif=100 * (ok & ~k.sec_).sum() / (~k.sec_).sum(), certif_n=int(ok.sum()), certif_secs=100 * (ok & k.sec_).sum() / max(ok.sum(), 1)))
        t = k[k.passe.notna()]; v = t[t.passe > .5]; w = t[t.passe <= .5]; print(jeu, z, "rmse %.1f" % np.sqrt((k.s**2).mean()), "aveugles", v.sid.nunique(), "rates ensuite %.1f %% de %d" % (100 * (v.pred[v.sec_] >= S).mean(), v.sec_.sum()), "| autres", w.sid.nunique(), "%.1f %% de %d" % (100 * (w.pred[w.sec_] >= S).mean(), w.sec_.sum()), "| encore majoritairement rates", int(((v[v.sec_].groupby("sid").pred.agg(lambda p: (p >= S).mean())) > .5).sum()), "/", v[v.sec_].sid.nunique(), "et", int(((w[w.sec_].groupby("sid").pred.agg(lambda p: (p >= S).mean())) > .5).sum()), "/", w[w.sec_].sid.nunique())
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "test_strict.csv"), index=False); print(L.round(1).to_string()); pd.concat(W)[["jeu", "zone", "sid", "date", "y", "pred", "site", "passe"]].to_csv(os.path.join(DATA, "test_strict_visites.csv.gz"), index=False)
# calendrier : moyenne des autres sites du meme pays, fenetre de 10 jours autour de la date, sites a plus de 0,25 degre
K = []
for z in ("France", "Spain"):
    x = E[E.zone == z].copy(); j = x.date.dt.dayofyear.values; pr = np.full(len(x), np.nan); sid = x.sid.values; la, lo, y = x.lat.values, x.lon.values, x.y.values
    for s in np.unique(sid):
        i = np.where(sid == s)[0]; o = np.where((np.abs(la - la[i[0]]) > .25) | (np.abs(lo - lo[i[0]]) > .25))[0]
        for q in i: dj = np.abs(j[o] - j[q]); dj = np.minimum(dj, 365 - dj); f = o[dj <= 10]; pr[q] = y[f].mean() if len(f) >= 20 else y[o].mean()
    x["cal"] = pr; w = x.y < S
    for n in ("cal", "pred"): H = ep.moities(x, S, n); f = H.a > .5; K.append(dict(zone=z, modele=n, rmse=np.sqrt(((x[n] - x.y)**2).mean()), ratees=100 * (x[n][w] >= S).mean(), humides_reconnues=100 * (x[n][~w] >= S).mean(), encore="%d/%d" % ((f & (H.b > .5)).sum(), f.sum()), ensuite="%d/%d" % ((~f & (H.b > .5)).sum(), (~f).sum()), rho=spearmanr(H.a, H.b)[0]))
K = pd.DataFrame(K); K.to_csv(os.path.join(RES, "calendrier.csv"), index=False); print(K.round(2).to_string())
