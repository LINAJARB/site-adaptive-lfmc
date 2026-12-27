"""Reponses a l'avis : regroupement des sites voisins, stabilite de la marge, marge selon l'estimation, memoire avec retrecissement, balayage du seuil, cout."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep = mod("26_europe_principal"); ps_ = mod("36_passe_separe"); S, G, MINI = 79, .80, 10; pd.set_option("display.width", 250)
E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); E = E[E.zone != "Italy"]; U = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), parse_dates=["date"], low_memory=False)
O = pd.read_csv(os.path.join(DATA, "satellite_passe.csv.gz"), parse_dates=["date"]); O = O[O.sid.isin(E.sid.unique())].copy(); O["zone"] = O.country; ll = E.groupby("sid")[["lat", "lon"]].first(); O["lat"], O["lon"] = O.sid.map(ll.lat), O.sid.map(ll.lon); O["s"] = O.pred - O.y
def q_emp(e, g=G): e = np.sort(np.asarray(e)); return e[int(np.ceil(g * len(e) - 1e-9)) - 1]
def groupes(d, km=50):  # sites relies de proche en proche a moins de km
    la, lo = np.radians(d.lat.values), np.radians(d.lon.values); n = len(d); g = np.arange(n)
    for i in range(n):
        h = np.sin((la - la[i]) / 2)**2 + np.cos(la) * np.cos(la[i]) * np.sin((lo - lo[i]) / 2)**2; v = 2 * 6371 * np.arcsin(np.sqrt(h)) <= km; m = g[v].min(); g[np.isin(g, g[v])] = m
    return pd.Series(g, index=d.index)
L = []
for jeu, x, C in (("Europe", O, E.date.median()), ("USA", U, U.date.median())):
    av, ap = x[x.date < C], x[x.date >= C]; av = av[av.groupby("sid").y.transform("size") >= MINI]; ap = ap[ap.groupby("sid").y.transform("size") >= MINI].copy()
    d = av.groupby("sid").agg(lat=("lat", "first"), lon=("lon", "first"), n=("y", "size")); d["q"] = av.groupby("sid").s.apply(q_emp); d["b"] = np.floor(d.lat).astype(int).astype(str) + "_" + np.floor(d.lon).astype(int).astype(str); d["g10"] = groupes(d, 10)
    sec = av[av.y < S]; sec = sec[sec.groupby("sid").y.transform("size") >= 5]; qs = sec.groupby("sid").s.apply(q_emp)
    r = np.random.default_rng(0); print(jeu, "sites", len(d), "blocs 1 degre", d.b.nunique(), "groupes 10 km", d.g10.nunique(), "Q tous", round(rang(d.q.values), 1), "bootstrap sites 95 %%: %.1f a %.1f" % tuple(np.percentile([rang(r.choice(d.q.values, len(d))) for _ in range(2000)], [2.5, 97.5])))
    va, tau2 = (av.groupby("sid").s.var() / 1), d.q.var(); Q = {}
    for s, p in ap.groupby("sid")[["lat", "lon"]].first().iterrows():
        dq, qq = d, qs
        if jeu == "Europe":  # separation complete
            c = ps_.calibration(p.lat, p.lon); c = c[c.groupby("sid").y.transform("size") >= MINI]; dq = d[d.index.isin(c.sid)].copy(); dq["q"] = c.groupby("sid").s.apply(q_emp); h = c[c.y < S]; h = h[h.groupby("sid").y.transform("size") >= 5]; qq = h.groupby("sid").s.apply(q_emp)
        a = dq[~((np.abs(dq.lat - p.lat) <= .5) & (np.abs(dq.lon - p.lon) <= .5))]; bl = dq[dq.b != "%d_%d" % (np.floor(p.lat), np.floor(p.lon))]; Q0 = rang(a.q.values); w = 1 / a.groupby("b").q.transform("size"); o = np.argsort(a.q.values); cw = np.cumsum(w.values[o]) / (w.sum() + 1); pond = a.q.values[o][min(np.searchsorted(cw, .9), len(o) - 1)]
        own = d.q.get(s, np.nan); n = d.n.get(s, 0); ret = Q0 if n == 0 else (n * own + 30 * Q0) / (n + 30); Q[s] = dict(site=Q0, bloc_exclu=rang(bl.q.values), bloc_max=rang(a.groupby("b").q.max().values), bloc_moy=rang(a.groupby("b").q.mean().values), pondere=pond, g10=rang(a.groupby("g10").q.max().values), memoire=np.nanmax([Q0, own]), seule=Q0 if n == 0 else own, retrecie=ret, sec=rang(qq[qq.index.isin(a.index)].values))
    # memoire avec poids recents (demi-vie 5 ans)
    rec = {}
    for s, k in av.groupby("sid"): k = k.sort_values("s"); w = .5**((C - k.date).dt.days / 365.25 / 5); rec[s] = k.s.values[np.searchsorted(np.cumsum(w.values) / w.sum(), G - 1e-9)]
    for s in Q: Q[s]["recente"] = np.nanmax([Q[s]["site"], rec.get(s, np.nan)])
    for z, k in ap.groupby("zone"):
        w = k.y < S; t = k[w]; t = t[t.groupby("sid").y.transform("size") >= 5]
        for m in next(iter(Q.values())): q = k.sid.map({s: v[m] for s, v in Q.items()}); p = (k.s <= q).groupby(k.sid).mean() < G; ps = (t.s <= q[t.index]).groupby(t.sid).mean() < G; ok = k.pred - q >= S; L.append(dict(zone=z, marge=m, Q=q.mean(), non=int(p.sum()), sites=len(p), non_sec=int(ps.sum()), sites_sec=len(ps), secs_clairs=int((ok & w).sum()), secs_pct=100 * (ok & w).sum() / w.sum(), clairs=100 * (ok & ~w).sum() / (~w).sum(), secs_parmi=100 * (ok & w).sum() / max(ok.sum(), 1)))
    # score continu
    a = sec.groupby("sid").pred.agg(lambda p: (p >= S).mean()); t = ap[ap.y < S]; t = t[t.groupby("sid").y.transform("size") >= 5]; b = t.groupby("sid").pred.agg(lambda p: (p >= S).mean()); j = pd.concat([a, b, x.groupby("sid").zone.first()], axis=1, keys=["a", "b", "z"]).dropna()
    for z, k in j.groupby("z"): print("score passe et suite", z, len(k), "rho %.2f" % spearmanr(k.a, k.b)[0])
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "variantes_marge.csv"), index=False); print(L.round(1).to_string())
# balayage du seuil (Californie avec images)
U = pd.read_csv(os.path.join(DATA, "usa_images.csv.gz"), parse_dates=["date"]); B = []
for T in range(70, 111, 5):
    for z, k in pd.concat([E, U]).groupby("zone"):
        w = k.y < T; H = ep.moities(k, T); f = H.a > .5; ok = k.pred - k.commune >= T; B.append(dict(seuil=T, zone=z, secs=int(w.sum()), ratees=100 * (k.pred[w] >= T).mean(), avec=100 * ok[w].mean(), clairs=100 * ok[~w].mean(), encore="%d/%d" % ((f & (H.b > .5)).sum(), f.sum()), ensuite="%d/%d" % ((~f & (H.b > .5)).sum(), (~f).sum()), rho=spearmanr(H.a, H.b)[0] if len(H) > 4 else np.nan))
B = pd.DataFrame(B); B.to_csv(os.path.join(RES, "seuils.csv"), index=False); print(B[B.zone.isin(["France", "Spain", "California"])].round(2).to_string())
F = E[E.zone == "France"]; ok = F.pred - F.commune >= S
for m in (6, 7, 8, 9): k = F[ok & (F.date.dt.month == m)]; print("mois", m, "secs parmi clairs %.1f %%, une fausse assurance pour %.0f visites evitees" % (100 * (k.y < S).mean(), 1 / (k.y < S).mean()))
