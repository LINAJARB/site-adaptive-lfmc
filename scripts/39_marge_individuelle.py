"""Marge individuelle : chaque site recoit la marge dont il a eu besoin dans son passe, plus une correction conforme apprise sur l'evolution des autres sites.
Besoin d'un site = plus petite marge qui couvre une part G de ses visites et, s'il a au moins cinq visites seches, la meme part de ses visites seches.
Un site est non protege si l'une des deux parts n'est pas atteinte. Un site sans passe recoit la marge commune. Tout est appris avant une date et juge apres."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import binomtest
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ps_, pc_ = mod("36_passe_separe"), mod("42_californie_passe"); MINI, MINS = 10, 5; pd.set_option("display.width", 260)
E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); E = E[E.zone != "Italy"]; U = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), parse_dates=["date"], low_memory=False); ll = E.groupby("sid")[["lat", "lon", "zone"]].first()
O = pd.read_csv(os.path.join(DATA, "satellite_passe.csv.gz"), parse_dates=["date"]); O = O[O.sid.isin(ll.index)].join(ll, on="sid"); O["s"] = O.pred - O.y; CE, CU = E.date.median(), U.date.median()
# Californie avec images : K0 = modele appris avant la date de coupure, K = modele de toutes les annees ; dans U, la Californie reste celle du modele publie (meteo)
U["zone"] = U.zone.replace("California", "California, published"); K = pd.read_csv(os.path.join(DATA, "usa_images.csv.gz"), parse_dates=["date"]); K = K[K.zone == "California"].copy(); K0 = pd.read_csv(os.path.join(DATA, "californie_passe.csv.gz"), parse_dates=["date"]); K0 = K0[K0.sid.isin(K.sid)].assign(zone="California", s=lambda d: d.pred - d.y)
def quant(e, G): return np.sort(e)[int(np.ceil(G * len(e) - 1e-9)) - 1]
def besoin(e, y, G, S, mini=MINI, mins=MINS, secs=True): d = e[y < S]; return np.nan if len(e) < mini else max(quant(e, G), quant(d, G) if secs and len(d) >= mins else -np.inf)
def passe(c, G=.8, S=79, n=None, secs=True):
    """Besoin sur tout le passe, sur la premiere moitie et sur la seconde. n : seulement les n dernieres visites pour la marge du site."""
    L, a = {}, (MINI, MINS) if n is None else (n, 3)
    for s, k in c.sort_values(["sid", "date"]).groupby("sid"):
        if len(k) < MINI: continue
        e, y = k.s.values, k.y.values; m = len(e) // 2; i = slice(None) if n is None else slice(max(0, m - n), m); j = slice(None) if n is None else slice(-n, None)
        L[s] = dict(tout=besoin(e, y, G, S, secs=secs), moi=besoin(e[j], y[j], G, S, *a, secs=secs), debut=besoin(e[:m][i] if n is None else e[i], y[:m][i] if n is None else y[i], G, S, *a, secs=secs), fin=besoin(e[m:], y[m:], G, S, secs=secs), biais=e.mean(), biais_debut=e[:m].mean())
    return pd.DataFrame(L).T.astype(float)
def marges(x, C, calib, G=.8, b=.1, S=79, n=None, niveaux=()):
    av, ap = x[x.date < C], x[x.date >= C]; ap = ap[ap.groupby("sid").y.transform("size") >= MINI].copy(); pos = x.groupby("sid")[["lat", "lon"]].first(); moi, moiA = passe(av, G, S, n), passe(av, G, S, secs=False); memo, Q = {}, {}
    for s in ap.sid.unique():
        p = pos.loc[s]; cle = ps_.bloc(p.lat, p.lon) if calib else 0
        if cle not in memo: c = calib(p.lat, p.lon) if calib else av; memo[cle] = (passe(c, G, S, n), passe(c, G, S, secs=False), c)
        t, tA, c = memo[cle]; pt = pos.reindex(t.index); f = ~(((pt.lat - p.lat).abs() <= .5) & ((pt.lon - p.lon).abs() <= .5)); t, tA = t[f], tA[f]; e = c[c.sid.isin(t.index)].s.values; h, hA = t.dropna(subset=["debut", "fin"]), tA.dropna(subset=["debut", "fin"]); o, oA = moi.moi.get(s, np.nan), moiA.moi.get(s, np.nan); com = rang(t.tout.dropna().values, b); q = dict(standard90=rang(e, .10), standard95=rang(e, .05), commune=com)
        if niveaux: es = np.sort(e); q.update({"std_%.3f" % a: es[min(int(np.ceil((len(es) + 1) * (1 - a))), len(es)) - 1] for a in niveaux}); q["erreur_moyenne"] = max(0, moi.biais[s] + rang((h.fin - h.biais_debut).values, b)) if o == o else com
        if o == o: q.update(individuelle=max(0, o + rang((h.fin - h.debut).values, b)), sans_correction=max(0, o), seulement_agrandie=max(com, o), rapport_1=max(o, 1) * rang((h.fin.clip(lower=0) / h.debut.clip(lower=1)).values, b), rapport_10=max(o, 10) * rang((h.fin.clip(lower=0) / h.debut.clip(lower=10)).values, b), toutes_visites=max(0, oA + rang((hA.fin - hA.debut).values, b)))
        else: q.update({m: com for m in ("individuelle", "sans_correction", "seulement_agrandie", "rapport_1", "rapport_10", "toutes_visites")})
        Q[s] = dict(q, correction=rang((h.fin - h.debut).values, b), passe=o)
    return ap, pd.DataFrame(Q).T
NOMS = ["standard90", "standard95", "commune", "individuelle", "sans_correction", "seulement_agrandie", "rapport_1", "rapport_10", "toutes_visites"]
def bilan(ap, Q, G=.8, S=79, noms=NOMS):
    L = []
    for z, k in ap.groupby("zone"):
        w = k.y < S; t = k[w]; t = t[t.groupby("sid").y.transform("size") >= MINS]
        for m in noms: q = k.sid.map(Q[m]); p = (k.s <= q).groupby(k.sid).mean() < G; ps = (t.s <= q[t.index]).groupby(t.sid).mean() < G; p = p | ps.reindex(p.index).fillna(False).astype(bool); ok = k.pred - q >= S; ci = binomtest(int(p.sum()), len(p)).proportion_ci(); L.append(dict(zone=z, marge=m, Q=Q[m][k.sid.unique()].mean(), non=int(p.sum()), sites=len(p), pct=100 * p.mean(), bas=100 * ci.low, haut=100 * ci.high, non_sec=int(ps.sum()), sites_sec=len(ps), secs=int(w.sum()), seul=100 * (k.pred[w] >= S).mean(), faux_n=int((ok & w).sum()), faux=100 * (ok & w).sum() / w.sum(), clairs=100 * (ok & ~w).sum() / (~w).sum(), clairs_n=int(ok.sum()), secs_parmi=100 * (ok & w).sum() / max(1, ok.sum()), secs_parmi_seul=100 * (w & (k.pred >= S)).sum() / (k.pred >= S).sum()))
    return pd.DataFrame(L)
def differences(ap, Q, A="individuelle", B="standard95", G=.8, S=79, n=2000):
    """Difference A - B, intervalles a 95 % par reechantillonnage des blocs de 1 degre."""
    r, L = np.random.default_rng(0), []
    for z, k in ap.groupby("zone"):
        k = k.assign(b=np.floor(k.lat).astype(int).astype(str) + "_" + np.floor(k.lon).astype(int).astype(str)); w = k.y < S; sb = k.groupby("sid").b.first(); F = pd.DataFrame(dict(b=k.b, w=w * 1., h=~w * 1.)); u = {}; t = k[w]; t = t[t.groupby("sid").y.transform("size") >= MINS]
        for c, m in (("a", A), ("c", B)): q = k.sid.map(Q[m]); ok = k.pred - q >= S; F["f" + c], F["v" + c] = (ok & w) * 1., (ok & ~w) * 1.; u["s" + c] = ((t.s <= q[t.index]).groupby(t.sid).mean() < G) * 1.; u[c] = np.maximum(((k.s <= q).groupby(k.sid).mean() < G) * 1., u["s" + c].reindex(sb.index).fillna(0))
        g = F.groupby("b").sum(); g["u"], g["nu"] = (u["a"] - u["c"]).groupby(sb).sum(), u["a"].groupby(sb).size(); d = u["sa"] - u["sc"]; g["us"], g["ns"] = d.groupby(sb.reindex(d.index)).sum(), d.groupby(sb.reindex(d.index)).size(); g = g.fillna(0); V, c = g.values, list(g.columns); ix = {n_: i for i, n_ in enumerate(c)}
        def st(i): x = V[i].sum(0); return [100 * x[ix["u"]] / x[ix["nu"]], 100 * x[ix["us"]] / max(1, x[ix["ns"]]), 100 * (x[ix["fa"]] - x[ix["fc"]]) / max(1, x[ix["w"]]), 100 * (x[ix["va"]] - x[ix["vc"]]) / max(1, x[ix["h"]])]
        e = st(np.arange(len(V))); bs = np.percentile([st(r.integers(0, len(V), len(V))) for _ in range(n)], [2.5, 97.5], axis=0); L.append(dict(zone=z, **{a: "%.1f (%.1f to %.1f)" % (e[i], bs[0][i], bs[1][i]) for i, a in enumerate(("non", "non_sec", "faux", "clairs"))}))
    return pd.DataFrame(L)
JEUX = [(O, CE, ps_.calibration), (K0, CU, pc_.calibration), (U, CU, None)]
if __name__ == "__main__":
    J = JEUX; res = [marges(*j) for j in J]; R = pd.concat([bilan(a, q) for a, q in res]); R.to_csv(os.path.join(RES, "marge_individuelle.csv"), index=False); print(R[["zone", "marge", "Q", "non", "sites", "non_sec", "sites_sec", "seul", "faux", "faux_n", "clairs", "secs_parmi"]].round(1).to_string())
    D = pd.concat([differences(a, q) for a, q in res]); D.to_csv(os.path.join(RES, "marge_individuelle_differences.csv"), index=False); print(D.to_string())
    V = pd.concat([a.assign(**{m: a.sid.map(q[m]) for m in ("standard95", "commune", "individuelle", "passe", "correction")}) for a, q in res]); V[["zone", "sid", "date", "y", "pred", "s", "lat", "lon", "standard95", "commune", "individuelle", "passe", "correction"]].to_csv(os.path.join(DATA, "marge_individuelle_visites.csv.gz"), index=False)
    N = ["standard95", "commune", "individuelle"]
    T = pd.concat([bilan(*marges(x, pd.Timestamp("%d-01-01" % a), None), noms=N).assign(coupure=a) for x, A in ((E, (2006, 2007, 2010, 2012, 2014)), (K, (2008, 2011, 2016, 2018)), (U, (2008, 2011, 2016, 2018))) for a in A]); T.to_csv(os.path.join(RES, "marge_individuelle_dates.csv"), index=False)
    T = pd.concat([bilan(*marges(*j, n=n), noms=["individuelle"]).assign(visites=n) for j in J for n in (5, 10, 20, 40)]); T.to_csv(os.path.join(RES, "marge_individuelle_nombre.csv"), index=False); print(T[["zone", "visites", "Q", "non", "sites", "non_sec", "faux", "clairs"]].sort_values(["zone", "visites"]).round(1).to_string())
    T = pd.concat([bilan(*marges(*j, G=g, b=b), G=g, noms=N).assign(gamma=g, beta=b) for j in J for g, b in ((.8, .05), (.8, .1), (.8, .2), (.7, .1), (.9, .1))]); T.to_csv(os.path.join(RES, "marge_individuelle_parts.csv"), index=False); print(T[T.marge == "individuelle"][["zone", "gamma", "beta", "Q", "non", "sites", "non_sec", "faux", "clairs"]].sort_values(["zone", "gamma", "beta"]).round(1).to_string())
    T = pd.concat([bilan(*marges(*j, S=s), S=s, noms=N).assign(seuil=s) for j in J for s in range(70, 111, 5)] + [bilan(*marges(*j, S=79), S=79, noms=N).assign(seuil=79) for j in J]); T.to_csv(os.path.join(RES, "marge_individuelle_seuils.csv"), index=False); print(T[(T.marge == "individuelle") & T.zone.isin(["France", "California"])][["zone", "seuil", "Q", "non", "seul", "faux", "clairs", "secs_parmi"]].sort_values(["zone", "seuil"]).round(1).to_string())
    # petits sites, jamais utilises : marge commune seulement
    B = pd.read_csv(os.path.join(DATA, "satellite_blocs.csv.gz"), parse_dates=["date"]); B = B[B.cfg == "meteo + MODIS"].groupby(["country", "sid", "date"], as_index=False)[["y", "pred"]].mean(); M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz")); M["sid"] = M.country + "|" + M.site.astype(str); xy = M.groupby("sid")[["lat", "lon"]].first(); B = B.join(xy, on="sid"); B["s"] = B.pred - B.y; g0 = set(pd.read_csv(os.path.join(DATA, "europe_final.csv.gz")).sid); P = B[~B.sid.isin(g0)]; t = passe(E.assign(s=E.pred - E.y)); L = []
    for s, k in P.groupby("sid"): p = xy.loc[s]; pt = xy.reindex(t.index); f = ((pt.lat - p.lat).abs() <= .5) & ((pt.lon - p.lon).abs() <= .5); q = rang(t.tout[~f].dropna().values, .1); w = k.y < 79; L.append(dict(pays=k.country.iloc[0], sid=s, n=len(k), Q=q, proche=bool(((pt.lat - p.lat).abs().le(.5) & (pt.lon - p.lon).abs().le(.5)).any()), secs=int(w.sum()), ratees=int((w & (k.pred >= 79)).sum()), faux=int((w & (k.pred - q >= 79)).sum()), protege=(k.s <= q).mean() >= .8 and (w.sum() < MINS or (k.s[w] <= q).mean() >= .8), sc=(k.s**2).sum()))
    L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "petits_sites.csv"), index=False); print(L.groupby("pays").agg(sites=("sid", "size"), visites=("n", "sum"), Q=("Q", "mean"), proche=("proche", "sum"), secs=("secs", "sum"), ratees=("ratees", "sum"), faux=("faux", "sum")).round(1).to_string()); k = L[L.n >= 5]; print(k.groupby("pays").protege.agg(["sum", "size"]).to_string()); [print(z, "intervalle", binomtest(int(v["sum"]), int(v["size"])).proportion_ci()) for z, v in k.groupby("pays").protege.agg(["sum", "size"]).iterrows()]
