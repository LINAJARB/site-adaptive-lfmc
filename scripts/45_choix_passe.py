"""Choix de la forme de la marge, sur les annees passees seulement : tout ce qui suit la date de coupure de l'article est retire avant de commencer.
Le passe est lui-meme coupe a trois dates (40, 50 et 60 % des visites). Idees comparees : besoin passe, erreur moyenne, poids appris, besoin recalcule apres chaque visite, marge proportionnelle, lieux semblables, marge suivie.
Puis, avec la marge suivie : poids donne a l'erreur de la derniere visite, constant, lisse, ou qui diminue avec le temps ecoule."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); S, MIN = 79, 10
def simple(e, q, pas, cible=.05):
    o = []
    for a in e: o.append(q); q = max(0., q + pas * ((a > q) - cible))
    return np.array(o)
def table(c, col):
    L = {}
    for s, k in c.groupby("sid"):
        if len(k) < MIN: continue
        e, y, p = k[col].values, k.y.values, k.pred.values; h = len(e) // 2; L[s] = dict(tout=m.besoin(e, y, .8, S), v1=m.besoin(e[:h], y[:h], .8, S), v2=m.besoin(e[h:], y[h:], .8, S), b=e.mean(), b1=e[:h].mean())
    return pd.DataFrame(L).T.astype(float)
def essai(x, C, beta=.1):
    x = x.assign(l=np.log(x.pred / x.y.clip(lower=1))).sort_values(["sid", "date"]).reset_index(drop=True); av, ap = x[x.date < C], x[x.date >= C]; ap = ap[ap.groupby("sid").y.transform("size") >= MIN].copy(); xy = x.groupby("sid")[["lat", "lon"]].first(); T, TL = table(av, "s"), table(av, "l"); cv = av.groupby("sid").pred.agg(["mean", "std", lambda v: np.quantile(v, .1)]); cv.columns = ["a", "b", "c"]; R = []
    for s, k in ap.groupby("sid"):
        p = xy.loc[s]; q = xy.reindex(T.index); i = ~(((q.lat - p.lat).abs() <= .5) & ((q.lon - p.lon).abs() <= .5)); t, tl = T[i], TL[i]; h, hl = t.dropna(subset=["v1", "v2"]), tl.dropna(subset=["v1", "v2"]); com = m.rang(t.tout.dropna().values, beta); d = m.rang((h.v2 - h.v1).values, beta); n = len(k); un = np.ones(n); st = m.rang(av[av.sid.isin(t.index)].s.values, .05); own = s in T.index and T.tout[s] == T.tout[s]; q0 = max(0, T.tout[s] + d) if own else com; o = dict(standard95=st * un, commune=com * un, depart=q0 * un)
        o["erreur_moyenne"] = un * (max(0, T.b[s] + m.rang((h.v2 - h.b1).values, beta)) if own else com)
        A, y = np.c_[np.ones(len(h)), h.v1, h.b1], h.v2.values; W = np.linalg.pinv(A); w = W @ y; r = (y - A @ w) / np.clip(1 - np.einsum("ij,ji->i", A, W), .05, None); o["poids_appris"] = un * (max(0, w @ [1, T.tout[s], T.b[s]] + m.rang(r, beta)) if own else com)
        a = av[av.sid == s]; e, yy, n0 = np.r_[a.s.values, k.s.values], np.r_[a.y.values, k.y.values], len(a); o["besoin_recalcule"] = np.array([max(0, m.besoin(e[:n0 + g], yy[:n0 + g], .8, S) + d) if n0 + g >= MIN else com for g in range(n)])
        ql = max(0, TL.tout[s] + m.rang((hl.v2 - hl.v1).values, beta)) if own else max(0, m.rang(tl.tout.dropna().values, beta)); o["proportionnelle"] = k.pred.values * (1 - np.exp(-ql))
        c = cv.loc[t.index]; z = (((c - cv.loc[s]) / c.std())**2).sum(axis=1) if s in cv.index and cv.loc[s].notna().all() else None; o["lieux_semblables"] = un * (com if z is None else max(0, m.rang(t.tout[z.nsmallest(max(12, len(z) // 4)).index].dropna().values, beta)))
        for g in (2, 3, 5, 8, 10): o["suivie_%d" % g] = simple(k.s.values, q0, g)
        R.append(pd.DataFrame(o, index=k.index))
    return ap, pd.concat(R)
if __name__ == "__main__":
    L = []
    for x, C in ((m.O, m.CE), (m.K0, m.CU), (m.U[m.U.zone != "California, published"], m.CU)):
        x = x[x.date < C]
        for q in (.4, .5, .6): a, Q = essai(x, x.date.quantile(q)); L.append(f.bilan(a, {c: Q[c] for c in Q}).assign(part=q))
    L = pd.concat(L)
    # poids de la derniere erreur : 0 = carte seule
    K = []
    def corrige(x, poids, genre):
        x = f.trie(x); b, e, j = np.zeros(len(x)), (x.pred - x.y).values, f.jours(x.date)
        for i in x.groupby("sid").indices.values():
            v = e[i]
            if genre == "constant": b[i[1:]] = poids * v[:-1]
            if genre == "diminue": b[i[1:]] = poids * np.exp(-np.diff(j[i]) / 120) * v[:-1]
            if genre == "lisse":
                c = 0.
                for t, a in zip(i, v): b[t] = c; c += poids * (a - c)
        return x.assign(pred=x.pred - b, s=x.pred - b - x.y)
    for x, C in ((m.O, m.CE), (m.K0, m.CU), (m.U[m.U.zone != "California, published"], m.CU)):
        x = x[x.date < C]
        for g, w in [("constant", w) for w in (0, .25, .5, .75, 1)] + [("lisse", .3), ("lisse", .5), ("diminue", .75)]:
            z = corrige(x, w, g)
            for q in (.4, .5, .6): a, Q = m.marges(z, x.date.quantile(q), None); a = f.trie(a); v = pd.concat([pd.Series(simple(k.s.values, float(Q.individuelle[s]), 5), index=k.index) for s, k in a.groupby("sid", sort=False)]); K.append(f.bilan(a, {"%s_%d" % (g, 100 * w): v}).assign(part=q))
    K = pd.concat(K); K.to_csv(os.path.join(RES, "choix_poids.csv"), index=False); print(K.groupby(["marge", "zone"], sort=False)[["rmse", "pct", "clairs"]].mean().unstack("zone").round(1).to_string())
    # age limite de la derniere mesure, quand toutes les visites sont faites, une sur cinq dans les places humides avec marge, ou aucune
    A = []
    for num, (x, C) in enumerate(((m.O, m.CE), (m.K0, m.CU), (m.U[m.U.zone != "California, published"], m.CU))):
        x = f.trie(x[x.date < C]); u = np.random.default_rng(num).random(len(x))
        for q in (.4, .5, .6):
            c = x.date.quantile(q); Qc = m.marges(x, c, None)[1]; dc = Qc.individuelle.astype(float); d0 = f.depart_site(f.departs(m, x, c, None), Qc); x1 = x[x.sid.isin(Qc.index)]; v = u[x.sid.isin(Qc.index).values]
            for nom, t in (("toutes", None), ("un_sur_cinq", v < .2), ("aucun", v < 0)):
                A.append(f.un(f.suivre(x1, c, dc, mode="carte", cle=t), "carte").assign(part=q, controles=nom)); A.append(f.un(f.suivre(x1, c, d0, mode="corrigee", cle=t), "corrigee").assign(part=q, controles=nom))
                for g in (10, 21, 35, 60): A.append(f.un(f.suivre(x1, c, d0, dc, age=g, cle=t), "age_%d" % g).assign(part=q, controles=nom))
    A = pd.concat(A); A.to_csv(os.path.join(RES, "choix_age.csv"), index=False); print(A.groupby(["controles", "marge", "zone"], sort=False)[["pct", "clairs"]].mean().unstack("zone").round(1).to_string())
    L.to_csv(os.path.join(RES, "choix_passe.csv"), index=False); print(L.groupby(["zone", "marge"], sort=False)[["Q", "non", "non_sec", "sites", "pct", "faux", "clairs"]].mean().round(1).to_string())
