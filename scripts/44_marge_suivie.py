"""Regle complete : estimation corrigee par la derniere mesure du site, deux marges suivies, une limite basse.
1. Estimation corrigee : carte - POIDS * (erreur de la carte a la derniere visite connue).
2. Marges de depart, script 39 : une pour l'estimation corrigee, une pour la carte seule (besoin passe + correction conforme, ou marge commune sans passe).
3. Limite basse : estimation corrigee - sa marge tant que la derniere mesure a AGE jours ou moins ; ensuite, la plus basse des deux limites (corrigee et carte).
4. Suivi : apres chaque visite, chaque marge monte de PAS * (1 - CIBLE) si son erreur l'a depassee et baisse de PAS * CIBLE sinon.
Un lieu est humide avec marge si sa limite basse atteint le seuil. POIDS, AGE, PAS et CIBLE sont choisis sur les annees passees seulement (script 45)."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import binomtest
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
POIDS, AGE, PAS, CIBLE, S, G, MINS = .75, 21, 5., .05, 79, .8, 5
def marche(p, y, j, n0, q0, m0=0., poids=POIDS, age=AGE, mode="regle", pas=PAS, cible=CIBLE, tau=S, vu=None, delai=1, plafond=None):
    """Un site, visites dans l'ordre. p : carte, y : terrain, j : jours, n0 : premiere visite jugee, q0 et m0 : marges de depart de l'estimation choisie et de la carte.
    mode : regle (complete), corrigee, carte ou mesure (une seule marge). delai : age minimal (jours) d'une mesure pour etre connue. plafond : au-dela de cet age (jours), ou sans mesure, la place est a verifier (sert a la derniere mesure, script 55).
    vu(i) : la visite i est faite meme si la place est declaree humide avec marge (None : toutes les visites sont faites). Renvoie estimation, estimation - limite basse, visites faites."""
    n = len(p); p, y, j = [np.asarray(v).tolist() for v in (p, y, j)]; est, q, qe, qm, faite, a, dern = [0.] * n, [np.nan] * n, [0.] * n, [0.] * n, [True] * n, 0, -1
    for t in range(n):
        while a < t and j[a] <= j[t] - delai:
            if faite[a]:
                dern = a
                if a >= n0: q0 = max(0., q0 + pas * ((est[a] - y[a] > qe[a]) - cible)); m0 = max(0., m0 + pas * ((p[a] - y[a] > qm[a]) - cible))
            a += 1
        est[t] = p[t] if dern < 0 or mode == "carte" else y[dern] if mode == "mesure" else p[t] - poids * (p[dern] - y[dern]); qe[t], qm[t] = q0, m0
        if t >= n0:
            q[t] = q0
            if mode == "regle" and (dern < 0 or j[t] - j[dern] > age): q[t] = max(q0, est[t] - p[t] + m0)
            if plafond is not None and (dern < 0 or j[t] - j[dern] > plafond): q[t] = 1e6
            faite[t] = vu is None or est[t] - q[t] < tau or vu(t)
    return np.array(est, float), np.array(q, float), np.array(faite, bool)
def trie(x): return x.sort_values(["sid", "date"]).reset_index(drop=True)
def jours(d): return d.values.astype("datetime64[D]").astype(int)
def estime(x, mode="corrigee", **k):
    """Estimations de toutes les visites (sans marge), pour calculer les besoins passes."""
    x = trie(x); e = np.empty(len(x)); J = jours(x.date)
    for i in x.groupby("sid").indices.values(): e[i] = marche(x.pred.values[i], x.y.values[i], J[i], len(i), 0., mode=mode, **k)[0]
    return x.assign(pred=e, s=e - x.y.values)
def suivre(x, C, depart, carte=None, cle=None, **k):
    """x : toutes les visites (carte), depart et carte : marges de depart par site. Renvoie les visites jugees : estimation (pred), son erreur (s), distance a la limite basse (q). cle : tirage des controles par visite."""
    x = trie(x); x = x[x.sid.isin(depart.index)].reset_index(drop=True); J, ap = jours(x.date), (x.date >= C).values; e, q, v = np.empty(len(x)), np.empty(len(x)), np.ones(len(x), bool); carte = depart if carte is None else carte
    if k.get("mode") == "carte" and k.get("pas") == 0: e, q = x.pred.values.copy(), x.sid.map(depart).values.astype(float)
    else:
        for s, i in x.groupby("sid").indices.items(): e[i], q[i], v[i] = marche(x.pred.values[i], x.y.values[i], J[i], int((~ap[i]).sum()), float(depart[s]), float(carte[s]), vu=None if cle is None else (lambda t, i=i: cle[i[t]]), **k)
    return x.assign(carte=x.pred, pred=e, s=e - x.y.values, q=q, faite=v)[ap].reset_index(drop=True)
def non_proteges(k, q, s=S, g=G):
    t = k[k.y < s]; t = t[t.groupby("sid").y.transform("size") >= MINS]; ps = (t.s <= q[t.index] + 1e-9).groupby(t.sid).mean() < g; p = (k.s <= q + 1e-9).groupby(k.sid).mean() < g; return p | ps.reindex(p.index).fillna(False).astype(bool), ps
def bilan(x, Q, s=S):
    L = []
    for z, k in x.groupby("zone"):
        w = k.y < s
        for m, v in Q.items(): q = v[k.index]; p, ps = non_proteges(k, q, s); ok = k.pred - q >= s; ci = binomtest(int(p.sum()), len(p)).proportion_ci(); L.append(dict(zone=z, marge=m, Q=q.mean(), non=int(p.sum()), sites=len(p), pct=100 * p.mean(), bas=100 * ci.low, haut=100 * ci.high, non_sec=int(ps.sum()), sites_sec=len(ps), secs=int(w.sum()), faux_n=int((ok & w).sum()), faux=100 * (ok & w).sum() / max(1, w.sum()), clairs=100 * (ok & ~w).sum() / (~w).sum(), clairs_n=int(ok.sum()), secs_parmi=100 * (ok & w).sum() / max(1, ok.sum()), depassements=100 * (k.s > q).mean(), rmse=(k.s**2).mean()**.5, seul=100 * (k.pred[w] >= s).mean(), humides_vus=100 * (k.pred[~w] >= s).mean()))
    return pd.DataFrame(L)
def un(d, nom, s=S): b = bilan(d, {nom: d.q}, s); b["evitees"] = b.zone.map(100 * (~d.faite).groupby(d.zone).mean()); return b
def difference(a, c, n=2000):
    """Difference a - c en points, avec intervalle a 95 % par reechantillonnage des blocs de 1 degre : sites non proteges, places humides reconnues. Memes visites dans a et c."""
    assert (a.sid.values == c.sid.values).all() and (a.y.values == c.y.values).all()
    r = np.random.default_rng(0); b = np.floor(a.lat).astype(int).astype(str) + "_" + np.floor(a.lon).astype(int).astype(str); bs = b.groupby(a.sid).first(); d = non_proteges(a, a.q)[0].astype(float) - non_proteges(c, c.q)[0].astype(float); h = a.y >= S; e = ((a.pred - a.q >= S) & h).astype(float) - ((c.pred - c.q >= S) & h); V = pd.DataFrame(dict(u=d.groupby(bs).sum(), n=d.groupby(bs).size(), c=e.groupby(b).sum(), h=h.groupby(b).sum())).values.astype(float)
    f = lambda i: (100 * V[i, 0].sum() / V[i, 1].sum(), 100 * V[i, 2].sum() / V[i, 3].sum()); e = f(np.arange(len(V))); q = np.nanpercentile([f(r.integers(0, len(V), len(V))) for _ in range(n)], [2.5, 97.5], axis=0); return ["%.1f (%.1f to %.1f)" % (e[i], q[0, i], q[1, i]) for i in (0, 1)]
def departs(m, x, C, calib, Sx=S, **k):
    """Marges de depart apprises sur les erreurs passees de l'estimation choisie (k)."""
    return m.marges(estime(x, **k), C, (lambda la, lo: estime(calib(la, lo), **k)) if calib else None, S=Sx)[1]
def depart_site(Qe, Qc): return Qe.individuelle.where(Qe.passe.notna(), Qc.commune.reindex(Qe.index)).astype(float)
if __name__ == "__main__":
    m = mod("39_marge_individuelle"); GR = [round(a, 4) for a in np.r_[np.arange(.01, .15, .005), np.arange(.15, .701, .01)]]; B, D, V, F, H, T, P, C_, A, R_ = [], [], [], [], [], [], [], [], [], []
    for num, (x, C, calib) in enumerate(m.JEUX):
        x = trie(x); ap, Qc = m.marges(x, C, calib, niveaux=GR); Qe = departs(m, x, C, calib); Qm = departs(m, x, C, calib, mode="mesure"); d0, dc, dm = depart_site(Qe, Qc), Qc.individuelle.astype(float), depart_site(Qm, Qc); sans = Qe.passe.isna()
        x = x[x.sid.isin(Qc.index)].reset_index(drop=True); u = np.random.default_rng(num).random(len(x)); fixe = lambda dep, **k: suivre(x, C, dep.astype(float), pas=0., **k)
        ctl = lambda t, **k: suivre(x, C, d0, dc, cle=t, **k)
        W = dict(standard95=fixe(Qc.standard95, mode="carte"), commune=fixe(Qc.commune, mode="carte"), depart_carte=fixe(dc, mode="carte"), suivie_carte=suivre(x, C, dc, mode="carte"), mesure=suivre(x, C, dm, mode="mesure"), standard95_corrigee=fixe(Qe.standard95, mode="corrigee"), corrigee=suivre(x, C, d0, mode="corrigee"), depart=suivre(x, C, d0, dc, pas=0.), regle=suivre(x, C, d0, dc), standard_suivie=suivre(x, C, Qe.standard95.astype(float), Qc.standard95.astype(float)), commune_suivie=suivre(x, C, Qe.commune.astype(float), Qc.commune.astype(float)))
        for n, t in (("un_sur_deux", u < .5), ("un_sur_cinq", u < .2), ("aucun", u < 0)): W[n] = ctl(t); W["corrigee_" + n] = ctl(t, mode="corrigee"); W["carte_" + n] = suivre(x, C, dc, mode="carte", cle=t); W["mesure_" + n] = suivre(x, C, dm, mode="mesure", cle=t)
        b = pd.concat([un(d, n) for n, d in W.items()]); B.append(b.assign(groupe="tous")); ind = W["regle"]
        for g, f in (("avec passe", ~sans), ("sans passe", sans)): B.append(pd.concat([un(W[n][W[n].sid.map(f)], n) for n in ("standard95", "suivie_carte", "mesure", "regle")]).assign(groupe=g))
        st = pd.concat([un(fixe(Qc["std_%.3f" % a], mode="carte"), "std_%.3f" % a) for a in GR])
        for z in ind.zone.unique():
            i = b[(b.zone == z) & (b.marge == "regle")].iloc[0]; a = st[st.zone == z]; a = a.iloc[(a.clairs - i.clairs).abs().values.argmin()]; F.append(dict(zone=z, niveau=a.marge, Q=a.Q, clairs=a.clairs, non=a.non, non_sec=a.non_sec, faux=a.faux, ind_clairs=i.clairs, ind_non=i.non, ind_non_sec=i.non_sec, ind_faux=i.faux, sites=i.sites, sites_sec=i.sites_sec))
            for na, nc in (("regle", "standard95"), ("regle", "suivie_carte"), ("regle", "mesure"), ("regle", "corrigee"), ("regle", "depart"), ("regle", "standard_suivie"), ("regle", "commune_suivie"), ("suivie_carte", "standard95"), ("un_sur_cinq", "standard95"), ("un_sur_cinq", "carte_un_sur_cinq"), ("aucun", "standard95")): e = difference(W[na][W[na].zone == z], W[nc][W[nc].zone == z]); D.append(dict(zone=z, comparaison=na + " - " + nc, non=e[0], clairs=e[1]))
        for pas in (2, 3, 5, 8, 10): P.append(un(suivre(x, C, d0, dc, pas=pas), "regle").assign(pas=pas, cible=CIBLE, poids=POIDS, age=AGE))
        for c in (.02, .10): P.append(un(suivre(x, C, d0, dc, cible=c), "regle").assign(pas=PAS, cible=c, poids=POIDS, age=AGE))
        for w in (.5, 1.): P.append(un(suivre(x, C, depart_site(departs(m, x, C, calib, poids=w), Qc), dc, poids=w), "regle").assign(pas=PAS, cible=CIBLE, poids=w, age=AGE))
        for g in (10, 35): P.append(un(suivre(x, C, d0, dc, age=g), "regle").assign(pas=PAS, cible=CIBLE, poids=POIDS, age=g))
        # age minimal de la derniere mesure connue
        for l in (1, 14, 30, 60, 200):
            for n, k in (("suivie_carte", dict(mode="carte")), ("mesure", dict(mode="mesure")), ("regle", {})): q = dc if n == "suivie_carte" else depart_site(departs(m, x, C, calib, delai=l, **k), Qc); A.append(un(suivre(x, C, q, dc, delai=l, **k), n).assign(delai=l))
        # part de l'erreur qui se retrouve a la visite suivante, selon le temps ecoule (annees passees)
        k = x[x.date < C].assign(e=lambda d: d.pred - d.y); k["e0"], k["dt"] = k.groupby("sid").e.shift(), k.groupby("sid").date.diff().dt.days
        for z, g in k.dropna(subset=["e0"]).groupby("zone"):
            for lo, hi in ((0, 8), (8, 16), (16, 35), (35, 100), (100, 400)): h = g[(g.dt > lo) & (g.dt <= hi)]; R_.append(dict(zone=z, de=lo, a=hi, n=len(h), pente=(h.e * h.e0).sum() / max(1e-9, (h.e0**2).sum())))
        V.append(ind.rename(columns={"pred": "corrigee"}).rename(columns={"carte": "pred"}).assign(limite=ind.pred - ind.q, individuelle=W["corrigee"].q, un_sur_cinq=W["un_sur_cinq"].faite, standard95=W["standard95"].q, commune=W["commune"].q, depart=ind.sid.map(d0), depart_carte=ind.sid.map(dc), suivie_carte=W["suivie_carte"].q, mesure=W["mesure"].pred, marge_mesure=W["mesure"].q, passe=ind.sid.map(Qe.passe), correction=ind.sid.map(Qe.correction)))
        for s, z in W["corrigee"].groupby("sid"): mx = max(z.q.iloc[0], z.s.max() + PAS); H.append(dict(zone=z.zone.iloc[0], sid=s, n=len(z), depassements=(z.s > z.q).mean(), depassements_regle=(ind.s[z.index] > ind.q[z.index]).mean(), borne=CIBLE + (mx - z.q.iloc[0]) / (PAS * len(z))))
        for s in list(range(70, 111, 5)): Qs = m.marges(x, C, calib, S=s)[1]; T.append(un(suivre(x, C, depart_site(departs(m, x, C, calib, Sx=s), Qs), Qs.individuelle.astype(float), tau=s), "regle", s).assign(seuil=s))
        print("jeu", num, flush=True)
    for x0, AN in ((m.E, (2006, 2007, 2010, 2012, 2014)), (m.K, (2008, 2011, 2016, 2018)), (m.U, (2008, 2011, 2016, 2018))):
        x0 = x0.assign(s=x0.pred - x0.y)
        for a in AN: c = pd.Timestamp("%d-01-01" % a); Qc = m.marges(x0, c, None)[1]; C_.append(pd.concat([un(suivre(x0, c, Qc.standard95.astype(float), pas=0., mode="carte"), "standard95"), un(suivre(x0, c, depart_site(departs(m, x0, c, None), Qc), Qc.individuelle.astype(float)), "regle")]).assign(coupure=a))
    for n, d in (("marge_suivie", pd.concat(B)), ("marge_suivie_egal", pd.DataFrame(F)), ("marge_suivie_differences", pd.DataFrame(D)), ("marge_suivie_reglages", pd.concat(P)), ("marge_suivie_garantie", pd.DataFrame(H)), ("marge_suivie_seuils", pd.concat(T)), ("marge_suivie_dates", pd.concat(C_)), ("marge_suivie_age", pd.concat(A)), ("erreur_suivante", pd.DataFrame(R_))): d.to_csv(os.path.join(RES, n + ".csv"), index=False)
    pd.concat(V)[["zone", "sid", "date", "y", "pred", "corrigee", "mesure", "lat", "lon", "standard95", "commune", "suivie_carte", "marge_mesure", "depart", "depart_carte", "individuelle", "limite", "un_sur_cinq", "passe", "correction"]].to_csv(os.path.join(DATA, "marge_suivie_visites.csv.gz"), index=False)
    pd.set_option("display.width", 250); B = pd.concat(B); print(B[["groupe", "zone", "marge", "rmse", "seul", "humides_vus", "Q", "non", "sites", "non_sec", "sites_sec", "faux_n", "faux", "clairs", "secs_parmi", "depassements", "evitees"]].round(1).to_string()); print(pd.DataFrame(F).round(1).to_string()); print(pd.DataFrame(D).to_string()); H = pd.DataFrame(H); print("garantie respectee partout", bool(((H.depassements <= H.borne + 1e-9) & (H.depassements_regle <= H.depassements + 1e-9)).all())); h = H[H.n >= 50]; print(h.groupby("zone").agg(sites=("n", "size"), dep_max=("depassements", "max"), dep_med=("depassements", "median")).round(3).to_string(), len(h), (h.depassements_regle <= .1).mean())
    A = pd.concat(A); print(A[["zone", "delai", "marge", "rmse", "non", "sites", "faux", "clairs"]].sort_values(["zone", "delai"]).round(1).to_string()); print(pd.DataFrame(R_).round(2).to_string())
    P = pd.concat(P); print(P[["zone", "pas", "cible", "poids", "age", "Q", "non", "non_sec", "faux", "clairs"]].sort_values(["zone", "cible", "pas"]).round(1).to_string()); C_ = pd.concat(C_); print(C_[["zone", "coupure", "marge", "non", "sites", "non_sec", "faux", "clairs"]].round(1).to_string())
