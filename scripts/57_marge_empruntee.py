"""Methode conforme en ligne qui emprunte les erreurs recentes des autres sites, adaptee de W-TQA (Tu et Giesecke, 2026) et de Lin et al. (2022).
Marge d'un site a une date : quantile pondere des dernieres erreurs connues des autres sites de la region (visites faites depuis FEN jours au plus). Poids : noyau gaussien (largeur 0,6) sur des profils centres reduits, faits de la moyenne courante de la carte, de la latitude et de la longitude. Le site lui-meme compte pour une erreur infinie de poids 1.
Niveau propre au site : apres chaque visite faite, niveau + GAMMA * (0,05 - depassement). Sans visite, il ne change pas. Si le niveau passe sous le poids du site, la marge est la plus grande erreur connue.
Deux versions : sur la carte seule, puis a la place de la marge de l'article (correction par la derniere visite et accord des deux estimations apres 21 jours).
FEN et GAMMA sont choisis sur le passe (trois coupures, comme le script 45) : parmi les reglages a un point au plus du plus petit pourcentage moyen de sites non proteges, celui qui reconnait le plus de visites humides."""
import os, sys, time, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from multiprocessing import Pool
def mod(n):
    sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, CIBLE, POIDS, AGE, H, N = 79, .05, .75, 21, .6, 100
def quantile(e, w, niveau):
    if not len(e): return 1e6
    t = w.sum() + 1.; o = np.argsort(e); i = np.searchsorted(np.cumsum(w[o]) / t, 1 - max(niveau, 1. / t) - 1e-12); return max(0., e[o[min(i, len(e) - 1)]])
def panel(x, C, version, fen, gamma, u=None):
    """x : toutes les visites d'une region. u : pour chaque visite, True si elle est faite meme quand la place est declaree humide avec marge. Renvoie les visites d'apres C."""
    x = x.sort_values(["date", "sid"]).reset_index(); k, sid = pd.factorize(x.sid); K = len(sid); J, p, y = x.date.values.astype("datetime64[D]").astype(int), x.pred.values, x.y.values; ap = (x.date >= C).values; xy = x.groupby(k)[["lat", "lon"]].first().values; prof = np.c_[np.zeros(K), xy]; nb = np.zeros(K); vu = np.zeros(K, bool); jour = np.full(K, -10**6); ec, em, dy, dp = np.zeros(K), np.zeros(K), np.zeros(K), np.zeros(K); nc, nm = np.full(K, CIBLE), np.full(K, CIBLE); est, q, fa = np.empty(len(x)), np.empty(len(x)), np.ones(len(x), bool); u = None if u is None else u[x["index"].values]
    bornes = np.r_[0, np.flatnonzero(np.diff(J)) + 1, len(x)]
    for a, b in zip(bornes[:-1], bornes[1:]):
        for i in range(a, b): s = k[i]; nb[s] += 1; prof[s, 0] += (p[i] - prof[s, 0]) / nb[s]; vu[s] = True
        ec_ = np.where(vu.sum() > 1, prof[vu].std(0), 1.); ec_[ec_ == 0] = 1.; actif = jour >= J[a] - fen; maj = []
        for i in range(a, b):
            s = k[i]; f = actif.copy(); f[s] = False; g = np.flatnonzero(f); w = np.exp(-(((prof[g] - prof[s]) / ec_)**2).mean(1) / (2 * H * H)); qm = quantile(em[g], w, nm[s]); connu = jour[s] > -10**6
            if version == "carte": e, qq, qc = p[i], qm, qm
            else: e = p[i] - POIDS * (dp[s] - dy[s]) if connu else p[i]; qc = quantile(ec[g], w, nc[s]); qq = qc if connu and J[i] - jour[s] <= AGE else max(qc, e - p[i] + qm)
            est[i], q[i] = e, qq
            if u is not None and ap[i]: fa[i] = e - qq < S or u[i]
            if fa[i]: maj.append((s, i, e, qc, qm))
        for s, i, e, qc, qm in maj: jour[s] = J[i]; ec[s], em[s], dy[s], dp[s] = e - y[i], p[i] - y[i], y[i], p[i]; nc[s] += gamma * (CIBLE - (e - y[i] > qc)); nm[s] += gamma * (CIBLE - (p[i] - y[i] > qm))
    return x.assign(carte=p, pred=est, s=est - y, q=q, faite=fa)[ap].sort_values(["sid", "date"]).reset_index(drop=True)
m = f = co = None; X = {}
def prepare():
    global m, f, co
    m, f, co = mod("39_marge_individuelle"), mod("44_marge_suivie"), mod("51_effort_egal").court
    for num, (x, C, calib) in enumerate(m.JEUX):
        x = f.trie(x); n = x[x.date >= C].groupby("sid").size(); juges = set(n.index[n >= m.MINI]); x1 = x[x.sid.isin(juges)]
        for z in x.zone.unique():
            if z != "California, published": X[z] = (num, x[x.zone == z].copy(), C, juges, len(x1), {i: j for j, i in enumerate(x1.index)})
def bilan(d, juges): return co(f, d[d.sid.isin(juges)].reset_index(drop=True)).iloc[0].to_dict()
def passe(a):
    z, v, fen, g, q = a; num, x, C, _, _, _ = X[z]; x = x[x.date < C]; c = x.date.quantile(q); n = x[x.date >= c].groupby("sid").size(); r = bilan(panel(x, c, v, fen, g), set(n.index[n >= m.MINI])); return dict(zone=z, version=v, fen=fen, gamma=g, part=q, non=100 * r["non"] / r["sites"], clairs=r["clairs"], faux=r["faux"])
def futur(a):
    z, v, fen, g, nom, s, i = a; num, x, C, juges, n1, pos = X[z]; u = None
    if s is not None: r = np.random.default_rng([num, i]).random(n1); r2 = np.random.default_rng([num, i, 1]).random(len(x)); u = pd.Series([r[pos[k]] if k in pos else t for k, t in zip(x.index, r2)], index=x.index).lt(s); u = u.reindex(range(int(x.index.max()) + 1), fill_value=False).values
    return dict(bilan(panel(x, C, v, fen, g, u), juges), version=v, reglage=nom, controles={None: "toutes", .2: "un_sur_cinq", 0.: "aucun"}[s], tirage=i)
def ecarts(CH):
    """Regle de l'article moins marge empruntee, memes visites et memes tirages. Points, avec intervalles a 95 % par reechantillonnage des blocs de 1 degre."""
    L = []
    for z, (num, x, C, juges, n1, pos) in X.items():
        x0 = f.trie(m.JEUX[num][0]); cal = m.JEUX[num][2]; Qc = m.marges(x0, C, cal)[1]; d0, dc = f.depart_site(f.departs(m, x0, C, cal), Qc), Qc.individuelle.astype(float); x1 = x0[x0.sid.isin(Qc.index)].reset_index(drop=True); iz = (x1.zone == z).values; a1 = x1[iz].reset_index(drop=True)
        ordre = x[x.sid.isin(juges)].sort_values(["sid", "date"]).index; v, fen, g = "regle", int(CH["regle"][0]), CH["regle"][1]
        for nom, tir in (("toutes", (None,)), ("un_sur_cinq", range(N))):
            U = P_ = 0.; 
            for i in tir:
                if i is None: ca = u = None
                else: ca = np.random.default_rng([num, i]).random(len(x1))[iz] < .2; w = np.random.default_rng([num, i, 1]).random(len(x)) < .2; u = np.zeros(int(x.index.max()) + 1, bool); u[x.index] = w; u[ordre] = ca
                A = f.suivre(a1, C, d0, dc, cle=ca); B = panel(x, C, v, fen, g, u); B = B[B.sid.isin(juges)].reset_index(drop=True); assert (A.sid.values == B.sid.values).all() and (A.y.values == B.y.values).all()
                h = A.y >= S; W_ = lambda d: np.c_[(d.pred - d.q >= S) & h, (d.pred - d.q >= S) & ~h, ~d.faite].astype(float); U = U + (W_(A) - W_(B)) / len(tir); P_ = P_ + (f.non_proteges(A, A.q)[0].astype(float) - f.non_proteges(B, B.q)[0].astype(float)) / len(tir)
            b = np.floor(A.lat).astype(int).astype(str) + "_" + np.floor(A.lon).astype(int).astype(str); V = pd.DataFrame(np.c_[U, h, ~h, np.ones(len(A))].astype(float)).groupby(b.values).sum(); s = b.groupby(A.sid).first(); V["p"] = P_.groupby(s.reindex(P_.index).values).sum(); V["n"] = P_.groupby(s.reindex(P_.index).values).size(); V = V.values; r = np.random.default_rng(0); T = V[r.integers(0, len(V), (2000, len(V)))].sum(1); o = dict(zone=z, controles=nom)
            for c, j, k in (("clairs", 0, 3), ("faux", 1, 4), ("evitees", 2, 5), ("non", 6, 7)): q = np.nanpercentile(100 * T[:, j] / T[:, k], [2.5, 97.5]); o[c] = "%.1f (%.1f to %.1f)" % (100 * V[:, j].sum() / V[:, k].sum(), q[0], q[1])
            L.append(o); print(o, flush=True)
    pd.DataFrame(L).to_csv(os.path.join(RES, "marge_empruntee_differences.csv"), index=False)
if __name__ == "__main__":
    t0 = time.time(); prepare(); P = Pool(2, initializer=prepare)   # sous Windows, chaque processus doit charger les donnees lui-meme
    A = pd.DataFrame(P.map(passe, [(z, v, w, g, q) for z in sorted(X, key=lambda z: -len(X[z][1])) for v in ("carte", "regle") for w in (30, 90, 365) for g in (.005, .01, .02, .05) for q in (.4, .5, .6)], chunksize=1)); A.to_csv(os.path.join(RES, "emprunt_choix.csv"), index=False)
    B = A.groupby(["version", "fen", "gamma", "zone"])[["non", "clairs", "faux"]].mean().groupby(["version", "fen", "gamma"]).mean(); print(B.round(1).to_string(), "%.0f s" % (time.time() - t0), flush=True); CH = {}
    for v in ("carte", "regle"): b = B.loc[v]; CH[v] = b[b.non <= b.non.min() + 1].clairs.idxmax()
    print("choix", CH, flush=True); J = [(z, v, int(CH[v][0]), CH[v][1], "choisi", s, i) for z in sorted(X, key=lambda z: -len(X[z][1])) for v in ("carte", "regle") for s in (None, .2, 0.) for i in range(N if s == .2 else 1)]
    T = pd.DataFrame(P.map(futur, J, chunksize=1)).assign(fen=lambda d: d.version.map(lambda v: CH[v][0]), gamma=lambda d: d.version.map(lambda v: CH[v][1])); T.to_csv(os.path.join(RES, "emprunt_tirages.csv"), index=False)
    q = T.groupby(["zone", "version", "controles"])[["non", "non_sec", "faux", "clairs", "evitees"]]; q = pd.concat([q.quantile([.025], interpolation="nearest"), q.quantile([.5], interpolation="higher"), q.quantile([.975], interpolation="nearest")]).sort_index().unstack(); q.columns = ["%s_%s" % (a, {.025: "bas", .5: "med", .975: "haut"}[b]) for a, b in q.columns]; q = q.join(T.groupby(["zone", "version", "controles"])[["sites", "fen", "gamma"]].first()).reset_index(); q.to_csv(os.path.join(RES, "marge_empruntee.csv"), index=False)
    pd.set_option("display.width", 250); print(q[["zone", "version", "controles", "non_bas", "non_med", "non_haut", "non_sec_med", "faux_med", "clairs_med", "evitees_med", "sites"]].round(1).to_string(), "%.0f s" % (time.time() - t0))
    ecarts(CH)
