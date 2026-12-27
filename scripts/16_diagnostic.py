"""Diagnostic des annonces "humide" douteuses. Transpose l'idee de l'article hyperspectral (courbes de difficulte, categories, descripteurs melanges).
Score a un seul cote : s = prediction - mesure. Un grand s est l'erreur dangereuse (plus sec qu'annonce)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
S79 = 79; J = 30; M = 200; BETA = .10; D = {}
for n in ("test", "calibration"):
    d = pd.read_csv(os.path.join(DATA, n + ".csv.gz"), low_memory=False); d = d[d.modele == "hybride"]
    v = d.groupby(["pli", "sid", "fecha"], as_index=False).agg(y=("y", "mean"), pred=("pred", "mean"), dm=("ecart_modeles", "mean"), dg=("ecart_graines", "mean"), esp=("log_espece", "min"), dist=("dist_km", "first"), region=("region", "first"), bloc=("bloc", "first"), arb=("type", lambda x: x.astype(str).str.contains("hrub").mean()))
    v["s"] = v.pred - v.y; v["desaccord"] = v.dm; v["rarete"] = -v.esp; v["niveau"] = v.pred; v["isolement"] = v.dist; D[n] = v[v.groupby(["pli", "sid"]).s.transform("size") >= NMIN].reset_index(drop=True)
T, C = D["test"], D["calibration"]; DESC = ["rarete", "niveau", "isolement", "desaccord"]
q80 = lambda x: np.sort(x)[int(np.ceil(SEUIL * len(x) - 1e-9)) - 1]
def marge_site(c): q = np.sort(c.groupby("sid").s.apply(lambda x: q80(x.values)).values); return q[int(np.ceil((len(q) + 1) * (1 - BETA))) - 1]
def courbe(c, d, rng, boot=True):
    """Fenetres le long du descripteur ; difficulte = quantile 90 % de s dans la fenetre moins celui de l'ensemble ; borne basse par tirage de sites."""
    o = np.argsort(c[d].values, kind="stable"); s, x, sid = c.s.values[o], c[d].values[o], pd.factorize(c.sid.values[o])[0]; w = max(200, len(s) // 8); ce = np.linspace(w // 2, len(s) - w // 2, J).astype(int); qa = np.quantile(s, .9); X, DL, LO = [], [], []
    for k in ce:
        a = slice(k - w // 2, k + w // 2); ss, si = s[a], sid[a]; u, inv = np.unique(si, return_inverse=True); X.append(np.median(x[a])); DL.append(np.quantile(ss, .9) - qa)
        if boot:
            b = []; od = np.argsort(ss); so, io = ss[od], inv[od]
            for _ in range(M): p = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u))[io]; cw = np.cumsum(p); b.append(so[np.searchsorted(cw, .9 * cw[-1])] - qa)
            LO.append(np.quantile(b, .05))
    return np.array(X), np.array(DL), np.array(LO) if boot else None
def categories(t, K):
    P = {d: (np.interp(t[d], K[d][0], K[d][1]), np.interp(t[d], K[d][0], K[d][2]) > 0) for d in DESC}; phys = DESC[:3]; G = np.stack([np.where(P[d][1], P[d][0], -np.inf) for d in phys]); best = G.argmax(0); ok = np.isfinite(G.max(0))
    return np.where(ok, np.array(phys)[best], np.where(P["desaccord"][1], "desaccord", "indetermine")), P
L, CU, W = [], [], []
for p in range(5):
    rng = np.random.default_rng(p); c, t = C[C.pli == p], T[T.pli == p].copy(); h = marge_site(c); K = {d: courbe(c, d, rng) for d in DESC}; t["cat"], P = categories(t, K); t["h1"] = h
    for d in DESC:
        t["p_" + d] = P[d][1]; CU.append(pd.DataFrame(dict(pli=p, descripteur=d, x=K[d][0], difficulte=K[d][1], bas=K[d][2])))
        for mode in ("sites melanges",):
            z = c.copy(); u = c.groupby("sid")[d].mean(); pm = dict(zip(u.index, rng.permutation(u.index))); z[d] = c.sid.map(pm).map(u) + (c[d] - c.sid.map(u)); k2 = courbe(z, d, rng); g = t[t.s > np.quantile(c.s, .9)]; ug = t.groupby("sid")[d].mean(); pt = dict(zip(ug.index, rng.permutation(ug.index))); xt = g.sid.map(pt).map(ug) + g[d] - g.sid.map(ug); W.append(dict(pli=p, descripteur=d, vrai=P[d][1][(t.s > np.quantile(c.s, .9)).values].mean(), melange=(np.interp(xt, k2[0], k2[2]) > 0).mean(), n=len(g)))
    L.append(t)
t = pd.concat(L); t["etat"] = np.where(t.pred < S79, "sec", np.where(t.pred - t.h1 >= S79, "humide fiable", "a verifier")); t["grave"] = t.s > 30; ca = (t.region == "California") & (t.arb > .5); t["ca"] = ca
def b(x): sec = x.y < S79; return pd.Series(dict(visites=len(x), sites=x.sid.nunique(), seches=sec.mean(), erreur_danger_30=x.grave.mean(), q90=x.s.quantile(.9)))
for nom, z in [("tous", t), ("Californie, arbustes", t[ca])]:
    print("\n##", nom); e = z.groupby("etat").apply(b); e["part"] = e.visites / len(z); print(e.round(3).to_string()); a = z[z.etat == "a verifier"]; k = a.groupby("cat").apply(b); k["part"] = k.visites / len(a); k["part_seches"] = a[a.y < S79].groupby("cat").size() / (a.y < S79).sum(); print(k.round(3).to_string()); k.to_csv(os.path.join(RES, "diagnostic_%s.csv" % ("tous" if nom == "tous" else "californie"))); e.to_csv(os.path.join(RES, "etats_%s.csv" % ("tous" if nom == "tous" else "californie")))
sec = t.y < S79
for nom, m in [("tous", np.ones(len(t), bool)), ("Californie, arbustes", ca.values)]: print(nom, "seches annoncees humides fiables", round(((t.etat == "humide fiable") & sec)[m].sum() / sec[m].sum(), 4), "| humides certifiees", round(((t.etat == "humide fiable") & ~sec)[m].sum() / (~sec)[m].sum(), 3), "| marge", sorted(set(t.h1.round(1))))
sc = t.groupby("sid").apply(lambda x: (x.s <= x.h1).mean() < SEUIL).mean(); print("sites sous 80 % (un cote), objectif 10 % :", round(sc, 3))
W = pd.DataFrame(W); W.to_csv(os.path.join(RES, "diagnostic_melange.csv"), index=False); print(W.groupby("descripteur")[["vrai", "melange"]].agg(["mean", "min", "max"]).round(3).to_string()); CU = pd.concat(CU); CU.to_csv(os.path.join(RES, "courbes_difficulte.csv"), index=False)
CU["pos"] = CU.groupby(["pli", "descripteur"]).cumcount() // 6; print(CU.groupby(["descripteur", "pos"]).agg(x=("x", "median"), diff=("difficulte", "mean"), plis_ok=("bas", lambda x: (x > 0).mean())).round(2).unstack("pos").to_string())
t.drop(columns=["dm", "dist", "esp"]).to_csv(os.path.join(DATA, "diagnostic.csv.gz"), index=False)
