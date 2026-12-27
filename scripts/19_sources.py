"""Sources de doute revues : espece difficile (remplace 'vegetation rare', qui visait en fait des especes frequentes) et desaccord."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
u = pd.read_csv(os.path.join(DATA, "terrain.csv.gz"), index_col=0, low_memory=False).espece.values; D = {}
for n in ("test", "calibration"):
    d = pd.read_csv(os.path.join(DATA, n + ".csv.gz"), low_memory=False); d = d[d.modele == "hybride"]; d["espece"] = u[d.i]; dom = d.groupby(["pli", "sid"]).espece.agg(lambda x: x.value_counts().index[0]).rename("esp")
    v = d.groupby(["pli", "sid", "fecha"], as_index=False).agg(y=("y", "mean"), pred=("pred", "mean"), dm=("ecart_modeles", "mean")).join(dom, on=["pli", "sid"]); v["s"] = v.pred - v.y; D[n] = v[v.groupby(["pli", "sid"]).s.transform("size") >= NMIN].reset_index(drop=True)
T, C = D["test"], D["calibration"]; M = 300; print("espece connue", T.esp.notna().mean(), C.esp.notna().mean())
def borne(s, sid, qa, rng):
    un, inv = np.unique(sid, return_inverse=True); o = np.argsort(s); so, io = s[o], inv[o]; b = []
    for _ in range(M): w = np.cumsum(np.bincount(rng.integers(0, len(un), len(un)), minlength=len(un))[io]); b.append(so[np.searchsorted(w, .9 * w[-1])] - qa)
    return np.quantile(b, .05)
def especes(c, rng, col="esp", nmin=5):
    qa = c.s.quantile(.9); R = {}
    for e, g in c.groupby(col):
        if g.sid.nunique() >= nmin: R[e] = (g.s.quantile(.9) - qa, borne(g.s.values, g.sid.values, qa, rng), g.sid.nunique())
    return R
L, W, E = [], [], []
for p in range(5):
    rng = np.random.default_rng(p); c, t = C[C.pli == p], T[T.pli == p].copy(); K = especes(c, rng); t["d_esp"] = t.esp.map(lambda e: K[e][0] if e in K else np.nan); t["esp_ok"] = t.esp.map(lambda e: K[e][1] > 0 if e in K else False); g = (t.s > c.s.quantile(.9)).values
    E += [dict(pli=p, espece=e, difficulte=a, bas=b, sites_cal=n, exces_test=t.s[t.esp == e].quantile(.9) - t.s.quantile(.9) if (t.esp == e).any() else np.nan, sites_test=t.sid[t.esp == e].nunique()) for e, (a, b, n) in K.items()]; r = []
    for _ in range(20):
        se = c.groupby("sid").esp.first(); z = c.assign(e2=c.sid.map(dict(zip(se.index, rng.permutation(se.values))))); k2 = especes(z, rng, "e2"); st = t.groupby("sid").esp.first(); e2 = t.sid.map(dict(zip(st.index, rng.permutation(st.values)))); r.append(e2.map(lambda e: k2[e][1] > 0 if e in k2 else False).values[g].mean())
    W.append(dict(pli=p, vrai=t.esp_ok.values[g].mean(), melange=np.mean(r), melange_max=np.max(r), part_visites=t.esp_ok.mean())); L.append(t)
W = pd.DataFrame(W); W.to_csv(os.path.join(RES, "sources_espece_melange.csv"), index=False); print(W.round(3).to_string(index=False)); E = pd.DataFrame(E); E.to_csv(os.path.join(RES, "sources_especes.csv"), index=False); k = E[E.bas > 0]; print(k.round(1).to_string(index=False)); from scipy.stats import spearmanr; j = E[E.sites_test >= 5]; print("transfert calibration -> test, rho", round(spearmanr(j.difficulte, j.exces_test)[0], 2), "n", len(j))
t = pd.concat(L); d = pd.read_csv(os.path.join(DATA, "diagnostic.csv.gz"), low_memory=False); d = d.merge(t[["pli", "sid", "fecha", "esp", "esp_ok", "d_esp"]], on=["pli", "sid", "fecha"]); d["source"] = np.where(d.esp_ok, "espece", np.where(d.p_desaccord, "desaccord", "indetermine")); S = 79; ca = d.ca.astype(bool)
for nom, z in [("tous", d), ("Californie, arbustes", d[ca])]:
    a = z[z.etat == "a verifier"]; k = a.groupby("source").agg(visites=("y", "size"), sites=("sid", "nunique"), seches=("y", lambda x: (x < S).mean()), q90=("s", lambda x: x.quantile(.9)), erreur30=("s", lambda x: (x > 30).mean())); k["part"] = k.visites / len(a); print(nom); print(k.round(3).to_string()); k.to_csv(os.path.join(RES, "sources_%s.csv" % ("tous" if nom == "tous" else "californie")))
    b = z.groupby("source").agg(visites=("y", "size"), erreur30=("s", lambda x: (x > 30).mean()), q90=("s", lambda x: x.quantile(.9))); b["non_proteges"] = z.assign(k=z.s <= z.h1).groupby(["source", "sid"]).k.mean().lt(SEUIL).groupby("source").mean(); print("  toutes visites"); print(b.round(3).to_string())
d.to_csv(os.path.join(DATA, "sources.csv.gz"), index=False)
