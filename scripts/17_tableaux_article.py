"""Tableaux de l'article : marge a un seul cote, par site ou par releve, trois etats, visites locales."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import binom
S = 79; t = pd.read_csv(os.path.join(DATA, "diagnostic.csv.gz"), low_memory=False)
c = pd.read_csv(os.path.join(DATA, "calibration.csv.gz"), low_memory=False); c = c[c.modele == "hybride"].groupby(["pli", "sid", "fecha"], as_index=False).agg(y=("y", "mean"), pred=("pred", "mean")); c["s"] = c.pred - c.y; c = c[c.groupby(["pli", "sid"]).s.transform("size") >= NMIN]
q80 = lambda x: np.sort(x)[int(np.ceil(SEUIL * len(x) - 1e-9)) - 1]
def Qs(e, sid, b): q = np.sort(pd.Series(np.asarray(e)).groupby(np.asarray(sid)).apply(lambda x: q80(x.values)).values); return q[min(int(np.ceil((len(q) + 1) * (1 - b))), len(q)) - 1]
def Qr(e, a): e = np.sort(np.asarray(e)); return e[int(np.ceil((len(e) + 1) * (1 - a))) - 1]
def bilan(z, Q, pred="pred"):
    p = z[pred]; sec = z.y < S; ok = (p - z.y <= Q); prot = ok.groupby(z.sid).mean(); fi = p - Q >= S; h = (fi & sec)[sec].groupby(z.sid[sec]).agg(["mean", "size"]); h = h[h["size"] >= 10]["mean"]
    return dict(sites=len(prot), non_proteges=(prot < SEUIL).mean(), seches_ratees=(fi & sec).sum() / sec.sum(), humides_certifiees=(fi & ~sec).sum() / (~sec).sum(), a_verifier=((p >= S) & ~fi).mean(), sites_ratant_1_sur_5=(h > .2).mean())
ca = t.ca.values.astype(bool); L = []
R = {"carte seule": lambda k: 0.0, "par releve, 90 %": lambda k: Qr(k.s, .10)}
for b in (.20, .15, .10, .05): R["par site, beta=%.2f" % b] = lambda k, b=b: Qs(k.s, k.sid, b)
for nom, f in R.items():
    Q = {p: f(c[c.pli == p]) for p in range(5)}; col = t.pli.map(Q)
    for jeu, m in [("tous", np.ones(len(t), bool)), ("Californie, arbustes", ca)]:
        z = t[m]; r = bilan(z, col[m]); bl = [g.index.values for _, g in z.groupby("bloc")]; rg = np.random.default_rng(0); B = []
        a = z.assign(Q=col[m]); sec = a.y < S; fi = a.pred - a.Q >= S; G = pd.DataFrame(dict(b=a.bloc, s=sec, r=fi & sec, h=~sec, f=fi & ~sec, v=(a.pred >= S) & ~fi, n=1)).groupby("b").sum(); pr = ((a.s <= a.Q).groupby(a.sid).mean() < SEUIL).to_frame("np").join(a.groupby("sid").bloc.first()).groupby("bloc").np.agg(["sum", "size"]).reindex(G.index).fillna(0)
        for _ in range(2000): i = rg.integers(0, len(G), len(G)); x = G.iloc[i].sum(); y = pr.iloc[i].sum(); B.append([x.r / x.s, x.f / x.h, x.v / x.n, y["sum"] / y["size"]])
        lo, hi = np.percentile(B, [2.5, 97.5], axis=0); r.update(ratees_ic="%.1f-%.1f" % (100 * lo[0], 100 * hi[0]), certif_ic="%.0f-%.0f" % (100 * lo[1], 100 * hi[1]), verif_ic="%.0f-%.0f" % (100 * lo[2], 100 * hi[2]), nonprot_ic="%.1f-%.1f" % (100 * lo[3], 100 * hi[3])); L.append(dict(jeu=jeu, marge=nom, Q_moyen=np.mean(list(Q.values())), **r))
T = pd.DataFrame(L); T.to_csv(os.path.join(RES, "article_marges.csv"), index=False); print(T.round(3).to_string(index=False))
# visites locales : decalage retreci par les k premieres visites, evaluation apres la 10e
for z in (t, c): z["r"] = z.groupby(["pli", "sid"]).fecha.rank(method="first")
L = []
for k in (0, 3, 5, 10):
    out = []
    for z in (t, c): m = z[z.r <= k].groupby(["pli", "sid"]).s.sum() / (k + 5) if k else None; d = z.set_index(["pli", "sid"]).index.map(m) if k else 0; out.append(z.pred - np.asarray(d, float))
    t["p2"], c["p2"] = out; t2, c2 = t[t.r > 10], c[c.r > 10]; Q = {p: Qs((g.p2 - g.y).values, g.sid.values, .10) for p, g in c2.groupby("pli")}
    for jeu, m in [("tous", np.ones(len(t2), bool)), ("Californie, arbustes", t2.ca.values.astype(bool))]: L.append(dict(jeu=jeu, visites=k, Q_moyen=np.mean(list(Q.values())), **bilan(t2[m], t2.pli.map(Q)[m], "p2")))
T = pd.DataFrame(L); T.to_csv(os.path.join(RES, "article_visites.csv"), index=False); print(T.round(3).to_string(index=False))
# effectifs, erreurs, hasard sur l'exces de sites non proteges
v = t[ca]; print("Californie : visites", len(v), "sites", v.sid.nunique(), "seches", (v.y < S).sum(), "RMSE", np.sqrt((v.s**2).mean()).round(1), "biais", v.s.mean().round(1), "| tous RMSE", np.sqrt((t.s**2).mean()).round(1), "biais", t.s.mean().round(2), "| biais visites seches CA", v.s[v.y < S].mean().round(1)); print("sites calibration par pli", c.groupby("pli").sid.nunique().to_dict(), "annees", t.fecha.min(), t.fecha.max())
g = v[v.y < S].assign(r=lambda x: x.pred >= S).groupby("sid").r.agg(["mean", "size", "sum"]); g = g[g["size"] >= 10]; w = g.sort_values("mean", ascending=False); n = int(.2 * len(w)); print("CA : 20 % des sites portent", round(w["sum"][:n].sum() / w["sum"].sum(), 2), "des ratees et", round(w["size"][:n].sum() / w["size"].sum(), 2), "des seches ; sites ratant la moitie", round((g["mean"] > .5).mean(), 3), "aucune ratee", round((g["mean"] == 0).mean(), 3)); xy = pd.read_csv(os.path.join(DATA, "test.csv.gz"), usecols=["sid", "lat", "lon"]).groupby("sid").first(); g.join(xy).to_csv(os.path.join(RES, "article_sites_californie.csv"))
