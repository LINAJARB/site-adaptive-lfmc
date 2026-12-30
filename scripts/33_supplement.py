"""Supplement : sites francais et especes, part de sites acceptee, sensibilite du test strict, recurrence sans le site X et sans le groupe Gard-Lozere-Ardeche."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr, binomtest
from sklearn.metrics import roc_auc_score
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep = mod("26_europe_principal"); ps_ = mod("36_passe_separe"); S = 79; pd.set_option("display.width", 260)
E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); F = E[E.zone == "France"].copy()
NOM = {"Alpes Maritimes": "Alpes-Maritimes", "Alpes de Haute Provence": "Alpes-de-Haute-Provence", "Hautes Alpes": "Hautes-Alpes", "Corse du Sud": "Corse-du-Sud", "Haute Corse": "Haute-Corse", "Bouches du Rhone": "Bouches-du-Rhône", "Pyrénées Orientales": "Pyrénées-Orientales", "Ardeche": "Ardèche", "Lozere": "Lozère", "Drome": "Drôme", "Herault": "Hérault"}
g = pd.read_csv(os.path.join(DATA, "terrain.csv.gz"), index_col=0, low_memory=False); g = g[(g.pays == "France") & (g.region != "Occitanie")]; H = ep.moities(F, S).set_index("sid"); L = []
for s, k in F.groupby("sid"):
    q = k.iloc[0]; i = ((g.lat - q.lat)**2 + (g.lon - q.lon)**2); j = g[i <= i.min() + 1e-9]; d = k[k.y < S]
    L.append(dict(site=s.split("|")[1], dep=NOM.get(j.region.iloc[0], j.region.iloc[0]), especes=" / ".join(j.espece.value_counts().index[:2]), sol=j.sol.mode().iloc[0], visites=len(k), secs=len(d), pct=100 * (d.pred >= S).mean() if len(d) else np.nan, biais=k.s.mean(), encore=("both" if (H.a[s] > .5) and (H.b[s] > .5) else "first" if H.a[s] > .5 else "second" if H.b[s] > .5 else "none") if s in H.index else "--"))
T = pd.DataFrame(L).sort_values(["pct", "site"], ascending=[False, True]); T.to_csv(os.path.join(RES, "sites_france.csv"), index=False); print(T.round(1).to_string()); print("sols", T.sol.value_counts().to_dict())
z = T[T.secs >= 10]; print("rho part ratee et erreur moyenne %.2f" % spearmanr(z.pct, z.biais)[0])
SOL = {"Urban and Built-up Lands": "Built-up"}
with open(os.path.join(ICI, "article", "tab_sites.tex"), "w", encoding="utf-8") as f:
    for r in T.itertuples(): f.write("%s & %s & \\emph{%s} & %s & %d & %s & %.0f\\\\\n" % (r.site.replace("Puechabon", "Puéchabon").replace("de l Aven", "de l'Aven"), r.dep, r.especes.replace(" / ", "}, \\emph{"), SOL.get(r.sol, r.sol), r.secs, "%.0f" % r.pct if r.pct == r.pct else "--", round(r.biais) + 0.))
def rec(h): f = h.a > .5; return "%d/%d %d/%d rho %.2f" % ((f & (h.b > .5)).sum(), f.sum(), (~f & (h.b > .5)).sum(), (~f).sum(), spearmanr(h.a, h.b)[0])
gr = [s for s in H.index if s.split("|")[1] in ("Boussal", "Bois Sauvage", "Le Bois Commun", "Roc du Bajanet")]; print("recurrence", rec(H), "| sans X", rec(H.drop("France|Le Vigné")), "| sans groupe", rec(H.drop(gr)), "retires", len(gr))
# part acceptee
A = E[E.zone != "Italy"].copy(); xy = A.groupby("sid")[["lat", "lon"]].first(); R = []
for b in (.05, .10, .20, .30):
    q = {}
    for s in xy.index: a = E[~E.sid.isin(xy.index[(np.abs(xy - xy.loc[s]) <= .5).all(axis=1)])]; q[s] = ep.qsite(a.s, a.sid, b)
    A["q"] = A.sid.map(q)
    for zo, k in A.groupby("zone"): w = k.y < S; ok = k.pred - k.q >= S; c = (k.pred >= S) & ~ok; R.append(dict(part=b, zone=zo, marge=k.q.mean(), secs_humides=100 * (ok & w).sum() / w.sum(), certif=100 * (ok & ~w).sum() / (~w).sum(), averif=100 * c.mean()))
R = pd.DataFrame(R); R.to_csv(os.path.join(RES, "part_acceptee.csv"), index=False); print(R.round(1).to_string())
for zo, k in E[E.zone != "Italy"].groupby("zone"): c = k[(k.pred >= S) & (k.pred - k.commune < S)]; print(zo, "a verifier", len(c), "auc %.2f" % roc_auc_score(c.y < S, -c.pred), "secs tiers le plus sec %.0f %%, plus humide %.0f %%" % tuple(100 * (c.sort_values("pred").iloc[i].y < S).mean() for i in (slice(0, len(c) // 3), slice(-(len(c) // 3), None))), "| secs parmi a verifier %.1f, aout-sept %.1f" % (100 * (c.y < S).mean(), 100 * (c.y[c.date.dt.month.isin([8, 9])] < S).mean()))
c = E[E.sid.str.contains("Majadas") & (E.y < S)]; print("Caceres au-dessus du seuil %.1f erreur %.1f" % ((c.pred - S).median(), c.s.median()))
# sensibilite du test strict
W = pd.read_csv(os.path.join(DATA, "satellite_passe.csv.gz"), parse_dates=["date"]); W = W[W.sid.isin(xy.index)].copy(); W["s"] = W.pred - W.y; C = A.date.median(); av, ap = W[W.date < C], W[W.date >= C]; O = []
for G in (.7, .8, .9):
    for b in (.05, .10, .20):
        for mn in (5, 10, 20):
            k = ap[ap.groupby("sid").y.transform("size") >= mn].copy(); Q = {}
            for s in k.sid.unique(): a = ps_.calibration(*xy.loc[s]); a = a[a.groupby("sid").y.transform("size") >= mn]; q = a.groupby("sid").s.apply(lambda e: np.sort(e.values)[int(np.ceil(G * len(e) - 1e-9)) - 1]); v = np.sort(q[[t for t in q.index if (np.abs(xy.loc[t] - xy.loc[s]) > .5).any()]].values); Q[s] = v[min(int(np.ceil((len(v) + 1) * (1 - b))), len(v)) - 1]
            p = (k.s <= k.sid.map(Q)).groupby([k.country, k.sid]).mean() < G
            O.append(dict(gamma=G, beta=b, mini=mn, **{"%s_%s" % (zo, n): f(p[zo]) for zo in ("France", "Spain") for n, f in (("n", "size"), ("non", "sum")) for f in [lambda x, n=n: len(x) if n == "n" else int(x.sum())]}))
O = pd.DataFrame(O); O.to_csv(os.path.join(RES, "sensibilite_strict.csv"), index=False); print(O.to_string())
