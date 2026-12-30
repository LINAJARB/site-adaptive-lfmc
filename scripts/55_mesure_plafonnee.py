"""1. Derniere mesure avec la meme prudence que la regle : au-dela d'un age limite (21 jours, puis 35 et 60), la place n'est plus declaree humide et elle est visitee. 100 tirages communs a toutes les solutions.
2. Courbe a effort variable pour la figure (30 tirages par niveau), age limite de 21 jours.
3. Apport des images avec des composites termines a la date de la visite et la meteo complete."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n):
    sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
m, f, e = mod("39_marge_individuelle"), mod("44_marge_suivie"), mod("51_effort_egal"); S, N, NIV = 79, 100, e.NIV
def bloc(d): return np.floor(d.lat).astype(int).astype(str) + "_" + np.floor(d.lon).astype(int).astype(str)
def ic(V, n=2000):
    r = np.random.default_rng(0); t = V[r.integers(0, len(V), (n, len(V)))].sum(1); return [100 * V[:, 0].sum() / V[:, 1].sum()] + list(np.percentile(100 * t[:, 0] / t[:, 1], [2.5, 97.5]))
def effort():
    T, K, D = [], [], []
    for num, (x, C, calib) in enumerate(m.JEUX):
        x = f.trie(x); Qc = m.marges(x, C, calib)[1]; d0, dc = f.depart_site(f.departs(m, x, C, calib), Qc), Qc.individuelle.astype(float); dm = f.depart_site(f.departs(m, x, C, calib, mode="mesure"), Qc); x1 = x[x.sid.isin(Qc.index)].reset_index(drop=True)
        SOL = dict(regle=(d0, {}), mesure=(dm, dict(mode="mesure")), **{"mesure_%d" % a: (dm, dict(mode="mesure", plafond=a)) for a in (21, 35, 60)}); W = {}
        for g, s in (("toutes", None), ("un_sur_deux", .5), ("un_sur_cinq", .2), ("aucun", 0.)):
            for i in range(N if s else 1):
                u = None if s is None else np.random.default_rng([num, i]).random(len(x1)) < s
                for n, (q, k) in SOL.items():
                    d = f.suivre(x1, C, q, dc, cle=u, **k); T.append(e.court(f, d).assign(solution=n, controles=g, tirage=i))
                    if g == "un_sur_cinq" and n in ("regle", "mesure_21"): a = W.setdefault(n, [0, 0, d]); a[0] = a[0] + (~d.faite).values / N; a[1] = a[1] + f.non_proteges(d, d.q)[0].astype(float) / N
        a, b = W["regle"], W["mesure_21"]; d = a[2]; bl = bloc(d); bs = bl.groupby(d.sid).first()
        for z in d.zone.unique():
            i = (d.zone == z).values; js = d.groupby("sid").zone.first() == z
            E = pd.DataFrame(dict(e=(a[0] - b[0])[i], n=1.)).groupby(bl.values[i]).sum().values; P = pd.DataFrame(dict(e=(a[1] - b[1])[js].values, n=1.)).groupby(bs[js].values).sum().values; D.append(dict(zone=z, **dict(zip(("evitees", "evitees_bas", "evitees_haut"), ic(E))), **dict(zip(("non", "non_bas", "non_haut"), ic(P)))))
        for s in NIV:
            for i in range(30 if s not in (0., 1.) else 1): u = np.random.default_rng([num, i]).random(len(x1)) < s; K.append(e.court(f, f.suivre(x1, C, dm, dc, cle=u, mode="mesure", plafond=21)).assign(solution="mesure_21", controles=s, tirage=i))
        print("jeu", num, flush=True)
    T = pd.concat(T); q = T.groupby(["zone", "controles", "solution"])[["non", "non_sec", "faux", "clairs", "evitees"]]; q = pd.concat([q.quantile([.025], interpolation="nearest"), q.quantile([.5], interpolation="higher"), q.quantile([.975], interpolation="nearest")]).sort_index().unstack(); q.columns = ["%s_%s" % (a, {.025: "bas", .5: "med", .975: "haut"}[b]) for a, b in q.columns]; q = q.reset_index()
    q.to_csv(os.path.join(RES, "mesure_plafonnee.csv"), index=False); pd.DataFrame(D).to_csv(os.path.join(RES, "mesure_plafonnee_differences.csv"), index=False); pd.concat(K).to_csv(os.path.join(RES, "mesure_plafonnee_effort.csv"), index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); print(q[["zone", "controles", "solution", "non_bas", "non_med", "non_haut", "non_sec_med", "faux_med", "clairs_med", "evitees_med"]].round(1).to_string()); print(pd.DataFrame(D).round(1).to_string())
def images():
    rd = lambda p: pd.read_csv(os.path.join(DATA, p), parse_dates=["date"]); L = []
    for zone, ref, C, num in (("europe", m.O, m.CE, 0), ("californie", m.K0, m.CU, 1)):
        ici = ref.groupby("sid")[["lat", "lon", "zone"]].first(); J, W = {}, {}
        for n, p in (("deux", "disponible_%s_passe_%s.csv.gz"), ("meteo", "apport_%s_article_meteo_%s.csv.gz")):
            x = rd(p % (zone, "coupe")); x = x[x.sid.isin(ici.index)].join(ici, on="sid"); x["s"] = x.pred - x.y; c = rd(p % (zone, "calibration")); c["s"] = c.pred - c.y; J[n] = (x, {b: k.drop(columns="bt") for b, k in c.groupby("bt")})
        cles = set.intersection(*[set(zip(x.sid, x.date)) for x, _ in J.values()])
        for n, (x, c) in J.items():
            cal = lambda la, lo: c[m.ps_.bloc(la, lo)]; x = f.trie(x[[t in cles for t in zip(x.sid, x.date)]]); Qc = m.marges(x, C, cal)[1]; d0, dc = f.depart_site(f.departs(m, x, C, cal), Qc), Qc.individuelle.astype(float); x1 = x[x.sid.isin(Qc.index)].reset_index(drop=True)
            R = [f.suivre(x1, C, d0, dc, cle=u) for u in [None] + [np.random.default_rng([num, i]).random(len(x1)) < .2 for i in range(N)]]; ok = np.array([(d.pred - d.q >= S).values for d in R], float); W[n] = (R[0], ok[0], ok[1:].mean(0))
        d = W["deux"][0]; assert (d.sid.values == W["meteo"][0].sid.values).all() and (d.y.values == W["meteo"][0].y.values).all(); bl = bloc(d).values
        for z in d.zone.unique():
            i = ((d.zone == z) & (d.y >= S)).values; o = dict(zone=z)
            for k, g in ((1, "toutes"), (2, "un_sur_cinq")): v = ic(pd.DataFrame(dict(e=(W["deux"][k] - W["meteo"][k])[i], n=1.)).groupby(bl[i]).sum().values); o[g] = "%.1f (%.1f to %.1f)" % tuple(v)
            L.append(o)
    pd.DataFrame(L).to_csv(os.path.join(RES, "images_meteo_complete.csv"), index=False); print(pd.DataFrame(L).to_string())
if __name__ == "__main__": images(); effort()
