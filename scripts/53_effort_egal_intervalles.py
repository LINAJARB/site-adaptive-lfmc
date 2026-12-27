"""Derniere mesure seule et regle comparees au meme nombre de visites evitees que la regle avec une visite de controle sur cinq.
La part de controles de la derniere mesure est reglee dans chaque region pour eviter autant de visites (dichotomie sur 20 tirages), puis 100 tirages ; intervalles par blocs de 1 degre."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, N = 79, 100
if __name__ == "__main__":
    m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); co = mod("51_effort_egal").court; L = []
    for num, (x, C, calib) in enumerate(m.JEUX):
        Qc = m.marges(x, C, calib)[1]; d0, dc = f.depart_site(f.departs(m, x, C, calib), Qc), Qc.individuelle.astype(float); dm = f.depart_site(f.departs(m, x, C, calib, mode="mesure"), Qc); x1 = f.trie(x[x.sid.isin(Qc.index)])
        for z in x1.zone.unique():
            x2 = x1[x1.zone == z].reset_index(drop=True); U = [np.random.default_rng([num, i]).random(len(x1))[(x1.zone == z).values] for i in range(N)]; ref = lambda u: f.suivre(x2, C, d0, dc, cle=u < .2); mes = lambda u, p: f.suivre(x2, C, dm, dc, cle=u < p, mode="mesure")
            R = [ref(u) for u in U]; but = np.mean([(~d.faite).mean() for d in R]); a, b = 0., 1.
            for _ in range(9): p = (a + b) / 2; e = np.mean([(~mes(u, p).faite).mean() for u in U[:20]]); a, b = (p, b) if e > but else (a, p)
            M = [mes(u, p) for u in U]; d = R[0]; bl = (np.floor(d.lat).astype(int).astype(str) + "_" + np.floor(d.lon).astype(int).astype(str)); w = (d.y < S).values
            fx = lambda D: np.mean([((k.pred - k.q >= S).values & w) for k in D], 0); cl = lambda D: np.mean([((k.pred - k.q >= S).values & ~w) for k in D], 0); V = pd.DataFrame(dict(f=fx(M) - fx(R), w=w * 1., c=cl(R) - cl(M), h=~w * 1.)).groupby(bl.values).sum(); ns = lambda D: [int(f.non_proteges(k, k.q)[0].sum()) for k in D]; a_, b_ = ns(R), ns(M)
            P = pd.DataFrame(dict(d=np.mean([f.non_proteges(k, k.q)[0].astype(float) for k in M], 0) - np.mean([f.non_proteges(k, k.q)[0].astype(float) for k in R], 0))); sb = d.groupby("sid")[["lat", "lon"]].first(); P["b"] = (np.floor(sb.lat).astype(int).astype(str) + "_" + np.floor(sb.lon).astype(int).astype(str)).values; P = P.groupby("b").d.agg(["sum", "size"]).reindex(V.index).values; V = V.values; ix = np.random.default_rng(0).integers(0, len(V), (2000, len(V))); s = lambda A, i, j: 100 * A[..., i].sum(-1) / A[..., j].sum(-1); q = lambda A, i, j: "%.1f (%.1f to %.1f)" % (s(A, i, j), *np.percentile(s(A[ix], i, j), [2.5, 97.5]))
            L.append(dict(zone=z, controles_mesure=p, evitees_regle=100 * but, evitees_mesure=100 * np.mean([(~k.faite).mean() for k in M]), sites=len(P) and int(P[:, 1].sum()), non_regle=np.median(a_), non_regle_haut=np.percentile(a_, 97.5), non_mesure=np.median(b_), non_mesure_bas=np.percentile(b_, 2.5), non_mesure_haut=np.percentile(b_, 97.5), faux_regle=100 * fx(R).sum() / w.sum(), faux_mesure=100 * fx(M).sum() / w.sum(), ecart_faux=q(V, 0, 1), ecart_non=q(P, 0, 1), ecart_clairs=q(V, 2, 3))); print(L[-1], flush=True)
    pd.DataFrame(L).to_csv(os.path.join(RES, "effort_egal.csv"), index=False)
