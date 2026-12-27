"""1. Compromis entre visites evitees et protection : part des visites de controle de 0 a 100 %, memes tirages pour toutes les solutions (30 par niveau).
2. Marge de depart pendant les premieres visites : standard, commune ou propre au site, chacune suivie de la meme facon, toutes les visites faites ou une visite de controle sur cinq (100 tirages)."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, NIV = 79, (0., .05, .1, .15, .2, .3, .4, .5, .6, .7, .8, .9, 1.)
def court(f, d):
    L, ok, h = [], d.pred - d.q >= S, d.y >= S
    for z, i in d.groupby("zone").groups.items(): p, ps = f.non_proteges(d.loc[i], d.q[i]); L.append(dict(zone=z, non=int(p.sum()), sites=len(p), non_sec=int(ps.sum()), faux=100 * (ok[i] & ~h[i]).sum() / max(1, (~h[i]).sum()), clairs=100 * (ok[i] & h[i]).sum() / max(1, h[i].sum()), evitees=100 * (~d.faite[i]).mean()))
    return pd.DataFrame(L)
if __name__ == "__main__":
    m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); T, D = [], []; b_ = lambda d: np.floor(d.lat).astype(int).astype(str) + "_" + np.floor(d.lon).astype(int).astype(str)
    for num, (x, C, calib) in enumerate(m.JEUX):
        Qc = m.marges(x, C, calib)[1]; Qe, Qm = f.departs(m, x, C, calib), f.departs(m, x, C, calib, mode="mesure"); d0, dc, dm = f.depart_site(Qe, Qc), Qc.individuelle.astype(float), f.depart_site(Qm, Qc); x1 = f.trie(x[x.sid.isin(Qc.index)])
        SOL = dict(regle=(d0, {}), carte=(dc, dict(mode="carte")), mesure=(dm, dict(mode="mesure")))
        for s in NIV:
            for i in range(30 if s not in (0., 1.) else 1):
                u = np.random.default_rng([num, i]).random(len(x1)); T += [court(f, f.suivre(x1, C, q, dc, cle=u < s, **k)).assign(solution=n, controles=s, tirage=i) for n, (q, k) in SOL.items()]
        print("compromis", num, flush=True); pd.concat(T).to_csv(os.path.join(RES, "compromis_visites.csv"), index=False)
        INI = dict(standard=(Qe.standard95.astype(float), Qc.standard95.astype(float)), commune=(Qe.commune.astype(float), Qc.commune.astype(float)), propre=(d0, dc)); avec = set(Qe.index[Qe.passe.notna()])
        for g, N in (("toutes", 1), ("un_sur_cinq", 100)):
            for i in range(N):
                u = None if g == "toutes" else np.random.default_rng([num, i]).random(len(x1)) < .2; W = {n: f.suivre(x1, C, a, c, cle=u) for n, (a, c) in INI.items()}; r = W["propre"].groupby("sid").cumcount().values; ap = W["propre"].sid.isin(avec).values
                for n, d in W.items():
                    d = d.assign(b=b_(d), dep=(d.s > d.q + 1e-9) * 1., sec=(d.y < S) * 1., hum=(d.y >= S) * 1., faux=((d.pred - d.q >= S) & (d.y < S)) * 1., clair=((d.pred - d.q >= S) & (d.y >= S)) * 1., evit=(~d.faite) * 1., marge=d.q)
                    for v in (5, 10, 20, 50, 10**6):
                        k = d[(r < v) & ap]; p = (k.dep.groupby(k.sid).mean() > .2 + 1e-9); z = k.groupby("sid").zone.first(); bs = k.groupby("sid").b.first(); q = k.groupby(["zone", "b"])[["dep", "sec", "hum", "faux", "clair", "evit", "marge"]].sum(); q["n"] = k.groupby(["zone", "b"]).size(); q["sites"] = p.groupby([z, bs]).size(); q["trop"] = p.groupby([z, bs]).sum(); D.append(q.reset_index().assign(depart=n, premieres=v, controles=g, tirage=i))
        print("premieres", num, flush=True)
    D = pd.concat(D).groupby(["zone", "b", "depart", "premieres", "controles"], as_index=False).mean(numeric_only=True); R = []
    for (z, v, g), k in D.groupby(["zone", "premieres", "controles"]):
        P = {n: a.set_index("b").sort_index() for n, a in k.groupby("depart")}; V = {n: a[["dep", "n", "faux", "sec", "clair", "hum", "evit", "marge", "trop", "sites"]].values for n, a in P.items()}; st = lambda A: np.array([100 * A[..., 0] / A[..., 1], 100 * A[..., 2] / np.maximum(1, A[..., 3]), 100 * A[..., 4] / np.maximum(1, A[..., 5]), 100 * A[..., 6] / A[..., 1], A[..., 7] / A[..., 1], A[..., 8]]); nb = len(V["propre"]); ix = np.random.default_rng(0).integers(0, nb, (2000, nb)); e = {n: st(A.sum(0)) for n, A in V.items()}; bo = {n: st(A[ix].sum(1)) for n, A in V.items()}
        for n in ("standard", "commune", "propre"):
            o = dict(zone=z, premieres=v, controles=g, depart=n, sites=int(V[n][:, 9].sum()), visites=V[n][:, 1].sum(), secs=V[n][:, 3].sum(), **dict(zip(("depassements", "faux", "clairs", "evitees", "marge", "trop"), e[n])))
            if n != "propre":
                for j, c in enumerate(("depassements", "faux", "clairs", "evitees")): lo, hi = np.percentile(bo["propre"][j] - bo[n][j], [2.5, 97.5]); o["propre_moins_" + c] = "%.1f (%.1f to %.1f)" % (e["propre"][j] - e[n][j], lo, hi)
            R.append(o)
    pd.set_option("display.width", 300); pd.set_option("display.max_columns", 40); R = pd.DataFrame(R); R.to_csv(os.path.join(RES, "premieres_visites.csv"), index=False); print(R.round(1).to_string())
    T = pd.concat(T); print(T.groupby(["zone", "solution", "controles"])[["non", "faux", "clairs", "evitees"]].median().round(1).to_string())
