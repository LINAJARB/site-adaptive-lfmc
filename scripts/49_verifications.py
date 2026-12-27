"""Quatre verifications de la regle.
1. Visites sautees : 100 tirages des visites de controle, communs aux solutions. 2. Part de sites non proteges : intervalles par reechantillonnage des blocs de 1 degre.
3. Marge standard dont le niveau est choisi sur le passe seul, pour reconnaitre autant de places humides que la regle. 4. Nombre de sites de calibration derriere chaque rang."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); S, N = 79, 100; T, B, F, K = [], [], [], []; GR = [round(a, 4) for a in np.r_[np.arange(.01, .15, .005), np.arange(.15, .701, .01)]]
def court(d):
    L = []; ok, h = d.pred - d.q >= S, d.y >= S
    for z, i in d.groupby("zone").groups.items(): p, ps = f.non_proteges(d.loc[i], d.q[i]); L.append(dict(zone=z, non=int(p.sum()), sites=len(p), non_sec=int(ps.sum()), faux=100 * (ok[i] & ~h[i]).sum() / max(1, (~h[i]).sum()), clairs=100 * (ok[i] & h[i]).sum() / h[i].sum(), evitees=100 * (~d.faite[i]).mean()))
    return pd.DataFrame(L)
for num, (x, C, calib) in enumerate(m.JEUX):
    vus = []; vrai = m.rang; m.rang = lambda q, b: (vus.append((len(q), b)), vrai(q, b))[1]; Qc = m.marges(x, C, calib, niveaux=GR)[1]; Qe, Qm = f.departs(m, x, C, calib), f.departs(m, x, C, calib, mode="mesure"); m.rang = vrai; v = [n for n, b in vus if b == .1 and n < 2000]; K.append(dict(jeu=num, sites_calibration_min=min(v), rangs=len(vus), infinis=sum(np.ceil((n + 1) * (1 - b) - 1e-9) > n for n, b in vus)))
    d0, dc, dm = f.depart_site(Qe, Qc), Qc.individuelle.astype(float), f.depart_site(Qm, Qc); x1 = f.trie(x[x.sid.isin(Qc.index)]); SOL = dict(regle=(d0, {}), carte=(dc, dict(mode="carte")), mesure=(dm, dict(mode="mesure")), corrigee=(d0, dict(mode="corrigee")))
    W = {n: f.suivre(x1, C, q, dc, **k) for n, (q, k) in SOL.items()}; W["standard95"] = f.suivre(x1, C, Qc.standard95.astype(float), pas=0., mode="carte")
    for n, d in W.items():
        p, zs, xy = f.non_proteges(d, d.q)[0], d.groupby("sid").zone.first(), d.groupby("sid")[["lat", "lon"]].first(); b = np.floor(xy.lat).astype(int).astype(str) + "_" + np.floor(xy.lon).astype(int).astype(str)
        for z in zs.unique(): i = zs.index[zs == z]; V = pd.DataFrame(dict(u=p[i].astype(float), n=1.)).groupby(b[i]).sum().values; r = np.random.default_rng(0); t = V[r.integers(0, len(V), (5000, len(V)))].sum(1); lo, hi = np.percentile(100 * t[:, 0] / t[:, 1], [2.5, 97.5]); B.append(dict(zone=z, marge=n, non=int(p[i].sum()), sites=len(i), blocs=len(V), bas=lo, haut=hi))
    for i in range(N):
        u = np.random.default_rng([num, i]).random(len(x1))
        for g, s in (("un_sur_deux", .5), ("un_sur_cinq", .2)): T += [court(f.suivre(x1, C, q, dc, cle=u < s, **k)).assign(marge=n, controles=g, tirage=i) for n, (q, k) in SOL.items()]
    # niveau standard choisi sur le passe
    a, E = x[x.date < C], []
    for q in (.4, .5, .6):
        c = a.date.quantile(q); Q = m.marges(a, c, None, niveaux=GR)[1]; d = f.trie(a[a.sid.isin(Q.index)]); r = court(f.suivre(d, c, f.depart_site(f.departs(m, a, c, None), Q), Q.individuelle.astype(float))).set_index("zone").clairs
        for g in GR: E.append(court(f.suivre(d, c, Q["std_%.3f" % g].astype(float), pas=0., mode="carte")).assign(g=g, part=q, regle=lambda t: t.zone.map(r)))
    E = pd.concat(E); E["ecart"] = E.clairs - E.regle; g = E.groupby(["zone", "g"]).ecart.mean().abs().groupby("zone").idxmin().map(lambda t: t[1]); R = court(W["regle"]).set_index("zone")
    for z in g.index: t = court(f.suivre(x1, C, Qc["std_%.3f" % g[z]].astype(float), pas=0., mode="carte")).set_index("zone").loc[z]; F.append(dict(zone=z, niveau=100 * (1 - g[z]), non=int(t.non), non_sec=int(t.non_sec), faux=t.faux, clairs=t.clairs, sites=int(t.sites), regle_non=int(R.non[z]), regle_faux=R.faux[z], regle_clairs=R.clairs[z]))
    print("jeu", num, flush=True)
T = pd.concat(T); T.to_csv(os.path.join(RES, "visites_sautees_tirages.csv"), index=False); q = T.groupby(["zone", "controles", "marge"])[["non", "non_sec", "faux", "clairs", "evitees"]]; q = pd.concat([q.quantile([.025], interpolation="nearest"), q.quantile([.5], interpolation="higher"), q.quantile([.975], interpolation="nearest")]).sort_index().unstack(); q.columns = ["%s_%s" % (a, {.025: "bas", .5: "med", .975: "haut"}[b]) for a, b in q.columns]; q = q.join(T.groupby(["zone", "controles", "marge"]).sites.first()).reset_index(); q.to_csv(os.path.join(RES, "visites_sautees.csv"), index=False)
for n, d in (("non_proteges_blocs", B), ("standard_choisi_passe", F), ("rangs_calibration", K)): pd.DataFrame(d).to_csv(os.path.join(RES, n + ".csv"), index=False); print(pd.DataFrame(d).round(1).to_string())
pd.set_option("display.width", 250); print(q.round(1).to_string())
