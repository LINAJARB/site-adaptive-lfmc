"""Bilan final avec marge par site, controles de la recurrence, saison, mois."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr, fisher_exact
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep, ce = mod("26_europe_principal"), mod("27_calibration_equitable"); pd.set_option("display.width", 250)
def donnees():
    E = ep.charge(); D = {}
    for c, x in E.groupby("cfg"):
        x = x.copy(); x["zone"] = x.country; k = ce.applique(x[x.zone.isin(["France", "Spain"])].copy(), ["France", "Spain"]); i = x[x.zone == "Italy"].copy(); q = ce.par_site(x[x.zone != "Italy"]); i["par region"] = i["commune"] = ce.rang(q.q.values, .1); i["equilibree"] = ce.pondere(q.q, q.zone, .1); D[c] = pd.concat([k, i])
    U = ce.applique(ce.t[ce.t.zone.isin(["California", "Interior West", "Texas"])].copy(), ["California", "Interior West", "Texas"]); return D, U
def controles(nom, x, r):
    """Base : p de Fisher. Proximite du seuil : erreurs echangees entre visites seches de meme humidite. Decalage fixe du site, appris sur la premiere moitie puis retire."""
    H = ep.moities(x, 79); f = H.a > .5; g2 = H.b > .5; p = fisher_exact([[(f & g2).sum(), (f & ~g2).sum()], [(~f & g2).sum(), (~f & ~g2).sum()]])[1]
    d = x[x.y < 79].copy(); d["c"] = pd.qcut(d.y, 20, labels=False, duplicates="drop"); N = []
    for _ in range(200): d["pn"] = d.y + d.groupby("c").s.transform(lambda s: r.permutation(s.values)); h = ep.moities(d, 79, "pn"); N.append((spearmanr(h.a, h.b)[0], (h.a > .5).sum(), ((h.a > .5) & (h.b > .5)).sum()))
    N = np.array(N); z = x.sort_values("date").copy(); z["r"] = z.groupby("sid").cumcount() / z.groupby("sid").y.transform("size"); z["dec"] = z.sid.map(z[z.r < .5].groupby("sid").s.mean()); z["pc"] = z.pred - z.dec; w = z[(z.r >= .5) & (z.y < 79)]; return dict(zone=nom, sites=len(H), rho=spearmanr(H.a, H.b)[0], fisher=p, attendu_base=f.sum() * g2.mean(), encore=int((f & g2).sum()), rho_nul=np.nanmean(N[:, 0]), rho_nul_95=np.nanpercentile(N[:, 0], 97.5), premiere_nul=N[:, 1].mean(), encore_nul=N[:, 2].mean(), ratees_2e=100 * (w.pred >= 79).mean(), ratees_2e_corrigee=100 * (w.pc >= 79).mean())
if __name__ == "__main__":
    D, U = donnees(); M = D["meteo + MODIS"]; M.to_csv(os.path.join(DATA, "europe_final.csv.gz"), index=False); U.drop(columns=[c for c in U if c.startswith("p_")]).to_csv(os.path.join(DATA, "usa_final.csv.gz"), index=False)
    out = [dict(entrees=c, zone=z, **ep.bilan(k, S, "commune")) for c, x in D.items() for z, k in x.groupby("zone") for S in (79, 100)] + [dict(entrees="meteo (USA)", zone=z, **ep.bilan(k, S, "commune")) for z, k in U.groupby("zone") for S in (79, 100)]
    T = pd.DataFrame(out); T.to_csv(os.path.join(RES, "bilan_final.csv"), index=False); print(T[["entrees", "zone", "seuil", "sites", "visites", "seches", "rmse", "biais", "biais_seches", "marge", "non_proteges", "ratees_n", "ratees", "ratees_ic", "avec_n", "avec", "avec_ic", "certifiees", "certif_ic", "certif_dont_seches", "ete_certif", "ete_averif", "rho", "rho_ic", "premiere", "encore", "autres", "autres_apres"]].round(2).to_string())
    # controles : (1) base : p de Fisher ; (2) proximite du seuil : erreurs echangees entre visites seches de meme humidite ; (3) decalage fixe du site, appris sur la premiere moitie puis retire
    r = np.random.default_rng(0); L = []
    for nom, x in [(z, M[M.zone == z]) for z in ("France", "Spain")] + [("Europe", M)] + [(z, U[U.zone == z]) for z in ("California", "Interior West", "Texas")]:
        L.append(controles(nom, x, r))
    print(pd.DataFrame(L).round(3).to_string()); pd.DataFrame(L).to_csv(os.path.join(RES, "controles_recurrence.csv"), index=False)
    # annee par annee, apres une premiere moitie majoritairement ratee
    for nom, x in (("France", M[M.zone == "France"]), ("Europe", M), ("California", U[U.zone == "California"])):
        H = ep.moities(x, 79).set_index("sid"); d = x[x.y < 79].sort_values("date").copy(); d["r"] = d.groupby("sid").cumcount() / d.groupby("sid").y.transform("size"); d = d[(d.r >= .5) & d.sid.isin(H.index)]; a = d.assign(m=d.pred >= 79, an=d.date.dt.year).groupby(["sid", "an"]).m.agg(["mean", "size"]).reset_index(); a = a[a["size"] >= 3]; a["f"] = a.sid.map(H.a) > .5; print(nom, "annees majoritairement ratees", a.groupby("f")["mean"].agg(lambda s: round(100 * (s > .5).mean(), 1)).to_dict(), a.groupby("f").size().to_dict())
    # marge standard et mois
    for q in ("Qr",): pass
    v = M.assign(m=M.date.dt.to_period("M")); n = v.groupby("m").sid.nunique().nlargest(8); print(n.to_dict())
    for m in n.index: k = v[v.m == m].sort_values("date").groupby("sid").last(); h = k.pred >= 79; print(m, len(k), "humides", h.sum(), "secs", (h & (k.y < 79)).sum(), "certifies", (k.pred - k["commune"] >= 79).sum(), "dont secs", ((k.pred - k["commune"] >= 79) & (k.y < 79)).sum())
    s = M[M.y < 79].assign(r=lambda z: z.pred >= 79, a=lambda z: z.pred - z["commune"] >= 79).groupby("sid").agg(n=("r", "size"), rat=("r", "sum"), av=("a", "sum"), lat=("lat", "first"), lon=("lon", "first")); s["p"] = s.rat / s.n; s["rmse"] = np.sqrt((M.s**2).groupby(M.sid).mean()); s["biais"] = M.s.groupby(M.sid).mean(); s["ans"] = M.groupby("sid").date.agg(lambda z: z.dt.year.nunique()); print(s[s.n >= 50].sort_values("p").tail(8).round(2).to_string()); print("RMSE mediane", s.rmse.median(), "sites rates >50 % au-dessus", int((s.rmse[(s.p > .5) & (s.n >= 10)] > s.rmse.median()).sum()), int(((s.p > .5) & (s.n >= 10)).sum()))
