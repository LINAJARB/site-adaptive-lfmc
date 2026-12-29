"""Apport propre des images : la meme regle avec des modeles appris avant la coupure, sans le bloc juge ni ses voisins, a partir de la meteo seule, des images seules ou des deux.
article : memes entrees que le test principal. strict : composites termines au moins 8 jours avant, pluie des jours precedents seulement. Reperes : derniere mesure, calendrier regional et saison habituelle du site, corriges de la meme facon."""
import os, sys, time, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, N, NIV = 79, 100, (.05, .1, .3, .5, .7); d48 = mod("48_images_disponibles"); FI = lambda z, v, c, t: os.path.join(DATA, "apport_%s_%s_%s_%s.csv.gz" % (z, v, c, t))
def construit(zone, v, configs):
    M0, comp, C, garde = d48.donnees(zone); SAT = [c for c in M0 if c.startswith(("m_", "d_"))]; M = M0.copy()
    if v == "strict": M[SAT] = d48.im.variables(comp, M0.sid, M0.date, passe=True, delai=8).reindex(columns=SAT).values; ok = M.m_ndvi.notna()
    else: ok = pd.Series(True, index=M.index)
    M[SAT] = M[SAT].fillna(0); MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; MET = [c for c in MET if "before" in c] if v == "strict" else MET; xy = M.groupby("sid")[["lat", "lon"]].first(); ordre, n = M.b.unique(), M.groupby("b").size()
    def voisins(z): T = xy.loc[z.sid.unique()].values; return {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}
    for cfg in configs:
        if os.path.exists(FI(zone, v, cfg, "calibration")): continue
        t0 = time.time(); V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + dict(meteo=MET, images=SAT, deux=MET + SAT)[cfg]; D, out, FO = [], [], {}
        def modele(a, z, g): return (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2
        for gr in range(5):
            r = np.random.default_rng(gr); ch = np.zeros(5); F = {}
            for b in r.permutation(ordre): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
            FO[gr] = F; fold = M.b.map(F).values
            for k in range(5):
                passe = (fold != k) & ~M.sid.isin(voisins(M[fold == k])) & ok & (M.date < C); z = M[(fold == k) & ok]; D.append(z[["sid", "date", "y"]].assign(pred=modele(M[passe], z, gr)))
                for j in range(5):
                    c = M[(fold == j) & passe]
                    if j != k and len(c): out.append(c[["sid", "date", "y"]].assign(gr=gr, k=k, pred=modele(M[passe & (fold != j) & ~M.sid.isin(voisins(c))], c, gr)))
        pd.concat(D).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().to_csv(FI(zone, v, cfg, "coupe"), index=False); O = pd.concat(out); O = O[O.sid.isin(garde)]; tests = sorted(M.b[M.sid.isin(garde)].unique())
        pd.concat([pd.concat([O[(O.gr == g) & (O.k == FO[g][b])] for g in range(5)]).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().assign(bt=b) for b in tests]).to_csv(FI(zone, v, cfg, "calibration"), index=False); print(zone, v, cfg, "%.0f s" % (time.time() - t0), flush=True)
def calendrier(x, C, propre):
    """Moyenne des releves passes a 10 jours pres dans l'annee : autres sites de la region (plus de 0,25 degre), ou le site lui-meme les autres annees (15 jours, au moins 3 releves), sinon la region."""
    x = x.reset_index(drop=True); j, an, la, lo, y, sid = x.date.dt.dayofyear.values, x.date.dt.year.values, x.lat.values, x.lon.values, x.y.values, x.sid.values; av, zn = (x.date < C).values, x.zone.values; p = np.empty(len(x))
    for s, i in x.groupby("sid").indices.items():
        o = np.where(av & (zn == zn[i[0]]) & ((np.abs(la - la[i[0]]) > .25) | (np.abs(lo - lo[i[0]]) > .25)))[0]; h = i[av[i]]
        for q in i:
            e = np.abs(j[o] - j[q]); u = o[np.minimum(e, 365 - e) <= 10]; p[q] = y[u].mean() if len(u) >= 20 else y[o].mean()
            if propre: e = np.abs(j[h] - j[q]); u = h[(np.minimum(e, 365 - e) <= 15) & (an[h] != an[q])]; p[q] = y[u].mean() if len(u) >= 3 else p[q]
    return x.assign(pred=p, s=p - y)
def juge():
    m, f, co = mod("39_marge_individuelle"), mod("44_marge_suivie"), mod("51_effort_egal").court; R, T, P = [], [], []; lire = lambda p: pd.read_csv(p, parse_dates=["date"])
    for zone, ref, cal0, C, num in (("europe", m.O, m.ps_.calibration, m.CE, 0), ("californie", m.K0, m.pc_.calibration, m.CU, 1)):
        ici = ref.groupby("sid")[["lat", "lon", "zone"]].first()
        for v in ("article", "strict"):
            J = {}
            for c in ("deux", "meteo", "images"):
                if c == "deux" and v == "article": J[c] = (ref, cal0); continue
                a, b = (d48.FI(zone, "strict", "coupe"), d48.FI(zone, "strict", "calibration")) if c == "deux" else (FI(zone, v, c, "coupe"), FI(zone, v, c, "calibration")); q = lire(b); q["s"] = q.pred - q.y; q = {k: g.drop(columns="bt") for k, g in q.groupby("bt")}; x = lire(a); x = x[x.sid.isin(ici.index)].join(ici, on="sid"); x["s"] = x.pred - x.y; J[c] = (x, lambda la, lo, q=q: q[m.ps_.bloc(la, lo)])
            base = f.trie(J["deux"][0][["sid", "date", "y", "lat", "lon", "zone", "pred", "s"]]); J["calendrier"], J["saison_du_site"], J["mesure"] = (calendrier(base, C, False), None), (calendrier(base, C, True), None), J["deux"]; W, PV = {}, {}
            for c, (x, cal) in J.items():
                Qc = m.marges(x, C, cal)[1]; md = dict(mode="mesure") if c == "mesure" else {}; d0 = f.depart_site(f.departs(m, x, C, cal, **md), Qc); dc = Qc.individuelle.astype(float); x = f.trie(x[x.sid.isin(Qc.index)]); assert len(x) == len(base[base.sid.isin(Qc.index)])
                seul = x[x.date >= C]; d = W[c] = f.suivre(x, C, d0, dc, **md); R.append(co(f, d).assign(rmse_carte=seul.groupby("zone").s.apply(lambda s: (s**2).mean()**.5).values, rmse=d.groupby("zone").s.apply(lambda s: (s**2).mean()**.5).values, ratees_carte=100 * seul[seul.y < S].groupby("zone").pred.apply(lambda s: (s >= S).mean()).values, entrees=c, version=v)); acc = 0
                for s in (.2,) + NIV:
                    for i in range(N if s == .2 else 20):
                        d = f.suivre(x, C, d0, dc, cle=np.random.default_rng([num, i]).random(len(x)) < s, **md); T.append(co(f, d).assign(entrees=c, version=v, controles=s, tirage=i))
                        if s == .2: ok = d.pred - d.q >= S; acc = acc + np.c_[ok & (d.y < S), ok & (d.y >= S), ~d.faite] / N
                PV[c] = acc; g = d
            b = (np.floor(g.lat).astype(int).astype(str) + "_" + np.floor(g.lon).astype(int).astype(str)).values
            for z in g.zone.unique():
                i = (g.zone == z).values
                for c in PV:
                    if c == "deux": continue
                    q = pd.DataFrame(np.c_[(PV["deux"] - PV[c])[i], (g.y < S)[i], (g.y >= S)[i], np.ones(i.sum())]).groupby(b[i]).sum().values; ix = np.random.default_rng(0).integers(0, len(q), (2000, len(q))); st = lambda A: 100 * A[..., :3] / A[..., 3:]; e, (lo, hi) = st(q.sum(0)), np.percentile(st(q[ix].sum(1)), [2.5, 97.5], axis=0); nn = f.difference(W["deux"][W["deux"].zone == z], W[c][W[c].zone == z])
                    P.append(dict(zone=z, version=v, deux_moins=c, **{n: "%.1f (%.1f to %.1f)" % (e[k], lo[k], hi[k]) for k, n in enumerate(("faux", "clairs", "evitees"))}, toutes_non=nn[0], toutes_clairs=nn[1]))
            print(zone, v, "juge", flush=True)
    pd.set_option("display.width", 300); R = pd.concat(R); T = pd.concat(T); P = pd.DataFrame(P)
    for n, d in (("apport_toutes", R), ("apport_tirages", T), ("apport_differences", P)): d.to_csv(os.path.join(RES, n + ".csv"), index=False)
    print(R.round(1).to_string()); print(T.groupby(["zone", "version", "entrees", "controles"])[["non", "sites", "faux", "clairs", "evitees"]].quantile(.5, interpolation="higher").round(1).to_string()); print(P.to_string())
if __name__ == "__main__":
    for v in ("article", "strict"):
        for zone in ("europe", "californie"): construit(zone, v, ("meteo", "images"))
    juge()
