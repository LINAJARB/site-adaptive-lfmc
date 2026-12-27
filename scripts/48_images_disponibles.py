"""Toute la regle avec ce qui est disponible au moment de decider. Modeles, erreurs de calibration, marges et suivi sont refaits (memes recettes que 32, 36 et 42).
passe : composites termines a la date de la visite, meteo jusqu'au jour de la visite. strict : composites termines au moins 8 jours avant, et seulement la pluie des jours precedents (aucune variable du jour)."""
import os, sys, glob, gzip, json, zipfile, collections, importlib.util, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor, HistGradientBoostingRegressor
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S = 79; im = mod("24_images_europe"); FI = lambda z, v, t: os.path.join(DATA, "disponible_%s_%s_%s.csv.gz" % (z, v, t))
def composites_californie(ll):
    C = {}
    for f in sorted(glob.glob(os.path.join(RAW, "modis_californie*.zip"))):
        z = zipfile.ZipFile(f)
        for n in z.namelist():
            if not n.endswith(".json.gz"): continue
            j = json.loads(gzip.decompress(z.read(n))); h = np.hypot(ll.lat - float(j["lfmc_site"]["lat"]), ll.lon - float(j["lfmc_site"]["lon"])); by = collections.defaultdict(dict)
            if h.min() > .002: continue
            for x in j["subset"]: by[x["calendar_date"]][x["band"].replace("sur_refl_", "")] = np.array(x["data"], float)
            for jour, b in by.items():
                if not all(k in b for k in im.B + ["state_500m"]) or len(b["b01"]) != 25: continue
                st = b["state_500m"].astype(int); R = np.stack([b[k] for k in im.B]) / 1e4; C[(h.idxmin(), pd.Timestamp(jour))] = (R, ((st & 3) == 0) & ((st >> 2 & 1) == 0) & ((st >> 10 & 1) == 0) & ((st >> 12 & 1) == 0) & ((R > 0) & (R < 1)).all(0))
    return C
def donnees(zone):
    if zone == "europe":
        M = pd.read_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis.csv.gz"), parse_dates=["date"]); M = M[~M.country.isin(EXCLUS)].reset_index(drop=True); M["sid"] = M.country + "|" + M.site.astype(str); C = im.composites("modis_europe_resultats.zip"); C.update(im.composites("modis_caceres_resultats.zip", "Spain|Majadas (Caceres)"))
        E = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); E = E[E.zone != "Italy"]; coup, garde = E.date.median(), set(E.sid)
    else:
        M = pd.read_csv(os.path.join(DATA, "californie_modis.csv.gz"), parse_dates=["date"]); C = composites_californie(M.groupby("sid")[["lat", "lon"]].first()); coup, garde = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), usecols=["date"], parse_dates=["date"]).date.median(), set(M.sid)
    M["b"] = np.floor(M.lat).astype(int).astype(str) + "_" + np.floor(M.lon).astype(int).astype(str); return M, C, coup, garde
def construit(zone):
    M0, comp, C, garde = donnees(zone); SAT = [c for c in M0 if c.startswith(("m_", "d_"))]
    for v, dl in (("passe", 0), ("strict", 8)):
        t0 = time.time(); X = im.variables(comp, M0.sid, M0.date, passe=True, delai=dl); M = M0.copy(); M[SAT] = X.reindex(columns=SAT).values; ok = M.m_ndvi.notna(); print(zone, v, "visites sans image %.1f %%" % (100 * (~ok).mean()), flush=True); M[SAT] = M[SAT].fillna(0)
        MET = [c for c in M if c.startswith(("Precip", "2m Air", "2m Dew", "Vapour", "10m", "2m Rel"))]; MET = [c for c in MET if "before" in c] if v == "strict" else MET; V = ["elev", "is_Shrub", "is_Tree", "doy_s", "doy_c"] + MET + SAT; xy = M.groupby("sid")[["lat", "lon"]].first(); ordre, n = M.b.unique(), M.groupby("b").size(); toutes, D, out, FO = [], [], [], {}
        def voisins(z): T = xy.loc[z.sid.unique()].values; return {s for s, q in xy.iterrows() if (np.abs(T - q.values).max(1) <= .25).any()}
        def modele(a, z, g): return (RandomForestRegressor(200, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=g).fit(a[V], a.y).predict(z[V]) + HistGradientBoostingRegressor(max_iter=150, learning_rate=.05, min_samples_leaf=20, random_state=g).fit(a[V], a.y).predict(z[V])) / 2
        for gr in range(5):
            r = np.random.default_rng(gr); ch = np.zeros(5); F = {}
            for b in r.permutation(ordre): k = int(np.argmin(ch)); F[b] = k; ch[k] += n[b]
            FO[gr] = F; fold = M.b.map(F).values
            for k in range(5):
                loin = (fold != k) & ~M.sid.isin(voisins(M[fold == k])) & ok; passe = loin & (M.date < C); z = M[(fold == k) & ok]; g = z[["sid", "date", "y"]]; toutes.append(g.assign(pred=modele(M[loin], z, gr))); D.append(g.assign(pred=modele(M[passe], z, gr)))
                for j in range(5):
                    c = M[(fold == j) & passe]
                    if j != k and len(c): out.append(c[["sid", "date", "y"]].assign(gr=gr, k=k, pred=modele(M[passe & (fold != j) & ~M.sid.isin(voisins(c))], c, gr)))
            print(zone, v, gr, "%.0f s" % (time.time() - t0), flush=True)
        moy = lambda L: pd.concat(L).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean(); moy(toutes).to_csv(FI(zone, v, "toutes"), index=False); moy(D).to_csv(FI(zone, v, "coupe"), index=False); N = pd.concat(out); N = N[N.sid.isin(garde)]
        tests = sorted(M.b[M.sid.isin(garde)].unique()); pd.concat([pd.concat([N[(N.gr == g) & (N.k == FO[g][b])] for g in range(5)]).groupby(["sid", "date"], as_index=False)[["y", "pred"]].mean().assign(bt=b) for b in tests]).to_csv(FI(zone, v, "calibration"), index=False)
def juge():
    m, f, ep = mod("39_marge_individuelle"), mod("44_marge_suivie"), mod("26_europe_principal"); R, L = [], []; lire = lambda *a: pd.read_csv(FI(*a), parse_dates=["date"])
    for zone, ref0, ref1, cal0, C, num in (("europe", m.E, m.O, m.ps_.calibration, m.CE, 0), ("californie", m.K, m.K0, m.pc_.calibration, m.CU, 1)):
        ici = ref1.groupby("sid")[["lat", "lon", "zone"]].first()
        for v in ("article", "passe", "strict"):
            if v == "article": x0, x, cal = ref0, ref1, cal0
            else:
                P = lire(zone, v, "calibration"); P["s"] = P.pred - P.y; P = {b: k.drop(columns="bt") for b, k in P.groupby("bt")}; cal = lambda la, lo, P=P: P[m.ps_.bloc(la, lo)]; x0 = lire(zone, v, "toutes"); x0 = x0[x0.sid.isin(ref0.sid)].merge(ref0[["sid", "date", "zone"]].drop_duplicates(), on=["sid", "date"]); x = lire(zone, v, "coupe"); x = x[x.sid.isin(ici.index)].join(ici, on="sid"); x["s"] = x.pred - x.y
            for z, k in x0.groupby("zone"):
                H, w = ep.moities(k, S), k.y < S; g = H.a > .5; R.append(dict(images=v, zone=z, visites=len(k), rmse=((k.pred - k.y)**2).mean()**.5, ratees=100 * (k.pred[w] >= S).mean(), encore="%d/%d" % ((g & (H.b > .5)).sum(), g.sum()), ensuite="%d/%d" % ((~g & (H.b > .5)).sum(), (~g).sum()), rho=spearmanr(H.a, H.b)[0]))
            Qc = m.marges(x, C, cal)[1]; Qe, Qm = f.departs(m, x, C, cal), f.departs(m, x, C, cal, mode="mesure"); d0, dc, dm = f.depart_site(Qe, Qc), Qc.individuelle.astype(float), f.depart_site(Qm, Qc); x = f.trie(x[x.sid.isin(Qc.index)]); u = [np.random.default_rng([num, i]).random(len(x)) for i in range(100)]
            L.append(f.un(f.suivre(x, C, Qc.standard95.astype(float), pas=0., mode="carte"), "standard95").assign(images=v, tirage=-1))
            for nom, k in (("regle", {}), ("suivie_carte", dict(mode="carte")), ("mesure", dict(mode="mesure"))):
                q = dict(regle=d0, suivie_carte=dc, mesure=dm)[nom]; L.append(f.un(f.suivre(x, C, q, dc, **k), nom).assign(images=v, tirage=-1)); L += [f.un(f.suivre(x, C, q, dc, cle=t < .2, **k), nom + "_un_sur_cinq").assign(images=v, tirage=i) for i, t in enumerate(u)]
            print(zone, v, "juge", flush=True)
    pd.DataFrame(R).to_csv(os.path.join(RES, "images_disponibles_recurrence.csv"), index=False); L = pd.concat(L); L.to_csv(os.path.join(RES, "images_disponibles.csv"), index=False); print(pd.DataFrame(R).round(2).to_string()); print(L.groupby(["zone", "marge", "images"])[["rmse", "non", "sites", "non_sec", "faux", "clairs", "evitees"]].median().round(1).to_string())
if __name__ == "__main__":
    for zone in ("europe", "californie"): construit(zone)
    juge()
