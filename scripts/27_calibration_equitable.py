"""Calibration equitable entre regions : marge commune, marge equilibree (chaque region pese autant), marge par region. Matrice de transfert.
Meme procedure partout : la marge d'un site vient des sites d'autres blocs, jamais du sien."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
sp = importlib.util.spec_from_file_location("ep", os.path.join(os.path.dirname(os.path.abspath(__file__)), "26_europe_principal.py")); ep = importlib.util.module_from_spec(sp); sp.loader.exec_module(ep)
OUEST = ["Arizona", "Colorado", "Idaho", "Montana", "Nevada", "New Mexico", "Oregon", "Utah", "Wyoming", "Washington"]
g = pd.read_csv(os.path.join(DATA, "terrain.csv.gz"), index_col=0, low_memory=False).drop_duplicates("sid").set_index("sid")
t = pd.read_csv(os.path.join(DATA, "sources.csv.gz"), low_memory=False, parse_dates=["fecha"]).rename(columns={"fecha": "date"}); t["pays"] = t.sid.map(g.pays); t["lat"], t["lon"] = t.sid.map(g.lat), t.sid.map(g.lon)
t["zone"] = np.select([(t.pays == "USA") & (t.region == "California"), (t.pays == "USA") & t.region.isin(OUEST), (t.pays == "USA") & (t.region == "Texas"), t.pays == "France", t.pays == "Spain"], ["California", "Interior West", "Texas", "France", "Spain"], "")
def par_site(x): d = x.groupby("sid").agg(zone=("zone", "first"), lat=("lat", "first"), lon=("lon", "first")); d["q"] = pd.Series(ep.qk(x.s, x.sid), index=sorted(x.sid.unique())); return d
def pondere(q, z, b):
    w = 1 / z.map(z.value_counts()); w = w / w.sum(); n = z.value_counts().min() * z.nunique(); i = np.argsort(q.values); c = np.cumsum(w.values[i]); return q.values[i][min(np.searchsorted(c, min((1 - b) * (1 + 1 / n), 1) - 1e-12), len(q) - 1)]
def applique(x, Z, b=.10):
    d = par_site(x); R = {}
    for s in d.index:
        a = d[~((np.abs(d.lat - d.lat[s]) <= .5) & (np.abs(d.lon - d.lon[s]) <= .5)) & d.zone.isin(Z)]; m = a[a.zone == d.zone[s]]; R[s] = (rang(a.q.values, b), pondere(a.q, a.zone, b), rang(m.q.values, b) if len(m) >= 9 else np.nan)
    for i, n in enumerate(("commune", "equilibree", "par region")): x[n] = x.sid.map({s: v[i] for s, v in R.items()})
    return x
out = []
E = ep.charge(); E = E[(E.cfg == "meteo + MODIS")].copy(); E["zone"] = E.country; E1 = applique(E[E.zone.isin(["France", "Spain"])].copy(), ["France", "Spain"]); U = applique(t[t.zone.isin(["California", "Interior West", "Texas"])].copy(), ["California", "Interior West", "Texas"])
for jeu, x in (("Europe, meteo + MODIS", E1), ("Etats-Unis, meteo", U)):
    for z in x.zone.unique():
        for n in ("commune", "equilibree", "par region"):
            k = x[x.zone == z].dropna(subset=[n]); b = ep.bilan(k, 79, n, ic=False); out.append(dict(jeu=jeu, zone=z, marge_type=n, part_non_proteges=100 * b["non_proteges"] / b["sites"], **{c: b[c] for c in ("sites", "marge", "non_proteges", "ratees", "avec", "certifiees", "certif_dont_seches", "ete_certif")}))
T = pd.DataFrame(out); T.to_csv(os.path.join(RES, "calibration_equitable.csv"), index=False); print(T.round(1).to_string())
# transfert : marge apprise dans une region, appliquee a une autre (memes estimations meteo partout)
D = par_site(t[t.zone != ""]); Z = ["California", "Interior West", "Texas", "France", "Spain"]; r = np.random.default_rng(0); L = []
for a in Z:
    qa = D[D.zone == a].q.values
    for b in Z:
        x = t[t.zone == b]; Db = D[D.zone == b]
        if a == b: Q = pd.Series({s: rang(Db.q[~((np.abs(Db.lat - Db.lat[s]) <= .5) & (np.abs(Db.lon - Db.lon[s]) <= .5))].values, .10) for s in Db.index})
        else: Q = pd.Series(rang(qa, .10), index=Db.index)
        q = x.sid.map(Q); sec = x.y < 79; ok = x.pred - q >= 79; L.append(dict(apprise=a, appliquee=b, Q=Q.mean(), non_proteges=100 * ((x.s <= q).groupby(x.sid).mean() < .8).mean(), avec=100 * (ok & sec).sum() / sec.sum(), certifiees=100 * (ok & ~sec).sum() / (~sec).sum()))
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "transfert_regions.csv"), index=False)
for c in ("Q", "non_proteges", "avec", "certifiees"): print(c); print(L.pivot(index="apprise", columns="appliquee", values=c).loc[Z, Z].round(1).to_string())
