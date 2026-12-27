"""Reunit la Californie avec images et le reste des Etats-Unis (meteo), puis refait pour la Californie la recurrence, ses controles, l'apport des entrees et les points aveugles."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
from scipy.stats import spearmanr
sp = importlib.util.spec_from_file_location("m28", os.path.join(os.path.dirname(os.path.abspath(__file__)), "28_controles_region.py")); cr = importlib.util.module_from_spec(sp); sp.loader.exec_module(cr); ep = cr.ep; S = 79
U = pd.read_csv(os.path.join(DATA, "usa_final.csv.gz"), parse_dates=["date"], low_memory=False); e = pd.read_csv(os.path.join(DATA, "californie_images.csv.gz"), parse_dates=["date"]); e = e[e.groupby("sid").y.transform("size") >= NMIN]; X = {}
for c in ("meteo", "MODIS", "meteo + MODIS", "Duarte (publie)"):
    x = e[["sid", "date", "y", "lat", "lon"]].assign(pred=e[c], zone="California"); x["s"] = x.pred - x.y; x["bloc"] = np.floor(x.lat).astype(int).astype(str) + "_" + np.floor(x.lon).astype(int).astype(str); X[c] = x
x = ep.marges(X["meteo + MODIS"]).rename(columns={"Q": "commune"}); pd.concat([U.loc[U.zone != "California", ["sid", "date", "y", "pred", "s", "lat", "lon", "zone", "bloc", "commune"]], x[["sid", "date", "y", "pred", "s", "lat", "lon", "zone", "bloc", "commune"]]]).to_csv(os.path.join(DATA, "usa_images.csv.gz"), index=False)
T = pd.DataFrame([dict(entrees=c, **ep.bilan(k.assign(Q=x.commune), t)) for c, k in X.items() for t in (79, 100)]); T.to_csv(os.path.join(RES, "californie_bilan.csv"), index=False); print(T[["entrees", "seuil", "sites", "visites", "seches", "rmse", "biais", "biais_seches", "ratees", "ratees_ic", "rho", "rho_ic", "premiere", "encore", "autres", "autres_apres"]].round(2).to_string())
D = pd.DataFrame([dict(entrees=c, **cr.controles("California", k, np.random.default_rng(0))) for c, k in X.items()]); D.to_csv(os.path.join(RES, "californie_controles.csv"), index=False); print(D.round(3).to_string()); print("R2", 1 - (x.s**2).sum() / ((x.y - x.y.mean())**2).sum(), "humides vus humides", (x.pred[x.y >= S] >= S).mean())
K = pd.read_csv(os.path.join(DATA, "californie_passe.csv.gz"), parse_dates=["date"]); K = K[K.sid.isin(x.sid)]; C = U.date.median()
def part(k): k = k[k.y < S]; k = k[k.groupby("sid").y.transform("size") >= 5]; return k.groupby("sid").pred.agg(lambda p: (p >= S).mean())
j = pd.concat([part(K[K.date < C]), part(K[K.date >= C])], axis=1, keys=["a", "b"]).dropna(); f = j.a > .5; t = K[(K.date >= C) & (K.y < S) & K.sid.isin(j.index[f])]
print("points aveugles : encore %d/%d, autres %d/%d, rho %.2f, seches ensuite ratees aux points aveugles %.1f %%" % ((f & (j.b > .5)).sum(), f.sum(), (~f & (j.b > .5)).sum(), (~f).sum(), spearmanr(j.a, j.b)[0], 100 * (t.pred >= S).mean())); k = K[K.date >= C]; print("modele du passe, annees suivantes : erreur %.1f" % np.sqrt(((k.pred - k.y)**2).mean()))
