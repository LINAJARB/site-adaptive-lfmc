import os, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd
ICI = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RAW, DATA, RES, FIG = [os.path.join(ICI, d) for d in ("raw", "data", "resultats", "figures")]
for d in (DATA, RES, FIG): os.makedirs(d, exist_ok=True)
ALPHA, SEUIL, NMIN = 0.10, 0.80, 20      # intervalle a 90 %, site mal couvert sous 80 %, visites minimales
LIGNEUX = ["Tree", "Shrub", "Small tree", "Large shrub", "Shrub/Small tree", "Subshrub"]
MED = ["France", "Spain", "Italy", "Tunisia", "Portugal", "Türkiye"]
EXCLUS = ["Israel"]                      # pays non retenu, a declarer dans l'article

def rang(q, b=.10):
    """Valeur de rang (n + 1)(1 - b) parmi n valeurs, infinie quand ce rang depasse n (pas assez de sites pour conclure)."""
    q = np.sort(np.asarray(q, float)); i = int(np.ceil((len(q) + 1) * (1 - b) - 1e-9)); return q[i - 1] if i <= len(q) else np.inf

def quantile_conforme(s, alpha=ALPHA):
    s = np.sort(np.asarray(s)); return s[min(int(np.ceil((len(s) + 1) * (1 - alpha))), len(s)) - 1]

def visites(o):
    """Une ligne par site et date : couverture moyenne et erreur moyenne des echantillons du jour."""
    return o.groupby(["sid", "fecha"], as_index=False).agg(cov=("cov", "mean"), err=("err", "mean"), h=("h", "first"), year=("year", "first"), bloc=("bloc", "first"))

def ic_blocs(f, t, n=1000, seed=0):
    """Intervalle a 95 % par reechantillonnage de blocs de 1 degre."""
    r = np.random.default_rng(seed); g = [x for _, x in t.groupby("bloc")]
    v = [f(pd.concat([g[i] for i in r.integers(0, len(g), len(g))])) for _ in range(n)]; return np.nanpercentile(v, [2.5, 97.5])
