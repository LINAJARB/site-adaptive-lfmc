"""Derniere mesure seule, sans aucune information de la carte (analyse de sensibilite).
Dans les scripts 44, 49, 51 et 53, la premiere visite d'un site sans mesure anterieure recoit l'estimation de la carte, et un site de moins de dix visites passees part de la marge commune de la carte.
Ici, un site sans mesure anterieure est toujours a verifier : cette visite est faite, ne sert ni aux besoins ni au suivi de la marge. La marge commune est celle de la derniere mesure elle-meme."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
def mod(n):
    sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
S, N, BAS = 79, 100, -1e4
if __name__ == "__main__":
    m, f = mod("39_marge_individuelle"), mod("44_marge_suivie"); L = []
    def sans_premiere(x):
        """Derniere mesure comme estimation, sans la premiere visite de chaque site."""
        x = f.estime(x, mode="mesure"); return x[x.groupby("sid").cumcount() > 0].reset_index(drop=True)
    for num, (x, C, calib) in enumerate(m.JEUX):
        x = f.trie(x); Qc = m.marges(x, C, calib)[1]; d0, dc = f.depart_site(f.departs(m, x, C, calib), Qc), Qc.individuelle.astype(float)
        dm = f.depart_site(f.departs(m, x, C, calib, mode="mesure"), Qc)                                 # version de l'article
        x1 = x[x.sid.isin(Qc.index)].reset_index(drop=True); neuf = ~x1.sid.map(x1.groupby("sid").date.min() < C)
        # la premiere visite est gardee dans x pour ne pas changer la liste des sites juges
        e = f.estime(x, mode="mesure"); e = e[(e.groupby("sid").cumcount() > 0) | (e.date >= C)]; Qm = m.marges(e, C, (lambda la, lo: sans_premiere(calib(la, lo))) if calib else None)[1]; dn = Qm.individuelle.reindex(Qc.index).astype(float)
        premiere = neuf & (x1.groupby("sid").cumcount() == 0); x2 = x1.copy(); x2.loc[premiere, "pred"] = BAS
        dn2 = dn + f.PAS * f.CIBLE * dn.index.isin(x1.sid[premiere])                                      # annule la baisse de marge due a cette visite
        for z in x1.zone.unique():
            i = (x1.zone == z).values; a, b = x1[i].reset_index(drop=True), x2[i].reset_index(drop=True); U = [np.random.default_rng([num, k]).random(len(x1))[i] for k in range(N)]
            V = dict(article=lambda c=None: f.suivre(a, C, dm, dc, cle=c, mode="mesure"), sans_carte=lambda c=None: f.suivre(b, C, dn2, dc, cle=c, mode="mesure"))
            def court(D): ok = D.pred - D.q >= S; w = D.y < S; return [int(f.non_proteges(D, D.q)[0].sum()), 100 * (ok & w).sum() / w.sum(), 100 * (ok & ~w).sum() / (~w).sum(), 100 * (~D.faite).mean()]
            but = np.mean([(~f.suivre(a, C, d0, dc, cle=u < .2).faite).mean() for u in U]); sites = a.sid[a.date >= C].nunique()
            for n, g in V.items():
                lo, hi = 0., 1.
                for _ in range(9): p = (lo + hi) / 2; lo, hi = (p, hi) if np.mean([(~g(u < p).faite).mean() for u in U[:20]]) > but else (lo, p)
                T, K, E = court(g()), np.array([court(g(u < .2)) for u in U]), np.array([court(g(u < p)) for u in U])
                L.append(dict(zone=z, version=n, sites=sites, sites_neufs=a.sid[premiere[i].values].nunique(), visites=int((a.date >= C).sum()), visites_carte=int(premiere[i].sum()), sites_sans_marge_propre=int(Qc.passe[a.sid.unique()].isna().sum()), toutes_non=T[0], toutes_faux=T[1], toutes_clairs=T[2], cinq_non=np.median(K[:, 0]), cinq_faux=np.median(K[:, 1]), cinq_evitees=np.median(K[:, 3]), effort_non=np.median(E[:, 0]), effort_bas=np.percentile(E[:, 0], 2.5), effort_haut=np.percentile(E[:, 0], 97.5), effort_faux=E[:, 1].mean(), effort_evitees=E[:, 3].mean())); print(L[-1], flush=True)
    pd.DataFrame(L).round(4).to_csv(os.path.join(RES, "mesure_sans_carte.csv"), index=False)
