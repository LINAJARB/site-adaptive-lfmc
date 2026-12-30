"""Tableaux LaTeX des marges, ecrits dans article/."""
import os, re, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
A = os.path.join(ICI, "article"); L = lambda n: pd.read_csv(os.path.join(RES, n + ".csv")); Z = ["France", "Spain", "California", "Interior West", "Texas"]
def ecrit(n, lignes): open(os.path.join(A, n + ".tex"), "w", encoding="utf-8").write("\n".join(lignes) + "\n\\bottomrule\n")
X = L("marge_suivie"); R = X[X.groupe == "tous"]; un = lambda z, m, t=R: t[(t.zone == z) & (t.marge == m)].iloc[0]
NOM = (("standard95", "Standard, 95\\,\\%"), ("mesure", "Last field value"), ("suivie_carte", "Map, own margin"), ("regle", "Proposed rule"))
ligne = lambda q: "%.1f & %d/%d & %d/%d & %.1f & %.1f & %.1f" % (q.rmse, q.non, q.sites, q.non_sec, q.sites_sec, q.faux, q.clairs, q.secs_parmi)
o = []
for z in Z:
    for i, (m, nom) in enumerate(NOM): o.append("%s & %s & %s\\\\" % (z if i == 0 else "", nom, ligne(un(z, m))))
    if z != "Texas": o.append("\\addlinespace[2pt]" if z != "California" else "\\midrule")
ecrit("tab_margins", o); ecrit("tab_published", ["%s & %s\\\\" % (nom, ligne(un("California, published", m))) for m, nom in NOM])
S3 = ("depart", "standard_suivie", "commune_suivie", "regle"); ecrit("tab_start", ["%s & %d & %s & %s\\\\" % (z, un(z, "depart").sites, " & ".join("%d" % un(z, m).non for m in S3), " & ".join("%.1f" % un(z, m).clairs for m in S3)) for z in Z])
T_ = L("visites_sautees").set_index(["zone", "controles", "marge"]); P_ = L("mesure_plafonnee").set_index(["zone", "controles", "solution"]); o = []
def sautees(z, m, c):
    n = un(z, "regle").sites_sec
    if m == "mesure_21":
        q = P_.loc[(z, c, m)]; s = "%d" % q.non_med if c in ("toutes", "aucun") else "%d (%d--%d)" % (q.non_med, q.non_bas, q.non_haut); return "%s & %d/%d & %.1f & %.0f & %.0f" % (s, q.non_sec_med, n, q.faux_med, q.clairs_med, q.evitees_med)
    if c in ("toutes", "aucun"): q = un(z, {"regle": "regle" if c == "toutes" else "aucun", "suivie_carte": "carte_aucun", "mesure": "mesure_aucun"}[m]); return "%d & %d/%d & %.1f & %.0f & %.0f" % (q.non, q.non_sec, n, q.faux, q.clairs, q.evitees)
    q = T_.loc[(z, c, "carte" if m == "suivie_carte" else m)]; return "%d (%d--%d) & %d/%d & %.1f & %.0f & %.0f" % (q.non_med, q.non_bas, q.non_haut, q.non_sec_med, n, q.faux_med, q.clairs_med, q.evitees_med)
DEUX = (("un_sur_cinq", "1 in 5"), ("aucun", "none")); BLOCS = (("Proposed rule", "regle", (("toutes", "all"), ("un_sur_deux", "1 in 2")) + DEUX), ("Map, own margin", "suivie_carte", DEUX), ("Last field value, 21 days", "mesure_21", DEUX), ("Last field value", "mesure", DEUX))
for z in ("France", "California", "Interior West"):
    lignes = [(bloc if i == 0 else "", nom, sautees(z, m, c)) for bloc, m, cs in BLOCS for i, (c, nom) in enumerate(cs)]
    for i, (bloc, nom, v) in enumerate(lignes): o.append("%s & %s & %s & %s\\\\" % (z if i == 0 else "(%d sites)" % un(z, "regle").sites if i == 1 else "", bloc, nom, v))
    if z != "Interior West": o.append("\\midrule")
ecrit("tab_feedback", o)
o = []
for z in Z:
    for i, (m, nom) in enumerate((("regle", "Proposed rule"), ("mesure_21", "Last field value, 21 days"), ("mesure_35", "35 days"), ("mesure_60", "60 days"), ("mesure", "no age limit"))): q, r = P_.loc[(z, "toutes", m)], P_.loc[(z, "un_sur_cinq", m)]; o.append("%s & %s & %d & %.0f & %d (%d--%d) & %.1f & %.0f & %.0f\\\\" % ("%s (%d)" % (z, un(z, "regle").sites) if i == 0 else "", nom, q.non_med, q.clairs_med, r.non_med, r.non_bas, r.non_haut, r.faux_med, r.clairs_med, r.evitees_med))
    if z != "Texas": o.append("\\addlinespace[2pt]")
ecrit("tab_capped", o)
F = L("marge_suivie_egal").set_index("zone"); ecrit("tab_equal", ["%s & %.1f & %.1f & %d & %d & %d & %d & %.1f & %.1f\\\\" % ((z,) + tuple(F.loc[z, ["clairs", "ind_clairs", "non", "ind_non", "non_sec", "ind_non_sec", "faux", "ind_faux"]])) for z in Z])
o = []
for g, nom in (("avec passe", "Ten visits or more"), ("sans passe", "Fewer than ten")):
    t = X[X.groupe == g]
    for i, z in enumerate(Z): o.append("%s & %s & %d & %s & %s\\\\" % (nom if i == 0 else "", z, un(z, "regle", t).sites, " & ".join("%d" % un(z, m, t).non for m, _ in NOM), " & ".join("%.1f" % un(z, m, t).clairs for m, _ in NOM)))
    if g == "avec passe": o.append("\\midrule")
ecrit("tab_own", o)
D = L("marge_suivie_dates"); o = []
for z in Z:
    for i, a in enumerate(sorted(D[D.zone == z].coupure.unique())): t = D[D.coupure == a]; o.append("%s & %d & %s\\\\" % (z if i == 0 else "", a, " & ".join("%d/%d & %d/%d & %.1f & %.1f" % (q.non, q.sites, q.non_sec, q.sites_sec, q.faux, q.clairs) for q in (un(z, "standard95", t), un(z, "regle", t)))))
    if z != "Texas": o.append("\\addlinespace[2pt]")
ecrit("tab_dates", o)
C = L("choix_passe"); C = C.groupby(["zone", "marge"])[["pct", "clairs"]].mean(); ecrit("tab_choice", ["%s%s & %s\\\\" % ("\\addlinespace[2pt]\n" if m == "suivie_2" else "", nom, " & ".join("%.1f & %.1f" % tuple(C.loc[(z, m)]) for z in Z)) for m, nom in (("standard95", "Standard, 95\\,\\%"), ("commune", "Common"), ("depart", "Past need and allowance (starting margin)"), ("erreur_moyenne", "Past mean error and allowance"), ("poids_appris", "Both, with weights learned from other sites"), ("besoin_recalcule", "Need computed again after each visit"), ("proportionnelle", "Margin proportional to the estimate"), ("lieux_semblables", "Needs of the most similar sites"), ("suivie_2", "Adjusted after each visit, $\\eta=2$"), ("suivie_3", "\\hspace{1em}$\\eta=3$"), ("suivie_5", "\\hspace{1em}$\\eta=5$ (this study)"), ("suivie_8", "\\hspace{1em}$\\eta=8$"), ("suivie_10", "\\hspace{1em}$\\eta=10$"))])
P = L("marge_suivie_reglages"); ecrit("tab_settings", ["%d & %.2f & %.2f & %d & %s\\\\" % (p, c, w, g, " & ".join("%d/%d & %.1f & %.1f" % (q.non, q.sites, q.faux, q.clairs) for q in (P[(P.zone == z) & (P.pas == p) & (P.cible == c) & (P.poids == w) & (P.age == g)].iloc[0] for z in ("France", "California", "Interior West")))) for p, c, w, g in ((5, .05, .75, 21), (2, .05, .75, 21), (3, .05, .75, 21), (8, .05, .75, 21), (10, .05, .75, 21), (5, .02, .75, 21), (5, .10, .75, 21), (5, .05, .5, 21), (5, .05, 1., 21), (5, .05, .75, 10), (5, .05, .75, 35))])
K = L("choix_poids").groupby(["zone", "marge"])[["pct", "clairs", "rmse"]].mean(); ecrit("tab_weights", ["%s%s & %.1f & %s\\\\" % ("\\addlinespace[2pt]\n" if m == "lisse_30" else "", nom, K.xs(m, level=1).rmse.mean(), " & ".join("%.1f & %.1f" % tuple(K.loc[(z, m), ["pct", "clairs"]]) for z in Z)) for m, nom in (("constant_0", "Map alone, $\\omega=0$"), ("constant_25", "$\\omega=0.25$"), ("constant_50", "$\\omega=0.50$"), ("constant_75", "$\\omega=0.75$ (this study)"), ("constant_100", "$\\omega=1$"), ("lisse_30", "Smoothed errors, 0.3"), ("lisse_50", "Smoothed errors, 0.5"), ("diminue_75", "$0.75$, decreasing with age"))])
K = L("choix_age").groupby(["controles", "marge", "zone"])[["pct", "clairs"]].mean().groupby(["controles", "marge"]).mean(); ecrit("tab_age", ["%s & %s\\\\" % (nom, " & ".join("%.1f & %.1f" % tuple(K.loc[(c, m)]) for c in ("toutes", "un_sur_cinq", "aucun"))) for m, nom in (("carte", "Map alone, own margin"), ("corrigee", "Corrected estimate only"), ("age_10", "Proposed rule, $A=10$ days"), ("age_21", "$A=21$ days (this study)"), ("age_35", "$A=35$ days"), ("age_60", "$A=60$ days"))])
# marge de depart : reglages et variantes (script 39)
R9, N, Q9 = L("marge_individuelle"), L("marge_individuelle_nombre"), L("marge_individuelle_parts"); Q9 = Q9[Q9.marge == "individuelle"]
ecrit("tab_visits", ["%s & %s\\\\" % ("%d" % n if n else "All", " & ".join("%d/%d & %.1f & %.1f" % (q.non, q.sites, q.faux, q.clairs) for q in ((N[(N.zone == z) & (N.visites == n)] if n else R9[(R9.zone == z) & (R9.marge == "individuelle")]).iloc[0] for z in ("France", "California", "Interior West")))) for n in (5, 10, 20, 40, 0)])
ecrit("tab_shares", ["%.1f & %.2f & %s\\\\" % (g, b, " & ".join("%.1f & %d/%d & %.1f & %.1f" % (q.Q, q.non, q.sites, q.faux, q.clairs) for q in (Q9[(Q9.zone == z) & (Q9.gamma == g) & (Q9.beta == b)].iloc[0] for z in ("France", "California")))) for g, b in ((.8, .05), (.8, .1), (.8, .2), (.7, .1), (.9, .1))])
ecrit("tab_variants", ["%s & %s\\\\" % (n, " & ".join("%.1f & %d/%d & %d/%d & %.1f & %.1f" % (q.Q, q.non, q.sites, q.non_sec, q.sites_sec, q.faux, q.clairs) for q in (R9[(R9.zone == z) & (R9.marge == m)].iloc[0] for z in ("France", "California")))) for m, n in (("standard90", "Standard, 90\\,\\% of the records"), ("standard95", "Standard, 95\\,\\% of the records"), ("commune", "Common margin"), ("individuelle", "Starting margin (this study)"), ("sans_correction", "Past need without allowance"), ("toutes_visites", "Starting margin, need on all visits only"), ("rapport_1", "Allowance by ratio, floor of 1 point"), ("rapport_10", "Allowance by ratio, floor of 10 points"))])
T, H = L("marge_suivie_seuils"), L("seuils"); ecrit("tab_thresholds", ["%d & %s\\\\" % (t, " & ".join("%.0f & %s & %s & %.2f & %.1f & %.0f" % (h.ratees, h.encore, h.ensuite, h.rho, q.faux, q.clairs) for q, h in ((T[(T.zone == z) & (T.seuil == t)].iloc[0], H[(H.zone == z) & (H.seuil == t)].iloc[0]) for z in ("France", "California")))) for t in range(70, 111, 5)])
# intervalles exacts de la part de sites non proteges
_t = pd.read_csv(os.path.join(RES, "marge_suivie.csv")); _t = _t[_t.groupe == "tous"].set_index(["zone", "marge"])
_b = L("non_proteges_blocs").set_index(["zone", "marge"]); _n = {"standard95": "standard95", "mesure": "mesure", "suivie_carte": "carte", "regle": "regle"}; _l = []
for z in Z: _l += [z + " & Exact & " + " & ".join("%.1f (%.1f--%.1f)" % tuple(_t.loc[(z, m), ["pct", "bas", "haut"]]) for m in _n) + r"\\", " & Blocks & " + " & ".join("(%.1f--%.1f)" % tuple(_b.loc[(z, m), ["bas", "haut"]]) for m in _n.values()) + r"\\"]
ecrit("tab_intervals", _l)
# part de l'erreur retrouvee a la visite suivante, selon le temps ecoule
_e = L("erreur_suivante"); _c = lambda z, a: (lambda q: "%.2f (%d)" % (q.pente, q.n) if q.n >= 30 else "--")(_e[(_e.zone == z) & (_e.de == a)].iloc[0])
ecrit("tab_carry", ["%s & %s\\\\" % (z, " & ".join(_c(z, a) for a in (0, 8, 16, 35, 100))) for z in Z])
_m = L("modele_avec_passe"); ecrit("tab_seen", ["%s%s & %s & %.1f & %.1f & %d/%d\\\\" % ("\\addlinespace[2pt]\n" if q.modele == "jamais vu" and i else "", q.zone if q.modele == "jamais vu" else "", "Site never seen" if q.modele == "jamais vu" else "Past visits learned", q.rmse, q.manquees, q.surtout_manques, q.sites) for i, q in enumerate(_m.itertuples())])
_a, _u = L("apport_toutes").set_index(["version", "zone", "entrees"]), L("apport_tirages"); _u = _u[_u.controles == .2].groupby(["version", "zone", "entrees"])[["non", "faux", "clairs", "evitees"]].quantile(.5, interpolation="higher"); _s = (("calendrier", "Regional calendar"), ("saison_du_site", "Usual season of the site"), ("meteo", "Weather"), ("images", "Images"), ("deux", "Images and weather"))
for _v, _nom in (("article", "tab_value"), ("strict", "tab_rule_inputs")): ecrit(_nom, ["%s%s & %s & %.1f & %.1f & %d/%d & %.1f & %.1f & %.1f\\\\" % ("\\addlinespace[2pt]\n" if i % 5 == 0 and i else "", z if i % 5 == 0 else "", n, a.rmse_carte, a.rmse, u.non, a.sites, u.faux, u.clairs, u.evitees) for i, (z, c, n) in enumerate((z, c, n) for z in ("France", "Spain", "California") for c, n in _s) for a, u in ((_a.loc[(_v, z, c)], _u.loc[(_v, z, c)]),)])
_v = L("apport_differences").set_index(["version", "zone", "deux_moins"]); ecrit("tab_gain", ["%s%s & %s & %s\\\\" % ("\\addlinespace[2pt]\n" if i % 4 == 0 and i else "", z if i % 4 == 0 else "", n.replace(" of the site", ""), " & ".join(_v.loc[(v, z, c), k].replace("-", "$-$") for v in ("article", "strict") for k in ("toutes_clairs", "clairs"))) for i, (z, c, n) in enumerate((z, c, n) for z in ("France", "Spain", "California") for c, n in _s[:4])])
_p = L("premieres_visites").set_index(["zone", "premieres", "controles", "depart"]); ecrit("tab_first", ["%s%s & %s & %.1f & %.1f & %.1f & %.1f & %.1f & %s & %s\\\\" % ("\\addlinespace[2pt]\n" if i % 5 == 0 and i else "", "%s (%d)" % (z, g(1, "propre").sites) if i % 5 == 0 else "", "All" if v > 1000 else "First %d" % v, g(1, "standard").clairs, g(1, "commune").clairs, g(1, "propre").clairs, g(1, "standard").faux, g(1, "propre").faux, g(1, "standard").propre_moins_clairs.replace("-", "$-$"), g(0, "standard").propre_moins_clairs.replace("-", "$-$")) for i, (z, v) in enumerate((z, v) for z in Z for v in (5, 10, 20, 50, 10**6)) for g in (lambda k, d, z=z, v=v: _p.loc[(z, v, "toutes" if k else "un_sur_cinq", d)],)])

# informations deja disponibles, niveau standard choisi sur le passe, reglages avec des modeles du passe
_q, _d = L("images_disponibles_recurrence").set_index(["zone", "images"]), L("images_disponibles"); _d = _d.groupby(["zone", "images", "marge"])[["non", "sites", "clairs", "evitees"]].quantile(.5, interpolation="higher"); _i = (("article", "Composite of the visit"), ("passe", "Completed composites"), ("strict", "Eight days earlier, past rain")); _z = ("France", "Spain", "California")
ecrit("tab_past", ["%s & %s & %.1f & %.1f & %s & %s & %.2f\\\\" % (z if k == 0 else "", n, q.rmse, q.ratees, q.encore, q.ensuite, q.rho) + ("\n\\addlinespace[2pt]" if k == 2 and z != "California" else "") for z in _z for k, (i, n) in enumerate(_i) for q in (_q.loc[(z, i)],)])
ecrit("tab_past_rule", ["%s & %s & %d & %d & %d & %.1f & %d & %.0f & %d\\\\" % (z if k == 0 else "", n, g("regle").sites, g("standard95").non, g("regle").non, g("regle").clairs, g("regle_un_sur_cinq").non, g("regle_un_sur_cinq").evitees, g("mesure_un_sur_cinq").non) + ("\n\\addlinespace[2pt]" if k == 2 and z != "California" else "") for z in _z for k, (i, n) in enumerate(_i) for g in (lambda m, z=z, i=i: _d.loc[(z, i, m)],)])
_f = L("standard_choisi_passe").set_index("zone"); ecrit("tab_equal_past", ["%s & %.1f & %.1f & %.1f & %d & %d & %.1f & %.1f\\\\" % (z, q.niveau, q.clairs, q.regle_clairs, q.non, q.regle_non, q.faux, q.regle_faux) for z in Z for q in (_f.loc[z],)])
_g = L("choix_modeles_passes").set_index(["reglage", "valeur", "controles", "zone"]); ecrit("tab_inner", ["%s & %s\\\\" % (n, " & ".join("%.1f & %d & %d & %.1f" % (_g.loc[(r, v, "toutes", z)].rmse, _g.loc[(r, v, "toutes", z)].non, _g.loc[(r, v, "aucun", z)].non, _g.loc[(r, v, "aucun", z)].clairs) for z in ("France", "California"))) for r, v, n in (("carte", 0, "Map, own margin"), ("poids", .25, "$\\omega=0.25$"), ("poids", .5, "$\\omega=0.50$"), ("poids", .75, "$\\omega=0.75$ (this study)"), ("poids", 1, "$\\omega=1$"), ("age", 10, "$A=10$ days"), ("age", 21, "$A=21$ days (this study)"), ("age", 35, "$A=35$ days"), ("age", 60, "$A=60$ days"))])
print("tableaux ecrits")
# marge empruntee aux autres sites (script 57)
_e = L("marge_empruntee").set_index(["zone", "version", "controles"]); _d = L("marge_empruntee_differences").set_index(["zone", "controles"]); _p = P_; o = []
for z in Z:
    r0, r5 = _p.loc[(z, "toutes", "regle")], _p.loc[(z, "un_sur_cinq", "regle")]
    for i, (nom, a, b) in enumerate((("Proposed rule", r0, r5), ("Borrowed margin, same estimate", _e.loc[(z, "regle", "toutes")], _e.loc[(z, "regle", "un_sur_cinq")]), ("Borrowed margin, map alone", _e.loc[(z, "carte", "toutes")], _e.loc[(z, "carte", "un_sur_cinq")]))): o.append("%s & %s & %d & %.1f & %.0f & %d (%d--%d) & %.1f & %.0f & %.0f\\\\" % ("%s (%d)" % (z, un(z, "regle").sites) if i == 0 else "", nom, a.non_med, a.faux_med, a.clairs_med, b.non_med, b.non_bas, b.non_haut, b.faux_med, b.clairs_med, b.evitees_med))
    if z != "Texas": o.append("\\addlinespace[2pt]")
ecrit("tab_borrowed", o); _s = lambda v: re.sub(r"-(?=\d)", "$-$", v)
ecrit("tab_borrowed_gain", ["%s & %s\\\\" % (z, " & ".join(_s(_d.loc[(z, c)][k]) for c in ("toutes", "un_sur_cinq") for k in ("non", "clairs"))) for z in Z])
# autres dates, modeles reentraines (script 56)
_a = L("autres_dates_completes"); o = []
for z in ("France", "Spain", "California"):
    for i, an in enumerate(sorted(_a[_a.zone == z].date.unique())): q = lambda s, c="toutes": _a[(_a.zone == z) & (_a.date == an) & (_a.solution == s) & (_a.controles == c)].iloc[0]; s, r, k = q("standard95"), q("regle"), q("regle", "un_sur_cinq"); o.append("%s & %d & %.1f & %d/%d & %.1f & %.1f & %d/%d & %.1f & %.1f & %d & %.0f\\\\" % (z if i == 0 else "", an, s.ratees, s.non, s.sites, s.faux, s.clairs, r.non, r.sites, r.faux, r.clairs, k.non, k.evitees))
    if z != "California": o.append("\\addlinespace[2pt]")
ecrit("tab_full_dates", o)
