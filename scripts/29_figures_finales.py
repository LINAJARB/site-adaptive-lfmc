"""Figures et donnees TikZ de la version recentree sur l'Europe avec MODIS."""
import os, sys, importlib.util; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import gzip, json, zipfile, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, matplotlib.dates
def mod(n): sp = importlib.util.spec_from_file_location(n, os.path.join(os.path.dirname(os.path.abspath(__file__)), n + ".py")); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
ep = mod("26_europe_principal"); Qn = "commune"; S = 79
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"], "mathtext.fontset": "cm", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight", "axes.unicode_minus": False, "pdf.fonttype": 42})
SEC, FIA, VER, GR, VERT = "#B0281F", "#2A78D6", "#6D56A3", "#8A9099", "#2E8B57"
M = pd.read_csv(os.path.join(DATA, "europe_final.csv.gz"), parse_dates=["date"]); U = pd.read_csv(os.path.join(DATA, "usa_images.csv.gz"), parse_dates=["date"], low_memory=False)
COTES = [np.array(a) for a in json.load(gzip.open(os.path.join(ICI, "donnees_derivees", "cotes.json.gz"), "rt"))]
def fond(b, y=True):
    for a in COTES: plt.plot(a[:, 0], a[:, 1], color="0.6", lw=.6, zorder=1)
    plt.xlim(b[0], b[1]); plt.ylim(b[2], b[3]); plt.gca().set_aspect(1 / np.cos(np.radians((b[2] + b[3]) / 2))); plt.xlabel(r"Longitude ($^\circ$)"); plt.ylabel(r"Latitude ($^\circ$)" if y else "")
def part(x): d = x[x.y < S].assign(r=lambda z: z.pred >= S); p = d.groupby("sid").agg(m=("r", "mean"), n=("r", "size"), lat=("lat", "first"), lon=("lon", "first")); return p[p.n >= 10].sort_values("m")
# Figure 3
cm = matplotlib.colors.LinearSegmentedColormap.from_list("a", ["#D9DEE4", "#E3A6A0", "#B0281F"]); fig = plt.figure(figsize=(7.1, 5.6)); G = fig.add_gridspec(2, 2, hspace=.42, wspace=.3)
fig.add_subplot(G[0, 0]); fond((-7, 10.5, 38.3, 45.6)); p = part(M); sc = plt.scatter(p.lon, p.lat, c=100 * p.m, cmap=cm, vmin=0, vmax=100, s=26, lw=.3, edgecolor="0.3", zorder=3); plt.title("(a) France, Spain and Italy")
for x, y, s in ((-4.4, 41.2, "SPAIN"), (.6, 44.7, "FRANCE"), (5.0, 40.1, "Sardinia\n(Italy)")): plt.text(x, y, s, fontsize=7, color="0.45")
fig.add_subplot(G[0, 1]); fond((-125, -93.5, 25.5, 49.5), False); p = part(U); plt.scatter(p.lon, p.lat, c=100 * p.m, cmap=cm, vmin=0, vmax=100, s=11, lw=.2, edgecolor="0.3", zorder=3); plt.title("(b) United States"); b = fig.colorbar(sc, ax=fig.axes, shrink=.8, pad=.02, fraction=.03); b.set_label("Dry visits missed (%)")
gs = G[1, :].subgridspec(1, 3, wspace=.12); r = np.random.default_rng(0)
for i, (n, L) in enumerate([("(c) France, Spain, Italy", [("France", M, "o", "#1F3A6E"), ("Spain", M, "^", "#C2417C"), ("Italy", M, "*", VERT)]), ("(d) California", [("California", U, "o", "0.35")]), ("(e) Interior West and Texas", [("Interior West", U, "o", "0.55"), ("Texas", U, "^", "k")])]):
    fig.add_subplot(gs[i])
    for z, x, mk, c in L: h = 100 * ep.moities(x[x.zone == z], S)[["a", "b"]]; j = r.uniform(-1.5, 1.5, (2, len(h))); plt.scatter(h.a + j[0], h.b + j[1], marker=mk, s=60 if z == "Italy" else 18 if i == 0 else 11, color=c, alpha=.8 if i == 0 else .5, lw=0, label=z)
    plt.fill_between([50, 105], 50, 105, color="#F6E3E1", lw=0, zorder=0); plt.axvline(50, color=GR, lw=.7, ls="--", zorder=1); plt.axhline(50, color=GR, lw=.7, ls="--", zorder=1); plt.xlim(-5, 105); plt.ylim(-5, 105); plt.xticks([0, 50, 100]); plt.yticks([0, 50, 100], None if i == 0 else []); plt.title(n); plt.ylabel("Missed in the second half (%)" if i == 0 else ""); plt.xlabel("Missed in the first half (%)" if i == 1 else "")
    if i == 0: plt.text(52, 94, "missed in both", fontsize=7, color=SEC)
    if i != 1: plt.legend(loc=(.60, .04) if i == 0 else (.51, .03), handletextpad=.1, borderpad=0)
plt.savefig(os.path.join(FIG, "fig_missed.pdf")); plt.savefig(os.path.join(FIG, "fig_missed.png")); plt.close()
# Figure 4
X = "France|Roc du Bajanet"; d = M[M.y < S].assign(r=lambda z: z.pred >= S).groupby("sid").r.agg(["mean", "size"]); d = d[d["size"] >= 50]; bon = d[d.index.str.startswith("France")]["mean"].sort_values(); bon = bon[bon <= .1].index; bon = d.loc[bon]["size"].idxmax(); d = M[M.y < S].assign(r=lambda z: z.pred >= S).groupby("sid").r.agg(["mean", "size"]); d = d[d["size"] >= 30]; esp = d[d.index.str.startswith("Spain")]["mean"].idxmax()
fig5 = plt.figure(figsize=(7.1, 3.62)); LIEUX = [(X, "Roc du Bajanet", "Gard, France"), (esp, "Majadas", "Cáceres, Spain"), (bon, "La Charlotte", "Bouches-du-Rhône, France"), (M.sid[M.zone == "Italy"].iloc[0], "Le Prigionette", "Sardinia, Italy")]
fond5 = fig5.add_axes([0, 0, 1, 1]); fond5.set_xlim(0, 7.1); fond5.set_ylim(0, 3.62); fond5.axis("off"); INK, MUT = "#1F2937", "#7A828C"
for i, (s, n, ou) in enumerate(LIEUX):
    k = M[(M.sid == s) & (M.y < S)]; a = int((k.pred >= S).sum()); g = k.groupby(k.date.dt.year).agg(y=("y", "mean"), p=("pred", "mean")); h = g.p >= S; y0 = 3.62 - .03 - .785 * (i + 1); print(n, len(g), int(h.sum()), a, len(k))
    fond5.text(.08, y0 + .56, "(%s)" % "abcd"[i], fontsize=9, color=INK, va="center"); fond5.text(.32, y0 + .56, n, fontsize=9, fontweight="bold", color=INK, va="center"); fond5.text(.32, y0 + .36, ou, fontsize=7.5, color=INK, va="center"); fond5.text(.32, y0 + .17, "%d of %d missed" % (a, len(k)), fontsize=7.5, color=MUT, va="center")
    ax = fig5.add_axes([2.25 / 7.1, (y0 + .04) / 3.62, 4.75 / 7.1, .68 / 3.62]); ax.axhline(S, color=INK, lw=.8, ls=(0, (4, 3)), zorder=1)
    for t, q in g.iterrows(): c = SEC if q.p >= S else FIA; ax.plot([t, t], [q.y, q.p], color=c, lw=1.1, alpha=.75, zorder=2)
    ax.scatter(g.index, g.p, s=24, color=[SEC if v else FIA for v in h], ec="white", lw=.8, zorder=3); ax.scatter(g.index, g.y, s=11, color=INK, ec="white", lw=.6, zorder=4)
    ax.set_xlim(1999.2, 2022.8); ax.set_ylim(48, 118); ax.set_yticks([60, S, 100]); ax.tick_params(length=0, labelsize=7, colors=MUT, pad=2); ax.set_xticks([2000, 2005, 2010, 2015, 2020]); [ax.spines[q].set_visible(False) for q in ("top", "right", "bottom")]; ax.spines["left"].set_color("#B8BEC6"); ax.set_xticklabels([]); [fond5.text(2.25 + 4.75 * (t - 1999.2) / 23.6, y0 - .09, str(t), fontsize=7.3, color=MUT, ha="center", va="center") for t in ((2000, 2005, 2010, 2015, 2020) if i == 3 else ())]
fond5.text(2.3, 3.56, "LFMC (%)", fontsize=7.3, color=MUT, va="center")
y = .16
for x, c, t, d in ((.35, INK, "Field value", 13), (1.4, SEC, "Estimate above the threshold, dryness missed", 26), (4.2, FIA, "Estimate below, dryness seen", 26)): fond5.scatter([x], [y - .06], s=d, color=c, lw=0); fond5.text(x + .1, y - .06, t, fontsize=7.8, color=INK, va="center")
fond5.plot([6.05, 6.32], [y - .06] * 2, color=INK, lw=.8, ls=(0, (4, 3))); fond5.text(6.38, y - .06, "79 %", fontsize=7.8, color=INK, va="center")
plt.savefig(os.path.join(FIG, "fig_examples.pdf")); plt.savefig(os.path.join(FIG, "fig_examples.png")); plt.close()
# Figure 6 : annees suivantes
VI = pd.read_csv(os.path.join(DATA, "marge_suivie_visites.csv.gz"), parse_dates=["date"]); T = pd.read_csv(os.path.join(RES, "marge_suivie.csv")); T = T[T.groupe == "tous"].copy(); T["pct_sec"] = 100 * T.non_sec / T.sites_sec; Z = ["France", "Spain", "California", "Interior West", "Texas"]; N = ["France", "Spain", "California", "Interior\nWest", "Texas"]; plt.figure(figsize=(7.1, 4.6))
SER = [("standard95", "Standard, 95 %", "#B4BAC2"), ("mesure", "Last field value", "#8FCBA8"), ("suivie_carte", "Map, own margin", "#D98CB3"), ("regle", "Proposed rule", "#1F3A6E")]
for i, (c, t, haut) in enumerate((("pct", "(a) Unprotected sites (%)", 28), ("pct_sec", "(b) Sites unprotected on dry days (%)", 40), ("faux", "(c) Dry visits declared wet with margin (%)", 11), ("clairs", "(d) Wet visits declared wet with margin (%)", 78))):
    plt.subplot(2, 2, i + 1)
    for j, (m, n, col) in enumerate(SER):
        q = T[T.marge == m].set_index("zone").reindex(Z); x = np.arange(5) + .2 * (j - 1.5); plt.bar(x, q[c], .18, color=col, label=n)
    if i < 2: plt.axhline(10, color=SEC, lw=.9, ls="--")
    if i < 2: plt.text(4.62, 10, r" $\beta$", color=SEC, fontsize=9, ha="left", va="center")
    plt.ylim(0, haut); plt.xlim(-.55, 4.6); plt.tick_params(axis="x", length=0); plt.xticks(range(5), N, fontsize=7.5); plt.title(t)
h, l = plt.gca().get_legend_handles_labels(); plt.tight_layout(h_pad=1.4, w_pad=1.6, rect=(0, .05, 1, 1)); plt.gcf().legend(h, l, loc="lower center", ncol=4, handlelength=1, fontsize=8); plt.savefig(os.path.join(FIG, "fig_realtest.pdf")); plt.savefig(os.path.join(FIG, "fig_realtest.png")); plt.close()
# Figure : terrain, carte, estimation corrigee et limite basse, deux etes de trois sites
from matplotlib.lines import Line2D
plt.figure(figsize=(7.1, 2.9))
for i, (n, an) in enumerate((("Roc du Bajanet", (2009, 2010)), ("Le Bois Commun", (2009, 2010)), ("La Charlotte", (2009, 2010)))):
    k = VI[(VI.sid == "France|" + n) & VI.date.dt.year.isin(an)].sort_values("date").reset_index(drop=True); x = np.arange(len(k)) + (k.date.dt.year > an[0]).values * 1.5; plt.subplot(1, 3, i + 1); w = (k.y < S).values
    for a in an: j = (k.date.dt.year == a).values; plt.fill_between(x[j], k.limite[j], k.corrigee[j], color="#1F3A6E", alpha=.13, lw=0); plt.plot(x[j], k.pred[j], color="0.55", lw=1.3); plt.plot(x[j], k.corrigee[j], color="#1F3A6E", lw=1.6); plt.text(x[j].mean(), 141, str(a), fontsize=7.5, color="0.35", ha="center")
    plt.axhline(S, color=SEC, lw=.9, ls="--"); plt.plot(x[~w], k.y[~w], "o", color="k", ms=3.2); plt.plot(x[w], k.y[w], "o", color=SEC, ms=3.8); plt.ylim(35, 148); plt.xlim(-.8, x.max() + .8); plt.xticks([]); plt.title("(%s) %s" % ("abc"[i], n)); plt.ylabel("LFMC (%)" if i == 0 else ""); plt.xlabel("Successive visits")
    print("exemple", n, len(k), "secs", int(w.sum()), "carte humide", int((w & (k.pred >= S)).sum()), "avec marge", int((w & (k.limite >= S)).sum()), "erreur carte %.1f corrigee %.1f" % (np.sqrt(((k.pred - k.y)**2).mean()), np.sqrt(((k.corrigee - k.y)**2).mean())))
plt.tight_layout(w_pad=1, rect=(0, .1, 1, 1)); plt.gcf().legend([Line2D([], [], color="k", marker="o", ls="", ms=4), Line2D([], [], color=SEC, marker="o", ls="", ms=4), Line2D([], [], color="0.55", lw=1.4), Line2D([], [], color="#1F3A6E", lw=1.6), plt.Rectangle((0, 0), 1, 1, color="#1F3A6E", alpha=.13, lw=0)], ["Field value", "Field value, dry", "Map", "Corrected estimate", "Margin of the site"], loc="lower center", ncol=5, handlelength=1.4, fontsize=7.8, columnspacing=1.2); plt.savefig(os.path.join(FIG, "fig_follow.pdf")); plt.savefig(os.path.join(FIG, "fig_follow.png")); plt.close()
# Figure : age de la derniere mesure
A_ = pd.read_csv(os.path.join(RES, "marge_suivie_age.csv")); plt.figure(figsize=(7.1, 2.6))
for i, z in enumerate(("France", "California", "Interior West")):
    plt.subplot(1, 3, i + 1)
    for m_, n, c, mk in (("suivie_carte", "Map", "#C2417C", "s"), ("mesure", "Last field value", "#3E9B63", "^"), ("regle", "Corrected estimate", "#1F3A6E", "o")): q = A_[(A_.zone == z) & (A_.marge == m_)].sort_values("delai"); plt.plot(range(len(q)), q.rmse, marker=mk, color=c, lw=1.6, ms=5, label=n)
    plt.xticks(range(5), ["last\nvisit", "14", "30", "60", "200"]); plt.ylim(0, 48); plt.title("(%s) %s" % ("abc"[i], z)); plt.ylabel("Error (LFMC points)" if i == 0 else ""); plt.xlabel("Minimum age of the field value (days)" if i == 1 else "")
h, l = plt.gca().get_legend_handles_labels(); plt.tight_layout(w_pad=1, rect=(0, .08, 1, 1)); plt.gcf().legend(h, l, loc="lower center", ncol=3, handlelength=1.8, fontsize=8); plt.savefig(os.path.join(FIG, "fig_age.pdf")); plt.savefig(os.path.join(FIG, "fig_age.png")); plt.close()
# Figure : compromis entre visites evitees et protection
_c = pd.concat([pd.read_csv(os.path.join(RES, n)) for n in ("compromis_visites.csv", "mesure_plafonnee_effort.csv")]); _c["pct"] = 100 * _c.non / _c.sites; _c = _c.groupby(["zone", "solution", "controles"])[["pct", "faux", "evitees"]].median().reset_index(); plt.figure(figsize=(7.1, 4.3))
for l, (c, t, haut) in enumerate((("pct", "Unprotected sites (%)", 62), ("faux", "Dry visits declared wet\nwith margin (%)", 42))):
    for i, z in enumerate(("France", "California", "Interior West")):
        plt.subplot(2, 3, 3 * l + i + 1)
        for m_, n, col, mk in (("mesure", "Last field value", "#3E9B63", "^"), ("mesure_21", "Last field value, 21 days", "#7A5CC0", "D"), ("carte", "Map, own margin", "#C2417C", "s"), ("regle", "Proposed rule", "#1F3A6E", "o")): q = _c[(_c.zone == z) & (_c.solution == m_)].sort_values("evitees"); plt.plot(q.evitees, q[c], color=col, lw=1.5, marker=mk, ms=3.2, label=n); q = q[q.controles == .2]; plt.plot(q.evitees, q[c], "o", ms=9, mfc="none", mec=col, mew=1.2)
        plt.xlim(-1.5, 52); plt.ylim(-1.5, haut); plt.title("(%s) %s" % ("abcdef"[3 * l + i], z)); plt.ylabel(t if i == 0 else ""); plt.xlabel("Visits avoided (%)" if l else "")
h, l = plt.gca().get_legend_handles_labels(); plt.tight_layout(h_pad=1, w_pad=1, rect=(0, .06, 1, 1)); plt.gcf().legend(h, l, loc="lower center", ncol=4, handlelength=1.8, fontsize=8); plt.savefig(os.path.join(FIG, "fig_effort.pdf")); plt.savefig(os.path.join(FIG, "fig_effort.png")); plt.close()
# Figure France : sites et departements
_f = pd.read_csv(os.path.join(RES, "sites_france.csv")).set_index("site").dep; D = VI[(VI.zone == "France") & (VI.y < S)]; D = D.assign(dep=D.sid.str.split("|").str[1].map(_f), r=D.pred >= S, k=D.limite >= S).groupby("dep").agg(sites=("sid", "nunique"), secs=("r", "size"), pct=("r", "mean"), pct_marge=("k", "mean")).reset_index(); D[["pct", "pct_marge"]] *= 100; D = D[D.secs >= 10].sort_values("pct"); D.to_csv(os.path.join(RES, "france_departements_suite.csv"), index=False); print(D.round(1).to_string()); NOM = {"Alpes Maritimes": "Alpes-Maritimes", "Alpes de Haute Provence": "Alpes-de-Haute-Provence", "Corse du Sud": "Corse-du-Sud", "Haute Corse": "Haute-Corse", "Bouches du Rhone": "Bouches-du-Rhône", "Pyrénées Orientales": "Pyrénées-Orientales", "Ardeche": "Ardèche", "Lozere": "Lozère", "Drome": "Drôme", "Herault": "Hérault"}
fig = plt.figure(figsize=(7.1, 3.7)); G = fig.add_gridspec(1, 2, width_ratios=[1.5, 1], wspace=.86); fig.add_subplot(G[0]); fond((1.2, 9.9, 41.2, 45.2)); p = part(M[M.zone == "France"]); sc = plt.scatter(p.lon, p.lat, c=100 * p.m, cmap=cm, vmin=0, vmax=100, s=34, lw=.4, edgecolor="0.3", zorder=3);
for n, x, y in (("Aude", 2.0, 43.18), ("Pyr.-Or.", 1.45, 42.3), ("Hérault", 2.55, 43.95), ("Gard, Lozère,\nArdèche", 2.2, 44.55), ("Drôme", 4.95, 44.52), ("Vaucluse", 5.62, 44.27), ("B.-du-Rhône", 3.75, 42.98), ("Var", 6.2, 42.9), ("Alpes-Mar.", 7.45, 43.62), ("Corsica", 7.75, 42.95)): plt.text(x, y, n, fontsize=6.3, color="0.35", ha="left", va="center", zorder=4)
plt.plot([5.6, 5.24], [44.24, 44.0], color="0.45", lw=.5, zorder=2)
b = plt.colorbar(sc, orientation="horizontal", shrink=.8, pad=.2, fraction=.05); b.set_label("Dry visits missed (%)"); plt.title("(a) French sites")
fig.add_subplot(G[1]); y = np.arange(len(D)); [plt.plot([u, v], [w, w], color="0.8", lw=1.6, zorder=1) for u, v, w in zip(D.pct_marge, D.pct, y)]; plt.plot(D.pct, y, "o", ms=5.5, color=SEC, label="Map alone", zorder=2); plt.plot(D.pct_marge, y, "o", ms=5.5, color=VERT, label="Proposed rule", zorder=3, clip_on=False); plt.yticks(y, ["%s (%d, %d)" % (NOM.get(a, a), m, n) for a, m, n in zip(D.dep, D.sites, D.secs)], fontsize=7); plt.xlabel("Dry visits declared wet (%)"); plt.xlim(-3, 104); plt.title("(b) By department, later years"); plt.legend(loc="lower right", handletextpad=.1, fontsize=7.5); plt.savefig(os.path.join(FIG, "fig_france.pdf")); plt.savefig(os.path.join(FIG, "fig_france.png")); plt.close()
# Figure 6 : etats par mois
plt.figure(figsize=(7.1, 2.9))
for i, (z, x) in enumerate([("France", VI), ("Spain", VI), ("California", VI)]):
    v = x[x.zone == z]; e = np.where(v.corrigee < S, 0, np.where(v.limite >= S, 1, 2)); c = pd.crosstab(v.date.dt.month, e, normalize="index") * 100; n = v.groupby(v.date.dt.month).size(); c = c[n >= 40]; plt.subplot(1, 3, i + 1); b = 0
    for k, col, l in [(0, SEC, "Dry"), (2, VER, "To be checked"), (1, FIA, "Wet with margin")]: h = c.get(k, 0 * c[0]); plt.bar(c.index, h, .8, bottom=b, color=col, label=l); b = b + h
    [plt.text(o, 50, "not sampled", rotation=90, ha="center", va="center", fontsize=8, color="0.55") for o in ((3, 11) if z == "France" else ())]; plt.xlim(.4, 12.6); plt.xticks([1, 4, 7, 10], ["Jan", "Apr", "Jul", "Oct"]); plt.title("(%s) %s" % ("abc"[i], z)); plt.ylabel("Visits (%)" if i == 0 else "")
    if i == 1: plt.legend(ncol=3, loc="upper center", bbox_to_anchor=(.5, -.14), handlelength=1)
plt.tight_layout(w_pad=1); plt.savefig(os.path.join(FIG, "fig_season.pdf")); plt.savefig(os.path.join(FIG, "fig_season.png")); plt.close()
# TikZ
VE = VI[VI.zone.isin(["France", "Spain"])]
def carte(a, m): q = VE[(VE.date.dt.year == a) & (VE.date.dt.month == m)]; return q.assign(j=(q.date - pd.Timestamp(a, m, 15)).dt.days.abs()).sort_values(["j", "date"]).groupby("sid").first()
v = carte(2010, 8); print("carte aout 2010", len(v), "ecart max", v.j.max()); k = 51.5 / 16.7; MX = lambda a: (a + 6.7) * k; MY = lambda a: (a - 38.75) * k / np.cos(np.radians(42)); o = ["% genere par scripts/29_figures_finales.py"]; C = []
for a in COTES:
    a = a[(a[:, 0] > -9) & (a[:, 0] < 12) & (a[:, 1] > 37) & (a[:, 1] < 47.5)]
    if len(a) > 3:
        b = [a[0]]
        for q in a[1:]:
            if np.hypot(*(q - b[-1])) > .06: b.append(q)
        if len(b) > 3 and max(np.hypot(*(b[i + 1] - b[i])) for i in range(len(b) - 1)) < 1.5: C.append(r"\draw[muted!70,line width=.4pt] " + "--".join("(%.2fmm,%.2fmm)" % (MX(x), MY(y)) for x, y in b) + ";")
o.append(r"\newcommand{\contourE}{%s}" % "".join(C))
for nom, es, li in [("A", v.pred, v.pred), ("C", v.corrigee, v.limite)]: o.append(r"\newcommand{\europe%s}{%s}" % (nom, "".join(r"\fill[%s,draw=white,line width=.15pt] (%.2fmm,%.2fmm) circle (.8mm);" % ("dry" if e_ < S else "wet" if l_ >= S else "chk", MX(q.lon), MY(q.lat)) for q, e_, l_ in zip(v.itertuples(), es, li)))); print(nom, len(v), "secs", int((es < S).sum()), "humides", int((li >= S).sum()), "dont secs", int(((li >= S) & (v.y < S)).sum()))
w6 = carte(2009, 6); _d = pd.read_csv(os.path.join(DATA, "satellite_passe.csv.gz"), parse_dates=["date"]); _d = _d[(_d.date < M[M.zone != "Italy"].date.median()) & (_d.y < S)].groupby("sid").pred.agg(["size", lambda p: (p >= S).mean()]); _d.columns = ["n", "m"]; _a = _d.index[(_d.n >= 5) & (_d.m > .5)]; e6 = np.where(w6.corrigee < S, "dry", np.where(w6.limite >= S, "wet", "chk")); print("carte juin 2009", len(w6), pd.Series(e6).value_counts().to_dict(), "points aveugles", [a for a in _a if a in w6.index])
o.append(r"\newcommand{\europeJ}{%s}" % "".join(r"\fill[%s,draw=white,line width=.15pt] (%.2fmm,%.2fmm) circle (.8mm);" % (e, MX(q.lon), MY(q.lat)) for q, e in zip(w6.itertuples(), e6))); o.append(r"\newcommand{\aveugles}{%s}" % "".join(r"\draw[ink,line width=.5pt] (%.2fmm,%.2fmm) circle (1.3mm);" % (MX(q.lon), MY(q.lat)) for q in w6[w6.index.isin(_a)].itertuples()))
o.append(r"\newcommand{\faux}{%s}" % "".join(r"\draw[ink,line width=.45pt] (%.2fmm,%.2fmm) circle (1.25mm);" % (MX(q.lon), MY(q.lat)) for q in v[(v.pred >= S) & (v.y < S)].itertuples()))
x = v.loc[X]; print("X", x.date, x.y, x.pred, x.corrigee, x.limite); o.append(r"\newcommand{\EXx}{%.2f}\newcommand{\EXy}{%.2f}\newcommand{\EXterrain}{%.1f}\newcommand{\EXest}{%.1f}\newcommand{\EXmarge}{%.1f}\newcommand{\EXcor}{%.1f}" % (MX(x.lon), MY(x.lat), x.y, x.pred, x.corrigee - x.limite, x.corrigee))
z = M[M.sid == X].assign(an=lambda q: q.date.dt.year); z["sec"] = z.y < S; z["r"] = z.sec & (z.pred >= S); a = z.groupby("an")[["sec", "r"]].sum().reindex(range(2000, 2023), fill_value=0); w = 1.3; AX = lambda t: 2 + 41 * (t - 2000) / 22; AY = lambda n: 24 * n / a.sec.max()
o.append(r"\newcommand{\barres}{%s}\newcommand{\hdix}{%.2f}" % ("".join(r"\fill[slatebg!60!muted!40] (%.2fmm,0) rectangle (%.2fmm,%.2fmm);\fill[dry] (%.2fmm,0) rectangle (%.2fmm,%.2fmm);" % (AX(t) - w / 2, AX(t) + w / 2, AY(q.sec), AX(t) - w / 2, AX(t) + w / 2, AY(q.r)) for t, q in a.iterrows() if q.sec), AY(10)))
for t, n in ((2000, "A"), (2010, "B"), (2020, "C")): o.append(r"\newcommand{\an%s}{%.2f}" % (n, AX(t)))
best = None; zf = zipfile.ZipFile(os.path.join(RAW, "modis_europe_resultats.zip"))
for n in zf.namelist():
    if not n.endswith(".json.gz"): continue
    j = json.loads(gzip.decompress(zf.read(n)))
    if j["lfmc_site"]["site"] != "Roc du Bajanet": continue
    by = {}
    for b in j["subset"]: by.setdefault(b["calendar_date"], {})[b["band"]] = np.array(b["data"], float)
    for t, b in by.items():
        if "2010-07-28" <= t <= "2010-08-21" and "sur_refl_state_500m" in b: ok = ((b["sur_refl_state_500m"].astype(int) & 3) == 0).sum(); f = (b["sur_refl_b02"] - b["sur_refl_b01"]) / (b["sur_refl_b02"] + b["sur_refl_b01"]); best = max(best or (-1,), (ok, -abs((pd.Timestamp(t) - pd.Timestamp("2010-08-13")).days), t, f.tolist()))
f = np.array(best[3]).reshape(5, 5); print("fenetre", best[:3], f.min().round(2), f.max().round(2)); f = (f - f.min()) / np.ptp(f); o.append(r"\newcommand{\fenetreE}[1]{%s}" % "".join(r"\fill[ndvi!%d!white] (%d*#1,%d*#1) rectangle ++(#1,#1);" % (15 + 80 * f[i, j], j, 4 - i) for i in range(5) for j in range(5)))
s = z[z.an.between(2005, 2009)].sort_values("date"); tx = 34 * (s.date - pd.Timestamp("2005-01-01")).dt.days / 1826; Y = lambda q: 15 * (np.clip(q, 40, 160) - 40) / 120
o.append(r"\newcommand{\serieE}{%s%s}\newcommand{\seuilE}{%.2f}" % ("".join(r"\draw[blue,line width=.8pt] %s;" % "--".join("(%.2fmm,%.2fmm)" % q for q in zip(tx[i.index], Y(i.pred))) for _, i in s.groupby("an")), "".join(r"\fill[%s] (%.2fmm,%.2fmm) circle (.33mm);" % ("dry" if b < S else "ink", a, Y(b)) for a, b in zip(tx, s.y)), Y(S)))
# etape 1 : un ete au Roc du Bajanet ; etape 2 : marges de depart ; etape 4 : erreurs et marge de l'estimation corrigee
q = VI[(VI.sid == X) & (VI.date.dt.year == 2010)].sort_values("date").reset_index(drop=True); px = lambda i: 1 + 32 * i / (len(q) - 1); py = lambda a: 16 * (a - 55) / 75; lig = lambda c: "--".join("(%.2fmm,%.2fmm)" % (px(i), py(a)) for i, a in enumerate(q[c])); o.append(r"\newcommand{\eteCarte}{%s}\newcommand{\eteCor}{%s}\newcommand{\eteSeuil}{%.2f}\newcommand{\eteTerrain}{%s}" % (lig("pred"), lig("corrigee"), py(S), "".join(r"\fill[%s] (%.2fmm,%.2fmm) circle (.5mm);" % ("dry" if a < S else "ink", px(i), py(a)) for i, a in enumerate(q.y)))); print("ete 2010 erreur carte %.1f corrigee %.1f" % (np.sqrt(((q.pred - q.y)**2).mean()), np.sqrt(((q.corrigee - q.y)**2).mean())))
for n, t in (("La Charlotte", "Cha"), ("Roc du Bajanet", "Roc"), ("Boussal", "Bou")): q = VI[VI.sid == "France|" + n].iloc[0]; o.append(r"\newcommand{\p%s}{%.1f}\newcommand{\i%s}{%.1f}" % (t, q.passe, t, q.depart)); print(n, round(q.passe, 1), round(q.correction, 1), round(q.depart, 1))
_q = VI[VI.passe.isna() & (VI.zone == "France")].groupby("sid").depart.first(); o.append(r"\newcommand{\iCom}{%.1f}" % _q.median()); print("commune", _q.describe().round(1).to_dict())
q = VI[VI.sid == X].sort_values("date").head(20); A = q.individuelle.values; e = (q.corrigee - q.y).values; o.append(r"\newcommand{\suiviE}{%s}" % "--".join("(%.2f,%.2f)--(%.2f,%.2f)" % (i, a, i + 1, a) for i, a in enumerate(A)))
o.append(r"\newcommand{\erreursE}{%s}" % "".join((r"\draw[dry,line width=.7pt] (%.2f,%.2f)--(%.2f,%.2f);\fill[dry] (%.2f,%.2f) circle (.75mm);" % (i + .5, a, i + .5, b, i + .5, b)) if b > a else r"\fill[wet] (%.2f,%.2f) circle (.55mm);" % (i + .5, max(b, 0)) for i, (a, b) in enumerate(zip(A, e)))); print("etape 4", len(e), "erreurs au-dela", int((e > A).sum()), "max", e.max().round(1), "min", e.min().round(1))
open(os.path.join(ICI, "article", "tikz", "donnees_europe.tex"), "w").write("\n".join(o))
