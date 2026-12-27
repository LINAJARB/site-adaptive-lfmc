"""Figures de l'article (incendie)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import io, json, zipfile, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Nimbus Sans", "Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"], "mathtext.fontset": "cm", "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 8, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False, "savefig.dpi": 300, "savefig.bbox": "tight", "axes.unicode_minus": False})
SEC, FIA, VER, GR = "#B0281F", "#2A78D6", "#6D56A3", "#8A9099"; S = 79
t = pd.read_csv(os.path.join(DATA, "diagnostic.csv.gz"), low_memory=False, parse_dates=["fecha"]); xy = pd.read_csv(os.path.join(DATA, "test.csv.gz"), usecols=["sid", "lat", "lon"]).groupby("sid").first(); ca = t[t.ca.astype(bool)].copy()
K = zipfile.ZipFile(io.BytesIO(zipfile.ZipFile(os.path.join(RAW, "duarte_2026.zip")).read("codigo_lfmc.zip"))); G = json.loads(K.read([n for n in K.namelist() if n.endswith("countries.geojson")][0]))
def fond(b):
    for f in G["features"]:
        g = f["geometry"]
        for p in (g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]): x = np.array(p[0]); plt.plot(x[:, 0], x[:, 1], color="0.6", lw=.7, zorder=1)
    plt.xlim(b[0], b[1]); plt.ylim(b[2], b[3]); plt.gca().set_aspect(1.25); plt.xlabel(r"Longitude ($^\circ$)"); plt.ylabel(r"Latitude ($^\circ$)")
BC = (-124.8, -114.3, 32.3, 42.2)
# 1. ou la secheresse est ratee, et persistance
dry = ca[ca.y < S].copy(); dry["r"] = dry.pred >= S; dry["b"] = dry.groupby("sid").fecha.rank(pct=True) > .5
g = dry.groupby("sid").r.agg(["mean", "size"]); g = g[g["size"] >= 10].join(xy).sort_values("mean")
plt.figure(figsize=(7, 3.5)); plt.subplot(1, 2, 1); fond(BC); sc = plt.scatter(g.lon, g.lat, c=100 * g["mean"], cmap=matplotlib.colors.LinearSegmentedColormap.from_list("a", ["#CFE0F5", "#6D56A3", "#B0281F"]), vmin=0, vmax=100, s=16, lw=.3, edgecolor="white", zorder=3); plt.colorbar(sc, shrink=.75, label="Dry visits missed (%)"); plt.title("(a) Share of missed dry visits")
A, B = [dry[k].groupby("sid").r.agg(["mean", "size"]) for k in (~dry.b, dry.b)]; j = A.join(B, rsuffix="2").dropna(); j = j[(j["size"] >= 5) & (j["size2"] >= 5)]; rg = np.random.default_rng(0); m = j["mean"] > .5
plt.subplot(1, 2, 2); z = [100 * j[c] + rg.uniform(-1.2, 1.2, len(j)) for c in ("mean", "mean2")]; plt.scatter(z[0][~m], z[1][~m], s=11, color=FIA, alpha=.45, lw=0); plt.scatter(z[0][m], z[1][m], s=13, color=SEC, alpha=.8, lw=0); plt.axvline(50, color=GR, lw=.7, ls="--"); plt.axhline(50, color=GR, lw=.7, ls="--"); plt.xlabel("Missed in the first half (%)"); plt.ylabel("Missed in the second half (%)"); plt.title("(b) The same sites are missed again"); plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig_missed.png")); plt.close(); print("persistance", len(j), int(m.sum()))
# 2. deux sites
t["ok"] = 1; h = ca.groupby("sid").agg(n=("y", "size"), sec=("y", lambda x: (x < S).sum()), an=("fecha", lambda x: x.dt.year.nunique())).join(g["mean"]).dropna(); h = h[(h.n >= 120) & (h.an >= 8)]; bad = h[h.sec >= 30].sort_values("mean").index[-1]; good = h[(h.sec >= 40) & (h["mean"] <= .1)].sort_values("n").index[-1]
plt.figure(figsize=(7, 3.9))
for i, (s, n) in enumerate([(good, "(a) A site where dryness is detected"), (bad, "(b) A site where dryness is missed")]):
    v = ca[ca.sid == s].sort_values("fecha"); an = v.fecha.dt.year.value_counts().sort_index(); y1 = v.fecha.dt.year.max(); v = v[v.fecha.dt.year > y1 - 9]; w = v[(v.y < S) & (v.pred >= S)]; plt.subplot(2, 1, i + 1); plt.fill_between(v.fecha, v.pred - v.h1, v.pred, color=VER, alpha=.18, lw=0, label="Margin $Q$"); plt.plot(v.fecha, v.pred, color=FIA, lw=1, label="Estimate"); plt.plot(v.fecha, v.y, "o", ms=2.6, color="0.25", label="Field value"); plt.plot(w.fecha, w.y, "o", ms=3.4, color=SEC, label="Missed dry visit"); plt.axhline(S, color=SEC, lw=.8, ls="--"); plt.ylabel("LFMC (%)"); plt.title(n); plt.ylim(30, 225 if i == 0 else 180)
    if i == 0: plt.legend(ncol=4, loc="upper right", handlelength=1.4, columnspacing=1)
    print(n, s, "visites", int(h.n[s]), "seches", int(h.sec[s]), "ratees", round(h["mean"][s], 2), xy.loc[s].tolist())
plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig_examples.png")); plt.close()
# 3. duree : meme site, deux annees, secheresse ratee
L = []
for nom, z in [("Californian shrubs", ca), ("Other sites", t[~t.ca.astype(bool)])]:
    d = z[z.y < S].assign(r=lambda x: (x.pred >= S) * 1., an=lambda x: x.fecha.dt.year); a = d.groupby(["sid", "an"]).agg(r=("r", "mean"), n=("r", "size"), bloc=("bloc", "first")).reset_index(); a = a[a.n >= 3]; q = a.merge(a, on="sid"); q["e"] = q.an_y - q.an_x; q = q[q.e > 0].rename(columns={"bloc_x": "bloc"})
    for lo, hi in [(1, 1), (2, 2), (3, 4), (5, 7), (8, 11), (12, 16), (17, 25)]:
        k = q[q.e.between(lo, hi)]
        if k.sid.nunique() < 20: continue
        f = lambda x: spearmanr(x.r_x, x.r_y)[0]; ic = ic_blocs(f, k, 300); L.append(dict(jeu=nom, de=lo, a=hi, x=k.e.mean(), sites=k.sid.nunique(), paires=len(k), rho=f(k), bas=ic[0], haut=ic[1]))
L = pd.DataFrame(L); L.to_csv(os.path.join(RES, "article_annees.csv"), index=False); print(L.round(2).to_string(index=False))
# 4. marges
T = pd.read_csv(os.path.join(RES, "article_marges.csv")); plt.figure(figsize=(7, 2.9)); plt.subplot(1, 2, 1); a = T[(T.jeu == "tous") & T.marge.str.startswith("par site")]; b = a.marge.str[-4:].astype(float) * 100; ic = np.array([[float(q) for q in i.split("-")] for i in a.nonprot_ic]); plt.plot([0, 23], [0, 23], color=GR, lw=.8, ls="--"); plt.errorbar(b, 100 * a.non_proteges, yerr=[100 * a.non_proteges - ic[:, 0], ic[:, 1] - 100 * a.non_proteges], fmt="o", color=VER, ms=5, lw=1, label="Calibrated by site"); r = T[(T.jeu == "tous") & (T.marge == "par releve, 90 %")].iloc[0]; plt.axhline(100 * r.non_proteges, color=SEC, lw=1); plt.text(.5, 100 * r.non_proteges + .5, "Pooled records, 90 % level", color=SEC, fontsize=8); plt.xlabel(r"Accepted share of unprotected sites, $\beta$ (%)"); plt.ylabel("Observed share (%)"); plt.title("(a) Protection of unseen sites"); plt.legend(loc="lower right"); plt.xlim(0, 23); plt.ylim(0, 24)
plt.subplot(1, 2, 2)
for jeu, c, n in [("tous", GR, "All sites"), ("Californie, arbustes", FIA, "Californian shrubs")]: a = T[(T.jeu == jeu) & T.marge.str.startswith("par site")]; plt.plot(100 * a.humides_certifiees, 100 * a.seches_ratees, "o-", color=c, ms=5, lw=1, label=n)
for q, e in zip(a.itertuples(), ("20", "15", "10", "5")): plt.annotate(r"$\beta$=%s %%" % e, (100 * q.humides_certifiees, 100 * q.seches_ratees), xytext=(4, -11), textcoords="offset points", fontsize=7, color=FIA)
plt.xlabel("Wet visits certified (%)"); plt.ylabel("Dry visits declared reliably wet (%)"); plt.title("(b) Cost of protection"); plt.legend(loc="upper left"); plt.ylim(0, 8); plt.xlim(30, 72); plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig_margin.png")); plt.close()
# 5. carte a trois etats, meme mois, modele puis modele + marge
ca["m"] = ca.fecha.dt.to_period("M"); e = ca[ca.fecha.dt.month.isin([7, 8])].groupby("m").sid.nunique(); mo = e.idxmax(); v = ca[ca.m == mo].sort_values("fecha").groupby("sid").last().join(xy); mm = v.y < S; plt.figure(figsize=(7, 4.2)); print("carte", mo, len(v), "seches", int(mm.sum()))
for i, n in enumerate(["(a) Estimate alone", "(b) Estimate with site margin"]):
    plt.subplot(1, 2, i + 1); fond(BC); et = np.where(v.pred < S, 0, np.where((v.pred - v.h1 >= S) | (i == 0), 1, 2))
    for k, c, l in [(0, SEC, "Dry"), (1, FIA, "Wet" if i == 0 else "Reliably wet"), (2, VER, "To be checked")]:
        if (et == k).any(): plt.scatter(v.lon[et == k], v.lat[et == k], s=17, color=c, lw=0, label=l, zorder=2)
    w = (et == 1) & mm.values; plt.scatter(v.lon[w], v.lat[w], s=52, facecolor="none", edgecolor="black", lw=.8, label="Dry in the field, declared wet", zorder=3); plt.legend(loc="upper center", bbox_to_anchor=(.5, -.2), ncol=2, handletextpad=.1, columnspacing=.8, fontsize=8); plt.title(n); print(n, np.bincount(et, minlength=3), "seches declarees humides", int(w.sum()))
plt.tight_layout(); plt.savefig(os.path.join(FIG, "fig_states.png")); plt.close()
# 6. sources
C = pd.read_csv(os.path.join(RES, "courbes_difficulte.csv")); W = pd.read_csv(os.path.join(RES, "diagnostic_melange.csv")); W = W[W.descripteur == "desaccord"]; We = pd.read_csv(os.path.join(RES, "sources_espece_melange.csv")); E = pd.read_csv(os.path.join(RES, "sources_especes.csv")); g = E.groupby("espece").agg(n=("pli", "size"), d=("difficulte", "mean")); E = E[E.espece.isin(g.index[g.n >= 3])]; o = g.d[g.n >= 3].sort_values().index; plt.figure(figsize=(7, 3)); plt.subplot(1, 3, 1)
for i, e in enumerate(o): k = E[E.espece == e]; b = k.bas > 0; plt.plot([k.difficulte.min(), k.difficulte.max()], [i, i], color="0.85", lw=1, zorder=1); plt.scatter(k.difficulte[~b], [i] * (~b).sum(), s=12, color=GR, lw=0); plt.scatter(k.difficulte[b], [i] * b.sum(), s=16, color=SEC, lw=0, zorder=3)
nom = lambda e: (e.split(" ssp. ")[0].split()[0][0] + ". " + e.split(" ssp. ")[0].split()[1] + (" ssp. " + e.split(" ssp. ")[1][:4] + "." if " ssp. " in e else "")); plt.yticks(range(len(o)), [nom(e) for e in o], fontsize=7, style="italic"); plt.axvline(0, color=GR, lw=.7, ls="--"); plt.xlabel("Difficulty (LFMC points)"); plt.title("(a) Species")
plt.subplot(1, 3, 2)
for p in range(5): k = C[(C.descripteur == "desaccord") & (C.pli == p)]; b = k.bas > 0; plt.plot(k.x, k.difficulte, color=VER, alpha=.35, lw=.9); plt.scatter(k.x[b], k.difficulte[b], s=9, color=SEC, lw=0, zorder=3)
plt.axhline(0, color=GR, lw=.7, ls="--"); plt.xlabel("Disagreement (LFMC points)"); plt.ylabel("Difficulty (LFMC points)"); plt.title("(b) Models")
plt.subplot(1, 3, 3)
for i, k in enumerate([We, W]):
    for x, c, col, l in [(i - .15, "vrai", VER, "Observed"), (i + .15, "melange", GR, "Exchanged")]: plt.scatter([x] * 5, 100 * k[c], s=12, color=col, alpha=.7, lw=0, label=l if i == 0 else None); plt.plot([x - .1, x + .1], [100 * k[c].mean()] * 2, color=col, lw=2)
plt.xticks([0, 1], ["Species", "Models"]); plt.xlim(-.5, 1.5); plt.ylim(-2, 70); plt.ylabel("Large errors attributed (%)"); plt.title("(c) Exchange test"); plt.legend(loc="upper left", handletextpad=.1); plt.tight_layout(w_pad=.8); plt.savefig(os.path.join(FIG, "fig_sources.png")); plt.close(); print(g[g.n >= 3].round(1).to_string())
