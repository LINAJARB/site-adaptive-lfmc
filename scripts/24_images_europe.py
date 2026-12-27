"""Associe les images MOD09A1 (raw/modis_europe_resultats.zip) aux visites de Globe-LFMC autour de la Mediterranee. Une ligne par site, date et type (arbre ou arbuste)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
import collections, gzip, json, zipfile
B = ["b%02d" % i for i in range(1, 8)]; IN = np.array([r * 5 + c for r in (1, 2, 3) for c in (1, 2, 3)]); INDICES = ("ndvi", "ndwi", "ndii6", "ndii7", "vari")
def composites(fichier, nom=None):
    """Reflectance et pixels clairs de chaque composite, par site et date de debut."""
    C = {}; z = zipfile.ZipFile(os.path.join(RAW, fichier))
    for n in z.namelist():
        if not n.endswith(".json.gz"): continue
        j = json.loads(gzip.decompress(z.read(n))); s = nom or j["lfmc_site"]["country"] + "|" + str(j["lfmc_site"]["site"]); by = collections.defaultdict(dict)
        for x in j["subset"]: by[x["calendar_date"]][x["band"].replace("sur_refl_", "")] = np.array(x["data"], float)
        for jour, b in by.items():
            if not all(k in b for k in B + ["state_500m"]) or len(b["b01"]) != 25: continue
            st = b["state_500m"].astype(int); R = np.stack([b[k] for k in B]) / 1e4; C[(s, pd.Timestamp(jour))] = (R, ((st & 3) == 0) & ((st >> 2 & 1) == 0) & ((st >> 10 & 1) == 0) & ((st >> 12 & 1) == 0) & ((R > 0) & (R < 1)).all(0))
    return C
def indices(m): b1, b2, b3, b4, b5, b6, b7 = m; return dict(zip(B, m)) | dict(ndvi=(b2 - b1) / (b2 + b1), ndwi=(b2 - b5) / (b2 + b5), ndii6=(b2 - b6) / (b2 + b6), ndii7=(b2 - b7) / (b2 + b7), vari=(b4 - b1) / (b4 + b1 - b3), evi=2.5 * (b2 - b1) / (b2 + 6 * b1 - 7.5 * b3 + 1))
def resume(C, k):
    if k not in C: return None
    R, ok = C[k]; i = IN[ok[IN]]; return indices(R[:, i].mean(1)) if len(i) >= 3 else None
def variables(C, sites, dates, passe=False, delai=0):
    """Composite de la visite, sinon l'un des deux precedents. passe=True : seulement des composites termines a la date de la visite, ou delai jours plus tot."""
    L = []
    for s, d in zip(sites, dates):
        q = pd.Timestamp(d.year, 1, 1) + pd.Timedelta(days=(d.dayofyear - 1) // 8 * 8); suite = []
        for _ in range(6): suite.append(q); q = q - pd.Timedelta(days=8) if q.dayofyear > 1 else pd.Timestamp(q.year - 1, 1, 1) + pd.Timedelta(days=360)
        while passe and (d - suite[0]).days < 7 + delai: suite = suite[1:]
        a = resume(C, (s, suite[0])); pv = [x for x in (resume(C, (s, x)) for x in suite[1:3]) if x]; o = dict(have=(s, suite[0]) in C, lag=0)
        if a is None and pv: a = pv[0]; o["lag"] = 1
        if a: o.update({"m_" + k: v for k, v in a.items()}); o.update({"d_" + k: a[k] - np.mean([x[k] for x in pv]) for k in INDICES} if pv else {})
        L.append(o)
    return pd.DataFrame(L)
if __name__ == "__main__":
    g = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name="LFMC data"); g.columns = [str(c).strip() for c in g.columns]
    g = g.rename(columns={"Site name": "site", "Country": "country", "Latitude (WGS84, EPSG:4326)": "lat", "Longitude (WGS84, EPSG:4326)": "lon", "Sampling date (YYYYMMDD)": "date", "LFMC value (%)": "y", "Species functional type": "type", "Elevation (m.a.s.l)": "elev"}); g["date"] = pd.to_datetime(g.date.astype(str).str[:10], errors="coerce"); g["country"] = g.country.str.strip(); g["site"] = g.site.astype(str)
    MET = [c for c in g if c.startswith(("Precip", "2m ", "Vapour", "10m"))]; g = g[(g.y > 0) & (g.y < 400) & g.type.isin(["Tree", "Shrub", "Grass"]) & (g.date.dt.year >= 2000)]
    e = g.groupby(["country", "site", "date", "type"], as_index=False).agg({**{c: "first" for c in MET}, "y": "mean", "lat": "first", "lon": "first", "elev": "first"}); e["elev"] = e.elev.fillna(e.elev.median()); e = e.dropna(subset=MET); e = e[e.country.isin(MED) & e.type.isin(["Shrub", "Tree"]) & e.lat.between(30, 45)].reset_index(drop=True); e["year"] = e.date.dt.year; e["is_Shrub"], e["is_Tree"] = (e.type == "Shrub") * 1, (e.type == "Tree") * 1
    C = composites("modis_europe_resultats.zip"); e = pd.concat([e, variables(C, e.country + "|" + e.site, e.date)], axis=1); tot = len(e); e = e[e.m_ndvi.notna()].copy(); j = e.date.dt.dayofyear * 2 * np.pi / 365.25; e["doy_s"], e["doy_c"] = np.sin(j), np.cos(j)
    print("releves", tot, "avec image claire", len(e), "sites", e.site.nunique(), e.country.value_counts().to_dict()); e.to_csv(os.path.join(ICI, "donnees_derivees", "mediterranee_modis_sans_caceres.csv.gz"), index=False)
