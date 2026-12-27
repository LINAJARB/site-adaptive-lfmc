"""Table de terrain alignee ligne a ligne sur celle de Duarte Rojas et al. (273 674 releves)."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from commun import *
d = pd.read_excel(os.path.join(RAW, "Globe-LFMC-2_0_final.xlsx"), sheet_name=1, engine="calamine")
d = d.rename(columns={"Site name": "nom", "Country": "pays", "State/Region": "region", "Latitude (WGS84, EPSG:4326)": "lat", "Longitude (WGS84, EPSG:4326)": "lon", "Sampling date (YYYYMMDD)": "fecha", "LFMC value (%)": "y", "Elevation (m.a.s.l)": "z", "Species functional type": "type", "Species collected": "espece", "IGBP Land Cover": "sol"})
d["fecha"] = pd.to_datetime(d.fecha)
d = d[(d.y > 0) & (d.y < 400) & ~d["Isolated data point"].astype(bool) & (d.fecha >= "1982-01-01")]
d = d.drop_duplicates(subset=["lat", "lon", "fecha", "espece", "y"]).dropna(subset=["z"])
d = d[d.fecha >= "1984-01-20"].reset_index(drop=True)      # rayonnement NASA POWER absent avant cette date
assert len(d) == 273674, len(d)
d["pays"] = d.pays.str.strip(); d["year"] = d.fecha.dt.year
d["sid"] = d.lat.round(4).astype(str) + "_" + d.lon.round(4).astype(str)
d["bloc"] = np.floor(d.lat).astype(int).astype(str) + "_" + np.floor(d.lon).astype(int).astype(str)
d.loc[d.z > 9000, "z"] /= 3.28084 ** 2
d[["y", "lat", "lon", "fecha", "year", "sid", "bloc", "pays", "region", "z", "type", "espece", "sol"]].to_csv(os.path.join(DATA, "terrain.csv.gz"))
print("releves", len(d), "sites", d.sid.nunique())
