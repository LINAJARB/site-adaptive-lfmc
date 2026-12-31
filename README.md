# Site-adaptive conformal calibration of live fuel moisture estimates

Code for *Site-Adaptive Conformal Calibration of Satellite Live Fuel Moisture Estimates for Wildfire Monitoring* (L. Jarboui, 2026).

A satellite map of vegetation moisture can reach a good overall accuracy and still miss dryness at the same sites year after year. The framework combines the map, the last field measurement and a conformal margin that follows the errors of each site, then states whether the site can be declared wet or needs a visit.

![Framework](figures/framework.png)

## Quick start

1. Download the two public inputs into `raw/`, without unzipping them.

| File in `raw/` | Source |
|---|---|
| `Globe-LFMC-2_0_final.xlsx` | Globe-LFMC 2.0, [doi:10.6084/m9.figshare.25413790](https://doi.org/10.6084/m9.figshare.25413790) |
| `codigo_lfmc.zip`, `predicciones_cv_parte01.zip` to `predicciones_cv_parte04.zip` | Duarte Rojas et al. (2026), [doi:10.5281/zenodo.24986238](https://doi.org/10.5281/zenodo.24986238) |

The MODIS files (`modis_*.zip`) are already in `raw/`. At the first run, `run_all.py` groups the five Zenodo files into `raw/duarte_2026.zip`.

2. Install the libraries, then run everything.

```
pip install -r requirements.txt
python run_all.py
```

In Spyder, open `run_all.py` and press F5.

The full run takes about 6 hours on a laptop, without GPU or internet access. The versions used for the paper are listed in `versions_testees.txt`. The tables in `resultats/` are those of the paper, so `git diff resultats` after a run shows any difference.

## Layout

```
raw/               inputs (MODIS extracts included, two public files to download)
donnees_derivees/  site lists, AppEEARS requests and prepared inputs, to be kept in place
scripts/           one script per step, started in order by run_all.py
resultats/         result tables (CSV)
figures/           figures of the paper
data/, article/    intermediate files and LaTeX tables, written by the run
```

File names and comments inside the scripts are in French. The table below gives the role of each script, in running order.

| Script | Role |
|---|---|
| `01_donnees`, `02_intervalles` | field records, published weather-based estimates for the United States |
| `16_diagnostic`, `17_tableaux_article`, `19_sources` | visits of the United States used by the next steps |
| `18_figures_article`, `13_paysage_californie` | supplement: years, landscape heterogeneity (test fixed in advance in `plan_de_confirmation.md`) |
| `24_images_europe`, `25_caceres` | MODIS images matched to the Mediterranean visits, site of Cáceres |
| `30_modele_blocs` | European models, validation by blocks of 1 degree (longest step) |
| `26_europe_principal`, `27_calibration_equitable` | summary functions and margins |
| `28_controles_region` | recurrence of missed dryness and its controls |
| `36_passe_separe` | calibration errors from models that never saw the tested block |
| `35_californie_images`, `42_californie_passe`, `43_californie_bilan` | California with images and weather, models trained before the cut-off date, recurrence |
| `32_test_strict` | test on later years, with model and margins learned before a single date |
| `33_supplement`, `34_variantes`, `37_especes` | French sites, sensitivity, other margins, threshold sweep, species as input |
| `39_marge_individuelle` | starting margin of each site: past need plus conformal allowance |
| `44_marge_suivie` | full rule: estimate corrected by the last visit, margin adjusted after each visit, agreement of the two estimates when the last measurement is older than 21 days |
| `45_choix_passe`, `50_choix_modeles_passes` | choice of the settings on past years only |
| `46_modele_avec_passe` | same model, also trained on the past of the judged sites |
| `48_images_disponibles` | whole test repeated with the images and weather available at decision time |
| `49_verifications` | 100 draws of skipped visits, block bootstrap intervals, standard margin chosen on the past |
| `51_effort_egal`, `53_effort_egal_intervalles` | comparison at equal field effort |
| `54_mesure_sans_carte`, `55_mesure_plafonnee` | last field value without any map, then with a limit on its age (21, 35 and 60 days), gain from images with completed composites |
| `56_autres_dates_completes` | main test at five later dates, models trained again before each date |
| `57_marge_empruntee` | online margin borrowed from the recent errors of other sites, adapted from Tu and Giesecke (2026) |
| `52_apport_images` | weather, images, both, calendar or usual season as source of the estimate |
| `40_tableaux`, `29_figures_finales` | LaTeX tables and figures |

## Data and credits

- **Globe-LFMC 2.0**: Yebra et al. (2024), [doi:10.1038/s41597-024-03159-6](https://doi.org/10.1038/s41597-024-03159-6). To be cited with any reuse of the tables. The study covers the Mediterranean region and the United States. The Mediterranean model is trained on records of five countries (France, Spain, Italy, Tunisia and Türkiye).
- **Weather-based estimates for the United States**: Duarte Rojas et al. (2026), data under CC BY 4.0, code under MIT. Their models were trained by their authors.
- **MODIS MOD09A1 v061**: NASA, obtained from the ORNL DAAC web service.

## License

The code is released under the MIT license (see `LICENSE`). The data keep the terms of their sources listed above.
