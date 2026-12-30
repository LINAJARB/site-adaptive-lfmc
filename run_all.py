"""Refait tout, dans l'ordre. Sous Spyder : ouvrir ce fichier et appuyer sur F5. Compter environ 4 h 50."""
import os, subprocess, sys, time, zipfile
ici = os.path.dirname(os.path.abspath(__file__))
# Reunit les fichiers telecharges un par un sur Zenodo (10.5281/zenodo.24986238) dans raw/duarte_2026.zip
D, P = os.path.join(ici, "raw", "duarte_2026.zip"), ["codigo_lfmc.zip"] + ["predicciones_cv_parte0%d.zip" % k for k in (1, 2, 3, 4)]
if not os.path.exists(D) and all(os.path.exists(os.path.join(ici, "raw", p)) for p in P):
    with zipfile.ZipFile(D, "w") as z: [z.write(os.path.join(ici, "raw", p), p) for p in P]
for f in ("Globe-LFMC-2_0_final.xlsx", "duarte_2026.zip", "modis_europe_resultats.zip", "modis_caceres_resultats.zip", "modis_californie_resultats.zip", "modis_californie_suite.zip"):
    if not os.path.exists(os.path.join(ici, "raw", f)): sys.exit("Il manque raw/" + f + " (voir README.md)")
for d in ("data", "resultats", "figures", os.path.join("article", "tikz")): os.makedirs(os.path.join(ici, d), exist_ok=True)
ORDRE = ["01_donnees", "02_intervalles", "16_diagnostic", "17_tableaux_article", "19_sources", "18_figures_article", "13_paysage_californie", "24_images_europe", "25_caceres", "30_modele_blocs", "26_europe_principal", "27_calibration_equitable", "28_controles_region", "36_passe_separe", "35_californie_images", "42_californie_passe", "43_californie_bilan", "32_test_strict", "33_supplement", "34_variantes", "37_especes", "39_marge_individuelle", "44_marge_suivie", "45_choix_passe", "46_modele_avec_passe", "48_images_disponibles", "49_verifications", "50_choix_modeles_passes", "51_effort_egal", "52_apport_images", "53_effort_egal_intervalles", "54_mesure_sans_carte", "55_mesure_plafonnee", "56_autres_dates_completes", "57_marge_empruntee", "40_tableaux", "29_figures_finales"]
for s in ORDRE:
    t = time.time(); print("\n=====", s, flush=True)
    r = subprocess.run([sys.executable, os.path.join(ici, "scripts", s + ".py")], capture_output=True, text=True, encoding="utf-8", errors="replace", env=dict(os.environ, PYTHONIOENCODING="utf-8")); print(r.stdout[-3000:])
    if r.returncode: print(r.stderr[-3000:]); sys.exit("Arret : " + s)
    print("fini en %.0f s" % (time.time() - t), flush=True)
print("\nTout est refait. Tableaux dans resultats, figures dans figures.")
