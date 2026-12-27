# Plan de confirmation en Californie

Écrit le 23 décembre 2026, avant de télécharger les images MODIS de Californie et avant tout calcul sur ces sites.

**Hypothèse.** Plus le paysage autour d'un site est hétérogène, plus la couverture de l'intervalle à 90 % y est basse.

**Données.** 262 sites de Californie avec au moins 20 relevés d'arbustes ou d'arbres depuis 2000 (33 592 relevés).

**Hétérogénéité.** Écart type du NDVI des pixels clairs dans le carré MODIS 5 x 5, médiane sur les composites reçus. Deux fenêtres de 10 composites au plus par site. En Méditerranée, cette version courte est corrélée à 0,96 avec la version complète (66 sites).

**Modèle.** Forêt aléatoire avec la météo seule, mêmes variables et réglages qu'en Méditerranée. Validation sur 5 groupes de sites jamais vus, 8 répétitions, calibration sur 25 % de sites entiers.

**Test principal.** Corrélation de Spearman entre l'hétérogénéité et la couverture moyenne du site.

**Règle de décision.**
- Confirmé : corrélation inférieure ou égale à -0,20 et p < 0,05.
- Non confirmé : tous les autres cas. L'indice n'est alors pas présenté comme validé.

**Description secondaire.** Part de sites sous 80 % par tiers d'hétérogénéité.

**Limite connue.** Ce test porte sur le modèle météo. Si l'indice est confirmé, le modèle avec MODIS devra être vérifié avec les images complètes.
