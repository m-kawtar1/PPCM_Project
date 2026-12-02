# PPCM : biomarqueurs par analyse multi-omique et IA

Projet du module « Multiomics / Multimodal data integration » (Master BIAM, USMBA).

## Objectif
Identifier des biomarqueurs de la cardiomyopathie du péripartum (PPCM) à partir de données de protéomique et de métabolomique du ventricule gauche, avec sélection de features, machine learning, analyse de réseaux et de voies biologiques, et une partie Big Data (Scala/Spark).

## Données
Article : Li et al., Circ Heart Fail 2024 (https://doi.org/10.1161/CIRCHEARTFAILURE.124.011725), dépôt PRIDE PXD055986.
Les tables supplémentaires (fichier `circhf-2024-011725d-s01.xlsx`) sont à télécharger depuis la page de l'article et à placer dans `data/raw/` (non versionné).

- Protéomique : 4 176 protéines, 30 échantillons (18 donneurs, 6 DCM, 6 PPCM)
- Métabolomique : 206 métabolites, 19 échantillons (7 donneurs, 5 DCM, 7 PPCM)

## Installation
Python 3.13, puis `pip install -r requirements.txt`.

## Avancement
- [x] Étape 1 : données
- [ ] Étape 2 : contrôle qualité
- [ ] Étape 3 : analyse différentielle
- [ ] Étape 4 : sélection de features
- [ ] Étape 5 : intégration et machine learning
- [ ] Étape 6 : biologie (PPI, enrichissement, WGCNA)
- [ ] Étape 7 : Big Data (Scala/Spark)

## Limites
Très peu d'échantillons PPCM, et correspondance des échantillons entre protéomique et métabolomique inconnue.