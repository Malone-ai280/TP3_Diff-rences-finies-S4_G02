## Groupe et contributions

| Membre | Identifiant GitHub | Contributions concrètes |
|---|---|---|
| BORO Aliou Adama | Malone-ai280 | poisson 1d, tests Q1/Q2, convergence Q3-Q4, cas de transfert, figure 1 et CSV |
| HIEN Désiré | desihien379 | Le sujet définit pN = log(E∞(N) / E∞(2N)) / log 2 : l'ordre est attribué au maillage grossier N. Il n'existe donc que pour N = 20 et N = 40.Avant : p=[%nan, 
log(Einf(1:2)./Einf(2:3))/log(2)]; (valeurs décalées d'une ligne, affichées en N = 40 et N = 80).
Après : p=[log(Einf(1:2)./Einf(2:3))/log(2), %nan]; |
| À compléter | À compléter | À compléter |

## Objectif

Résoudre par différences finies, avec Scilab, l'équation de Poisson 1D, l'équation de la chaleur (schéma FTCS, étude de 
stabilité) et l'équation des ondes, puis vérifier la convergence et l'ordre de chaque schéma.

## Dépôt

- Lien du dépôt : à compléter.
- Le rapport déposé sur Moodle donne le lien du commit final. Le ZIP remis correspond à ce commit.

## Environnement et relance

- Version Scilab réellement utilisée : BORO Scilab 2025.1.0 ; HIEN Scilab 2027.0.0 ; 6.1.0 ATCHOLADI. Chaque membre a exécuté
  sa partie avec sa propre version.
- Mettre `TP_03_Differences_finies_depart.sce` dans un dossier, l'ouvrir dans Scilab, puis lancer dans la console :

```scilab
exec("TP_03_Differences_finies_depart.sce", -1);
```

- Le script se place dans son propre dossier (`chdir`). 
- Sorties produites dans le dossier du `.sce` :
  - Poisson : `TP3_poisson.csv`, `TP3_fig1_poisson.png`
  - Chaleur : `TP3_ftcs_convergence.csv`, `TP3_ftcs_stable_H.csv`, `TP3_ftcs_instable_H.csv`, `TP3_fig2_stabilite.png`, `TP3_fig3_profils.png`
  - Ondes : `TP3_ondes_convergence.csv`, `TP3_impulsion05.csv`, `TP3_impulsion05_erreur.csv`, `TP3_impulsion04.csv`,
`TP3_impulsion04_erreur.csv`, `TP3_ondes_stable.csv`, `TP3_ondes_instable.csv`, `TP3_fig4_ondes_mode.png`,
`TP3_fig5_impulsion.png`, `TP3_fig6_ondes_stabilite.png`

## Vérifications effectuées

Décrire les résultats des contrôles Q1/Q2, y compris le test dépendant du temps.
Expliquer les valeurs NaN légitimes dans les ordres et les diagnostics de stabilité.

## Fichiers et résultats

Lister les scripts complétés, CSV et figures, avec leur rôle. Garder les fichiers
lisibles dans GitHub : une archive seule ne permet pas de relire le code facilement.

## Synthèse et limites

Résumer les méthodes comparées, le choix thermique et les limites. Renvoi au rapport
de trois pages maximum déposé sur Moodle.

## Sources et aides

Citer les documents utilisés et l’usage éventuel de l’IA. Distinguer le code fourni
dans le kit et vos propres ajouts. Ne pas publier de mots de passe ou de documents du cours.
