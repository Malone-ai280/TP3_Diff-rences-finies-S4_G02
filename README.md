## Groupe et contributions

| Membre | Identifiant GitHub | Contributions concrètes |
|---|---|---|
| BORO Aliou Adama | Malone-ai280 | Programmation de la partie Poisson Q1 à Q4 ;  Vérification de la partie ondes Q11 à Q14 ; Analyse de la partie chaleur Q5 à Q9 |
| HIEN Désiré | desihien379 | Le sujet définit pN = log(E∞(N) / E∞(2N)) / log 2 : l'ordre est attribué au maillage grossier N. Il n'existe donc que pour N = 20 et N = 40.Avant : p=[%nan,log(Einf(1:2)./Einf(2:3))/log(2)]; (valeurs décalées d'une ligne, affichées en N = 40 et N = 80).Après : p=[log(Einf(1:2)./Einf(2:3))/log(2), %nan]; |
| À compléter | À compléter | À compléter |

## Objectif

Résoudre par différences finies, avec Scilab, l'équation de Poisson 1D, l'équation de la chaleur (schéma FTCS, étude de 
stabilité) et l'équation des ondes, puis vérifier la convergence et l'ordre de chaque schéma.

## Dépôt

- Lien du dépôt : https://github.com/Malone-ai280/TP3_Diff-rences-finies-S4_G02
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

- Poisson, vérifié par HIEN Désiré : [ à completer].
- Chaleur, vérifié par ATCHOLADI Christian : [à compléter].
- Ondes, vérifié par BORO Aliou : j'ai relancé le fichier sous Scilab 2025.1.0 après l'avoir fermé et rouvert.
  * Q11 refait à la main (N=4, h=0,25, ν=0,8, donc dt=0,2 et m=1). Au centre : 1 + 0,32 × (√2 − 2) = 0,8125. Aux points x=0,25 et x=0,75 : 0,7071 + 0,32 × (1 − √2) = 0,5746. Scilab donne 0,81254834 au centre. C'est conforme.
  * Q12 : les erreurs sont 4,43e-04 ; 1,11e-04 ; 2,76e-05 pour N=20, 40, 80. Elles sont divisées par 4 quand N double, donc l'ordre est 2 (p = 2,0015 puis 2,0004). Ces valeurs sont les mêmes que celles du TD3.
  * Q14 : pour ν=0,8, on a |q| = 0,56 < 2, donc le schéma est stable et la norme reste près de 1. Pour ν=1,081 (m=37), q = −2,67, donc |q| > 2 et la plus grande racine vaut environ 2,22. La perturbation 1e-6 est multipliée par un très grand nombre. Scilab donne une norme finale de 3,1e+06 : c'est bien instable.
  * Résultat : conforme.
- Tests intégrés dans le fichier `.sce`, que nous avons gardés : Q1 (7/16, 3/4, 15/16), cas affine et quadratique (erreur inférieure à 1e-10), Q5 (0,7656854249), Q6 (0,36 pour le schéma correct et 0,2192 pour la mise à jour en place, qui est fausse volontairement), principe du maximum en Q7, refus d'une donnée qui ne respecte pas les bords en Q11.
- Dans les CSV de convergence, la première valeur `Nan` de la colonne p est normale : pour calculer l'ordre, il faut deux valeurs de N, donc on ne peut pas le calculer pour la première.

## Analyse des résultats

### Poisson, par ATCHOLADI Christian
[à compléter]

### Chaleur, par BORO Aliou

- Le schéma est u_j(n+1) = u_j(n) + r (u_(j-1) − 2 u_j + u_(j+1)), avec r = dt/h².
- Pour un mode k, le facteur d'amplification est G_k = 1 − 4 r sin²(kπ/(2N)). Le schéma est stable si |G_k| ≤ 1, ce qui donne r ≤ 1/2.
- Cas stable, r = 0,4 (m = 100) : G19 = −0,59. Comme |G19| < 1, la perturbation 1e-6 sin(19πx) diminue à chaque pas. Après 100 pas, elle est multipliée par 0,59^100 ≈ 1e-23 : elle disparaît.
- Cas instable, r = 0,597 (m = 67) : G19 = −1,37. Comme |G19| > 1, la perturbation grandit. Après 67 pas, elle est multipliée par 1,37^67 ≈ 1,7e+09. La norme max passe de 1e-6 à environ 1700. La figure 2 montre ces deux comportements.
- Pour la convergence, on garde r = 0,4 et on fait N = 20, 40, 80. L'erreur E∞ vaut 1,06e-03 ; 2,65e-04 ; 6,62e-05. Elle est divisée par 4 quand N double, donc p = 2,00 (2,0037 puis 2,0009). Le schéma est d'ordre 2.
- Les profils de la figure 3 restent entre 0 et 1 (le maximum de la solution est 0,372 à t=0,1) et ils sont proches de la solution exacte exp(−π²t) sin(πx).
- Conclusion : il faut choisir dt tel que r ≤ 1/2. Ici, r = 0,4 est un bon choix.

### Ondes, par HIEN Désiré
[ à completer]

## Fichiers et résultats

- `TP_03_Differences_finies_depart.sce` : fonctions `poisson1d`, `chaleurFTCS`, `ondes1d` et tous les tests.
- Poisson : `TP3_poisson.csv` (N, h, E∞, E2,h, p, ρ∞) et `TP3_fig1_poisson.png`.
- Chaleur : `TP3_ftcs_convergence.csv`, `TP3_ftcs_stable_H.csv`, `TP3_ftcs_instable_H.csv`, `TP3_fig2_stabilite.png`, `TP3_fig3_profils.png`.
- Ondes : `TP3_ondes_convergence.csv`, `TP3_impulsion05.csv`, `TP3_impulsion05_erreur.csv`, `TP3_impulsion04.csv`, `TP3_impulsion04_erreur.csv`, `TP3_ondes_stable.csv`, `TP3_ondes_instable.csv`, `TP3_fig4_ondes_mode.png`, `TP3_fig5_impulsion.png`, `TP3_fig6_ondes_stabilite.png`.

Résultats principaux :

| Problème | Résultat |
|---|---|
| Poisson (N = 20, 40, 80) | E∞ = 2,06e-03 ; 5,14e-04 ; 1,29e-04, donc p = 2,00 |
| Chaleur, r = 0,4 | stable, E∞ = 1,06e-03 ; 2,65e-04 ; 6,62e-05, donc p = 2,00 |
| Chaleur, r = 0,597 | instable, la norme monte jusqu'à environ 1700 |
| Ondes, ν = 0,8 | stable, E∞ = 4,43e-04 ; 1,11e-04 ; 2,76e-05, donc p = 2,00 |
| Ondes, ν = 1,081 | instable, la norme monte jusqu'à environ 3e+06 |

## Synthèse et limites

- Les trois schémas (Poisson, chaleur FTCS, ondes) sont d'ordre 2 : l'erreur est divisée par 4 quand on double N.
- La chaleur FTCS n'est stable que si r ≤ 1/2. Nous avons utilisé r = 0,4. Avec r = 0,597, la perturbation est amplifiée et le calcul explose.
- Les ondes ne sont stables que si ν ≤ 1. Nous avons utilisé ν = 0,8. Avec ν = 1,081, la norme explose aussi.
- Limites : nous avons testé seulement N = 20, 40, 80, avec des conditions aux bords simples (bords fixes). L'erreur de temps et celle d'espace sont mélangées dans nos mesures, car dt dépend de h.
- La conclusion d'une page (Q10) est jointe à la remise sur Moodle.

## Sources et aides

- Documents utilisés : sujet du TP3 et kit du cours (CM03, TD3).
- Code fourni : le squelette `TP_03_Differences_finies_depart.sce`. Nos ajouts : le code complet des trois fonctions et tous les tests, figures et CSV.
- Code du cours repris : pour le bloc ondes, notre fonction `ondes1d` et le bloc d'expériences sont adaptés de `CM03_fonctions_Scilab.sci` et de `CM03_ondes_experiences.sce`. Nos modifications : [à compléter par C]. Pour Poisson et la chaleur, nous n'avons pas utilisé de code du CM.
- Aide de l'IA : nous avons utilisé Claude lorsque on arrivait pas à excécuter certains codes.
