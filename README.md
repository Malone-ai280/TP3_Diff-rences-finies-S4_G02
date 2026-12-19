## Groupe et contributions

| Membre | Identifiant GitHub | Contributions concrètes |
|---|---|---|
| BORO Aliou Adama | Malone-ai280 | Programmation de la partie Poisson Q1 à Q4 ;  Vérification de la partie ondes Q11 à Q14 ; Analyse de la partie chaleur Q5 à Q9 |
| HIEN Désiré | desihien379 | Programmation de la partie chaleur FTCS, Q5 à Q9 ; Vérification de la partie Poisson ; Analyse de la partie ondes.|
| ATCHOLADI Essozimna Christian | Essozimna11 | Programmation de la partie  ondes, Q11 à Q14. Vérification de la partie chaleur. Analyse de la partie Poisson |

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
- Les fichiers CSV et PNG sont créés dans le dossier courant de Scilab : ouvrir le dossier du dépôt dans Scilab (ou double-cliquer sur le .sce) avant de lancer le script.
- Sorties produites dans le dossier du `.sce` :
  - Poisson : `TP3_poisson.csv`, `TP3_fig1_poisson.png`
  - Chaleur : `TP3_ftcs_convergence.csv`, `TP3_ftcs_stable_H.csv`, `TP3_ftcs_instable_H.csv`, `TP3_fig2_stabilite.png`, `TP3_fig3_profils.png`
  - Ondes : `TP3_ondes_convergence.csv`, `TP3_impulsion05.csv`, `TP3_impulsion05_erreur.csv`, `TP3_impulsion04.csv`,
`TP3_impulsion04_erreur.csv`, `TP3_ondes_stable.csv`, `TP3_ondes_instable.csv`, `TP3_fig4_ondes_mode.png`,
`TP3_fig5_impulsion.png`, `TP3_fig6_ondes_stabilite.png`


## Vérifications effectuées

- Poisson, vérifié par HIEN Désiré :  j'ai relancé le fichier sous Scilab 2027.0.0 après l'avoir fermé et rouvert.
  * Q1 refait à la main (N=4, f=2, α=0, β=1). Le système est : 2U1 − U2 = 1/8 ; −U1 + 2U2 − U3 = 1/8 ; −U2 + 2U3 = 9/8. La solution (7/16 ; 3/4 ; 15/16) = (0,4375 ; 0,75 ; 0,9375) vérifie les trois équations. Scilab affiche les mêmes valeurs. C'est aussi u(x) = 2x − x² aux points 0,25 ; 0,5 ; 0,75.
  * Tests affine et quadratique (N = 4, 10, 20) : les erreurs sont de l'ordre de 1e-16, bien inférieures à 1e-10.
  * Q3 : E∞ = 2,06e-03 ; 5,14e-04 ; 1,29e-04 pour N = 20, 40, 80. L'erreur est divisée par 4 quand N double : p = 2,00. Contrôle par la formule E∞ ≈ π²h²/12 : 2,06e-03 ; 5,14e-04 ; 1,29e-04. Les valeurs sont très proches de celles de Scilab.
  * Le résidu ρ∞ est de l'ordre de 1e-13 à 1e-12 : le système linéaire est bien résolu.
  * J'ai relu poisson1d : la matrice est tridiagonale (2 sur la diagonale, −1 à côté), b = h²f, et α et β sont ajoutés au premier et au dernier élément de b.
  * Résultat : conforme.
- Chaleur, vérifié par ATCHOLADI Christian : j'ai relancé le fichier sous Scilab 6.1.0 après l'avoir fermé et rouvert.
  * Q5 refait à la main (N=4, r=0,4, u0 = sin(πx)). Au centre : 1 + 0,4 × (√2 − 2) = 0,7657. Scilab affiche 0,7656854249. C'est conforme.
  * Q6 refait à la main avec la donnée (0, 0, 1, 0, 0) et r = 0,4. Après un pas : (0 ; 0,4 ; 0,2 ; 0,4 ; 0). Après deux pas, le centre vaut 0,2 + 0,4 × (0,4 − 0,4 + 0,4) = 0,36, comme dans Scilab. Avec une mise à jour « en place » (fausse), on obtient 0,2192.
  * Q7 (N=20, T=0,1, r=0,4) : m = 100 et dt = 0,001. L'erreur E∞ vaut 1,06e-03. La solution reste entre 0 et 0,372 (principe du maximum respecté).
  * Q8 : avec r=0,4 (m=100), G19 = 1 − 4r sin²(19π/40) = −0,59, donc stable. Avec r=0,597 (m=67), G19 = −1,37, donc instable. Scilab donne une norme max d'environ 1700 pour le cas instable.
  * Q9 : E∞ = 1,06e-03 ; 2,65e-04 ; 6,62e-05 pour N = 20, 40, 80, donc p = 2,00.
  * Résultat : conforme.
- Ondes, vérifié par BORO Aliou : j'ai relancé le fichier sous Scilab 2025.1.0 après l'avoir fermé et rouvert.
  * Q11 refait à la main (N=4, h=0,25, ν=0,8, donc dt=0,2 et m=1). Au centre : 1 + 0,32 × (√2 − 2) = 0,8125. Aux points x=0,25 et x=0,75 : 0,7071 + 0,32 × (1 − √2) = 0,5746. Scilab donne 0,81254834 au centre. C'est conforme.
  * Q12 : les erreurs sont 4,43e-04 ; 1,11e-04 ; 2,76e-05 pour N=20, 40, 80. Elles sont divisées par 4 quand N double, donc l'ordre est 2 (p = 2,0015 puis 2,0004). Ces valeurs sont les mêmes que celles du TD3.
  * Q14 : pour ν=0,8, on a |q| = 0,56 < 2, donc le schéma est stable et la norme reste borné par 1. Pour ν=1,081 (m=37), q = −2,67, donc |q| > 2 et la plus grande racine vaut environ 2,22. La perturbation 1e-6 est multipliée par un très grand nombre. Scilab donne une norme finale de 3,1e+06 : c'est bien instable.
  * Résultat : conforme.
- Tests intégrés dans le fichier `.sce`, que nous avons gardés : Q1 (7/16, 3/4, 15/16), cas affine et quadratique (erreur inférieure à 1e-10), Q5 (0,7656854249), Q6 (0,36 pour le schéma correct et 0,2192 pour la mise à jour en place, qui est fausse volontairement), principe du maximum en Q7, refus d'une donnée qui ne respecte pas les bords en Q11.
- Dans les CSV de convergence, la première valeur `Nan` de la colonne p est normale : pour calculer l'ordre, il faut deux valeurs de N, donc on ne peut pas le calculer pour la première.

## Analyse des résultats

### Poisson, par ATCHOLADI Christian
- On résout −u'' = f avec le schéma −U(i−1) + 2U(i) − U(i+1) = h² f(xi). Cela donne un système linéaire tridiagonal, que Scilab résout avec A\b.
- Les tests passent : Q1 donne (7/16 ; 3/4 ; 15/16), et les cas affine et quadratique sont exacts à moins de 1e-10. Le schéma est exact pour les polynômes de degré 2 ou moins.
- Pour u = sin(πx), l'erreur E∞ vaut 2,06e-03 ; 5,14e-04 ; 1,29e-04 pour N = 20, 40, 80. Quand N double, l'erreur est divisée par 4, donc l'ordre est p = 2,00. Sur le graphique log-log (figure 1), les courbes sont parallèles à la droite de pente 2.
- Le résidu ρ∞ est de l'ordre de 1e-13 à 1e-12. Il montre que le système linéaire est bien résolu, mais il ne mesure pas l'erreur par rapport à la solution exacte. Il faut donc regarder E∞ et E2,h pour juger la qualité de la solution.
- Le cas de transfert u* = 1 + 2x + sin(2πx), avec α = 1 et β = 3, donne aussi un ordre 2. Le code marche donc aussi avec des conditions aux bords non nulles.
- Conclusion : le schéma est d'ordre 2. Pour diviser l'erreur par 4, il suffit de doubler N.

### Chaleur, par BORO Aliou

- Le schéma est u_j(n+1) = u_j(n) + r (u_(j-1) − 2 u_j + u_(j+1)), avec r = dt/h².
- Pour un mode k, le facteur d'amplification est G_k = 1 − 4 r sin²(kπ/(2N)). Le schéma est stable si |G_k| ≤ 1, ce qui donne r ≤ 1/2.
- Cas stable, r = 0,4 (m = 100) : G19 = −0,59. Comme |G19| < 1, la perturbation 1e-6 sin(19πx) diminue à chaque pas. Après 100 pas, elle est multipliée par 0,59^100 ≈ 1e-23 : elle disparaît.
- Cas instable, r = 0,597 (m = 67) : G19 = −1,37. Comme |G19| > 1, la perturbation grandit. Après 67 pas, elle est multipliée par 1,37^67 ≈ 1,7e+09. La norme max passe de 1e-6 à environ 1700. La figure 2 montre ces deux comportements.
- Pour la convergence, on garde r = 0,4 et on fait N = 20, 40, 80. L'erreur E∞ vaut 1,06e-03 ; 2,65e-04 ; 6,62e-05. Elle est divisée par 4 quand N double, donc p = 2,00 (2,0037 puis 2,0009). Le schéma est d'ordre 2.
- Les profils de la figure 3 restent entre 0 et 1 (le maximum de la solution est 0,372 à t=0,1) et ils sont proches de la solution exacte exp(−π²t) sin(πx).
- Conclusion : il faut choisir dt tel que r ≤ 1/2. Ici, r = 0,4 est un bon choix.

### Ondes, par HIEN Désiré
- Le schéma est u_j(n+1) = 2 u_j(n) − u_j(n−1) + ν² (u_(j−1) − 2 u_j + u_(j+1)), avec ν = dt/h. Il faut deux niveaux anciens. Au premier pas, on utilise un facteur ½ν², car la vitesse initiale est nulle.
- Contrairement à la chaleur, l'onde n'est pas amortie : la norme max oscille comme |cos(πt)| entre 0 et 1, sans croître .
- Convergence (mode sin(πx), solution exacte cos(πt) sin(πx) à T = 0,4) : E∞ = 4,43e-04 ; 1,11e-04 ; 2,76e-05 pour N = 20, 40, 80. L'erreur est divisée par 4 quand N double, donc p = 2,00. Un petit déphasage est possible même avec un calcul stable, car la vitesse de l'onde dans le schéma n'est pas exactement 1 (c'est la dispersion numérique).
- Impulsion (N = 200) : elle se sépare en deux fronts de demi-hauteur qui partent à vitesse 1 dans des sens opposés, comme le dit la formule de d'Alembert ½[g(x−t) + g(x+t)]. L'erreur reste petite : de 2,7e-04 (t=0,05) à 8,0e-04 (t=0,2) pour le centre en 0,5.
- Avec le centre en 0,4, le front gauche touche le bord x=0 en premier, à t = 0,4 − 0,12 = 0,28. La formule reste utilisable jusqu'à cette date. À t = 0,28 l'erreur est de 1,09e-03.
- Stabilité (Q14) : avec ν = 0,8, le schéma est stable. Avec ν = 1,081 (m = 37), on a ν > 1, donc le critère CFL n'est pas respecté. Le mode 39 est amplifié par un facteur d'environ 2,22 à chaque pas, et la norme passe de 1 à 3,1e+06. Il faut donc ν ≤ 1.
- Conclusion : pour les ondes, il faut dt ≤ h. Si on divise h par 2, on divise aussi dt par 2.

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

## Réponses aux questions du sujet

**Q1.** Pour N = 4, h = 1/4, h²f = 2/16 = 1/8. Le système est : 2U1 − U2 = 1/8 ; −U1 + 2U2 − U3 = 1/8 ; −U2 + 2U3 = 1/8 + 1 = 9/8. Avec (7/16, 3/4, 15/16), on trouve 14/16 − 12/16 = 1/8 ; −7/16 + 24/16 − 15/16 = 1/8 ; −12/16 + 30/16 = 18/16 = 9/8. La solution exacte est u(x) = 2x − x² (−u'' = 2, u(0) = 0, u(1) = 1).

**Q2.** Tests affine (1 + 2x) et quadratique (2x − x²) réussis pour N = 4, 10, 20, avec une erreur inférieure à 10⁻¹⁰ (de l'ordre de 10⁻¹⁶). Transfert : u*(x) = 1 + 2x + sin(2πx) donne f = −u*'' = 4π² sin(2πx), α = u*(0) = 1 et β = u*(1) = 3. L'erreur n'est plus nulle (8,27e-03 ; 2,06e-03 ; 5,14e-04 pour N = 20, 40, 80), car sin(2πx) n'est pas un polynôme : le schéma n'est exact que pour les polynômes de petit degré.

**Q3 et Q4.** Voir le tableau, la figure 1 et le fichier `TP3_poisson.csv`. On obtient l'ordre pour les deux premiers maillages seulement : avec trois valeurs de N, il n'y a que deux ordres. Le résidu ρ∞ mesure seulement si le système linéaire est bien résolu (arrondis) ; l'erreur E∞ mesure la distance à la solution continue, due à la discrétisation : ce sont deux choses différentes. Le test quadratique ne permet pas d'observer l'ordre 2, car le schéma est exact pour ce polynôme : l'erreur est nulle quel que soit h.

**Q5.** Au centre après un pas, avec N = 4 et r = 0,4 : 1 + 0,4 × (√2 − 2) = 0,7656854249.

**Q6.** Avec (0, 0, 1, 0, 0) et r = 0,4, le centre vaut 0,36 après deux pas ; la mise à jour « en place » donne 0,2192. La différence vient du fait que, en place, le voisin de gauche est déjà modifié quand on calcule le point suivant : ce n'est plus le schéma FTCS, qui doit utiliser les anciennes valeurs. Pour N = 20, T = 0,1 et rcible = 0,4, on trouve m = 100, ∆t = 0,001 et un temps final égal à T.

**Q7.** E∞ = 1,06e-03 à T = 0,1. La solution reste entre 0 et 0,3716, donc 0 ≤ U ≤ 1. Ce contrôle physique ne prouve pas la convergence en général.

**Q8.** rcible = 0,4 : m = 100, r = 0,4, G19 = −0,59, |G19| < 1, donc stable. rcible = 0,6 : m = 67, r = 0,597, G19 = −1,37, |G19| > 1, donc le mode 19 est amplifié (figure 2).

**Q9.** Le calcul à r > 1/2 est conservé comme contre-exemple (`TP3_ftcs_instable_H.csv`). Il ne peut pas servir de résultat physique : la norme grossit alors que la solution exacte décroît ; ce qu'on voit n'est que l'amplification d'une erreur d'arrondi et de la perturbation. Convergence stable avec epsilon = 0 et rcible = 0,4 : p = 2,00. Comme ∆t varie en h², les erreurs d'espace et de temps sont toutes deux d'ordre h², et cette expérience ne les sépare pas.

**Q11.** Pour N = 4, T = 0,2, νcible = 0,8 et g = sin(πx), le centre vaut 0,81254834 (m = 1) ; g = 0 donne W = 0 ; les bords restent nuls ; W a la taille (N+1) × (m+1) ; une donnée incompatible avec les bords est refusée.

**Q12.** Pour N = 20, 40, 80, E∞ = 4,43e-04 ; 1,11e-04 ; 2,76e-05, donc p = 2,00 (ordre prévu : 2). Un déphasage est possible même avec un calcul stable : le schéma a une petite erreur sur la vitesse de l'onde (dispersion numérique), donc le profil peut être décalé en phase sans que le calcul explose.

**Q13.** L'impulsion se sépare en deux fronts de demi-amplitude, comparés à ½[g(x−t) + g(x+t)] tant que les supports n'atteignent pas un bord. Centre en 0,5 : valable jusqu'à t = 0,38, donc T = 0,2 convient. Centre en 0,4 : le front gauche touche x = 0 en premier, à t = 0,28 ; c'est la dernière date utilisable.

**Q14.** ν = 0,8 : stable, norme proche de 1. ν = 1,081 (m = 37) : racine dominante de z² − qz + 1 égale à 2,22, norme finale 3,1e+06. La solution continue reste bornée par 1 + 10⁻⁶, donc la croissance de la norme est bien de l'instabilité numérique.

## Synthèse et limites

- Les trois schémas (Poisson, chaleur FTCS, ondes) sont d'ordre 2 : l'erreur est divisée par 4 quand on double N.
- La chaleur FTCS n'est stable que si r ≤ 1/2. Nous avons utilisé r = 0,4. Avec r = 0,597, la perturbation est amplifiée et le calcul explose.
- Les ondes ne sont stables que si ν ≤ 1. Nous avons utilisé ν = 0,8. Avec ν = 1,081, la norme explose aussi.
- Limites : nous avons testé seulement N = 20, 40, 80, avec des conditions aux bords simples (bords fixes). L'erreur de temps et celle d'espace sont mélangées dans nos mesures, car dt dépend de h.
- La conclusion d'une page (Q10) est jointe à la remise sur Moodle dans le rapport.

## Sources et aides

- Documents utilisés : sujet du TP3 et kit du cours (CM03, TD3).
- Code fourni : le squelette `TP_03_Differences_finies_depart.sce`. Nos ajouts : le code complet des trois fonctions et tous les tests, figures et CSV.
- Code du cours repris : le sujet permet de s'appuyer sur le CM. Nos trois fonctions complétées suivent la construction des fonctions de `CM03_fonctions_Scilab.sci` (fichier non inclus dans le dépôt) : matrice tridiagonale et `A\b` pour `poisson1d` ; tableau `Unouveau` distinct pour `chaleurFTCS` ; premier pas avec le facteur ½ν² et récurrence centrée pour `ondes1d`. Nos modifications : validations simplifiées et récurrence des ondes réécrite avec trois tableaux distincts. Nos ajouts par rapport au CM : le transfert Q2 (u* = 1 + 2x + sin(2πx)), le test « en place » fautif de Q6, le contrôle du principe du maximum, l'étude de G19 de Q8, le transfert Q13 avec le centre en 0,4 et sa dernière date utilisable, l'enregistrement des six figures en PNG et les noms de fichiers `TP3_*`. Tests indépendants : calculs à la main (Q1, Q5, Q6, Q11), formule π²h²/12, valeurs du TD3, racines de z² − qz + 1.
- Aide de l'IA : nous avons utilisé Claude lorsqu'on arrivait pas à excécuter certains codes.
