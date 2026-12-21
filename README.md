# Méthodes numériques pour l'ingénieur : codes MATLAB du livre

Programmes du livre *Méthodes numériques pour l'ingénieur, du débutant à l'ingénieur de bureau d'études*
(Dr. Mohamed JANANE ALLAH) : un script par chapitre et une bibliothèque commune.
Chaque chapitre du livre renvoie ici : le script du même numéro imprime les nombres cités dans le chapitre.

## Utilisation

Ouvrez MATLAB dans ce dossier, puis :

```matlab
lancer(1:14)   % exécute tous les chapitres (environ 30 s)
lancer(7)      % un seul chapitre
```

- `chap01.m` à `chap14.m` : un script par chapitre ; il imprime les nombres cités dans le livre et écrit les figures dans `figures/`.
- `lib/` : fonctions communes (tableau plus bas) : élimination de Gauss, Thomas, itérations (Jacobi, Gauss-Seidel, SOR), gradient conjugué, Newton, poids de différences finies, volumes finis 1D, éléments finis 1D (P1, P2) et 2D (triangle P1, CST, Q4).
- `sorties/` : sorties texte de référence (`chapNN.txt`) pour comparer vos résultats. Avec MATLAB R2021a (Windows), `lancer(1:14)` les redonne exactement ; d'une version ou d'une machine à l'autre, les derniers chiffres des quantités de l'ordre de l'erreur d'arrondi peuvent changer. `lancer` réécrit ces fichiers : avec Git, `git diff sorties/` montre les écarts ; sinon copiez le dossier avant de relancer.

## Chapitres

| Script | Chapitre du livre |
|---|---|
| `chap01.m` | 1. Erreurs, normes et conditionnement |
| `chap02.m` | 2. Systèmes linéaires : méthodes directes |
| `chap03.m` | 3. Systèmes linéaires : méthodes itératives |
| `chap04.m` | 4. Systèmes non linéaires |
| `chap05.m` | 5. Équations différentielles ordinaires |
| `chap06.m` | 6. Des équations aux dérivées partielles au calcul |
| `chap07.m` | 7. Différences finies : problèmes stationnaires |
| `chap08.m` | 8. Différences finies : problèmes instationnaires |
| `chap09.m` | 9. Volumes finis |
| `chap10.m` | 10. Éléments finis en une dimension |
| `chap11.m` | 11. Éléments finis en deux dimensions |
| `chap12.m` | 12. Comparer les trois méthodes ; du spatial au temporel |
| `chap13.m` | 13. Trois projets de bureau d'études |
| `chap14.m` | 14. Vérifier, valider, aller plus loin |

## Bibliothèque `lib/`

| Fonction | Rôle | Appelée par |
|---|---|---|
| `gauss.m` | élimination de Gauss, pivot partiel au choix, nombre d'opérations | chap02 |
| `thomas.m` | algorithme de Thomas (matrices tridiagonales) | chap02 |
| `lap2d.m` | laplacien 2D à 5 points, matrice creuse | chap02, 03, 07, 11, 12 |
| `iter.m` | Jacobi, Gauss-Seidel, SOR | chap03 |
| `cg_simple.m` | gradient conjugué | chap03 |
| `pcg_ic.m` | gradient conjugué préconditionné (Cholesky incomplet) | chap03 |
| `newton_sys.m` | Newton multivarié, jacobien creux, amortissement | chap13 |
| `fdweights.m` | poids de différences finies (conditions de Taylor) | chap07 |
| `cd1d.m` | volumes finis 1D, convection-diffusion (centré, amont, hybride) | chap09 |
| `gauss_leg.m` | points et poids de Gauss-Legendre (Golub-Welsch) | `fem1d_bar` |
| `fem1d_bar.m` | éléments finis 1D de degré 1 ou 2, erreurs L2 et H1 | chap10 |
| `mesh_tri.m` | maillage triangulaire structuré d'un rectangle | chap11 à 14 |
| `fem2d_p1.m` | éléments finis P1 en 2D pour -div(k grad u) = f | chap11 à 14 |
| `err2d_p1.m` | erreurs L2 et H1 d'une solution P1 | chap11 |
| `elas_cantilever.m` | console en contraintes planes, triangles CST ou quadrangles Q4 | chap11 |
| `sauver.m` | enregistre une figure en PDF vectoriel dans `figures/` | chap01 à 13 |

Huit de ces fonctions sont imprimées dans le livre : `gauss`, `thomas`, `cg_simple`, `newton_sys`, `fdweights`, `cd1d`, `fem1d_bar` et `fem2d_p1`.

## Prérequis

MATLAB R2021a (version utilisée pour les résultats du livre). `exportgraphics`, qui enregistre les figures, demande au moins R2020a. Aucune toolbox n'est nécessaire.

## Licence

MIT (voir `LICENSE`). Programmes pédagogiques : ils ne remplacent pas un code validé
pour le dimensionnement. Le texte du livre n'est pas couvert par cette licence.
