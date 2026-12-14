# Rapport : compilation de Cassiopee en simple précision (r4)

*Rapport de clôture du travail r4, novembre 2026. Branche `claude/zen-brown-uv22o1-r4`.*

> Ce rapport résume le travail et ses résultats, pour pouvoir le reprendre plus tard. Le détail technique est dans [`SinglePrecision.md`](SinglePrecision.md) (conception, frontières avec les bibliothèques externes, correctifs notables) et dans [`SinglePrecision_r4_failures.md`](SinglePrecision_r4_failures.md) (analyse test par test des échecs r4 au 19/11). La suite envisagée est dans [`MixedPrecision_design.md`](MixedPrecision_design.md).

## 1. Résumé

- **Objectif** : pouvoir compiler tout Cassiopee avec `E_Float = float` (option `_r4` d'`ELSAPROD`), première étape d'un Fast en précision réduite.
- **Résultat** :
  - les 19 modules compilent et s'installent en r4 et en r8 avec gcc 13 (vérifié les 26 et 27/11/2026) ;
  - en r8, la branche donne exactement les mêmes résultats que `dev` sur tous les tests qui passent sur `dev` (1435 sur 1446 au 27/11) ; les 11 autres échouent pour des raisons d'environnement, dans les deux cas ;
  - en r4, 1232 à 1233 tests sur 1440 passent contre les références r8, avec les tolérances r4 (1e-5), sur deux runs le 26/11 ; au 27/11, 1237 sur 1446, puis 1240 (85,8 %) attendus après le correctif de tolérance AMR, nombre confirmé les 03/12 et 07/12 après de nouvelles synchronisations avec `dev`, puis 205 le 14/12 (§ 5.2) ;
  - sur juno avec la pile Intel (07/12), tous les tests passent en r8 ; en r4, 211 échecs, dont 188 communs avec gcc (§ 5.3) ;
  - 201 des 208 échecs sont ceux déjà analysés au 19/11 : 94 sont reproduits par le r8 sur des données arrondies en float (donc dus à la précision des données et non à un bug), les autres sont des dérives numériques faibles, des égalités dans les données de test ou des effets d'environnement. Les 7 nouveaux sont 6 tests AMR ajoutés depuis par `dev`, et `joinPT_t4`, qui a révélé un bug latent de `dev` (§ 5 et § 6).
- **Effets de bord utiles** : une vingtaine de bugs présents aussi en double précision, trouvés grâce au r4, ont été corrigés et proposés à onera/Cassiopee (§ 8).
- **Conclusion** : un r4 *global* est faisable, mais il ne répond pas au besoin réel de Fast (précision mixte, fp16, précision variable par zone) et impose un second produit à maintenir. Le travail est donc mis de côté au profit d'une **précision par tableau dans un seul build** (stratégie C, [`MixedPrecision_design.md`](MixedPrecision_design.md)). Une grande partie de ce qui a été fait ici y est réutilisable (§ 10).

## 2. Mécanisme

- Suffixe `_r4` dans `ELSAPROD`, cumulable avec `_i8` et `_DBG` (comme pour les entiers 64 bits).
- `Dist.ESINGLEREAL()` ajoute `-DE_SINGLEREAL` en C/C++, passe `REAL_E="REAL*4"` au préprocesseur Fortran et retire `-r8`.
- `DefTypes.h` définit, selon la précision : `E_NPY_FLOAT`, `E_EPSILON`, `E_REALTOL(x)` (plancher de tolérance à la résolution du float), `E_FloatAsInt` et `E_MAXFLOATINT` (2^24 en r4).
- En Python, `KCore.getRealSize()` interroge le binaire. `Internal.E_NpyFloat` sert de dtype, et `KCore.realTol` plafonne les tolérances géométriques par défaut.
- Nuga calcule toujours en double (`nuga_real_t`), avec des conversions à son interface.
- Les bibliothèques externes (OpenCASCADE, CPlot, tetgen, mmg, netgen, usurp, HDF5, MPI) sont interfacées dans leur propre type.

Installation : `export ELSAPROD=<prod>_r4`, puis `./install`. Les binaires vont dans `Dist/bin/<prod>_r4`, séparés du build r8.

## 3. Organisation de la branche

La branche est construite sur `dev` (`9b1e420`, synchronisé avec onera/Cassiopee le 26/11/2026). On y fusionne d'abord les PR de correctifs r8 encore ouvertes, puis le travail r4 en quinze commits. Ces commits sont thématiques là où les fichiers sont séparables, et regroupés par module ailleurs. Chaque message liste les sujets traités.

| Commit | Contenu |
|---|---|
| fusions | PR ouvertes de `diarrar/Cassiopee` : #3 (scalaires `numpy.float32`), #6 (FSDM `PointRange`), #7 (racine CGNS), #8 à #11 (lecteurs v3d et plot3d), #12 et #13 (zfp) |
| `r4: single precision build switch (infrastructure)` | `Dist.py`, `DefTypes.h`, `DefFunction.h`, KCore Python (`getRealSize`, `realTol`, `castFloatArray`), tolérances de `KCore.test` |
| `r4: Nuga computes in double…` | 127 fichiers de Nuga et l'API Dyn de KCore |
| `r4: KCore interfaces…` | accesseurs numpy et pyTree, géométrie (rayon-triangle, Delaunay, `onedmap`, `spline`), tolérances de fusion relatives |
| `r4: Converter…` | Python (`E_NpyFloat`), entrées/sorties CGNS, tecplot, tau, FSDM, arc, moteur d'expressions, `globalIndex`, MPI |
| `r4: Geom…`, `r4: Transform…`, `r4: Generator…`, `r4: Post…`, `r4: Connector…`, `r4: Dist2Walls…`, `r4: XCore and Intersector…`, `r4: OpenCASCADE and CPlot…`, `r4: other modules…` | adaptations module par module |
| `r4: tests independent of the compiled real precision` | 71 fichiers de test |
| `docs: …` | `SinglePrecision.md`, `SinglePrecision_r4_failures.md` |
| fusion de `dev` `d427d86` (27/11) | dont la refonte de `Connector/AMR.py` (#867) : les retouches r4 y sont réappliquées |
| 5 correctifs repris de `codex/fp32-plot3d-mpi` (27/11) | `mapSplit` (dernier point de coupure ancré à la fin de la distribution), rayon du cercle circonscrit en double, points d'intersection X-Ray en double (deux surfaces proches et loin de l'origine ne sont plus fusionnées), tolérances distinctes sommet/rayon dans `blankCellsTri`, centroïde des triangles Nuga en double ; chacun avec son test |
| `Connector/AMR: geometric identification tolerance through realTol` | tolérance de 1e-9 des identifications géométriques d'`AMR.py` passée par `realTol` |

Rien n'est perdu par rapport à la branche d'origine (`claude/optimistic-maxwell-xwotl2`, conservée telle quelle) : l'arbre final est identique à celui d'une fusion de cette branche dans la base, une fois retiré ce qui est déjà dans `dev` ou dans les PR.

## 4. Méthode de validation

1. **r8 identique** : `dev` compilé en r8 génère les références (`Data_<prod>`), puis la branche compilée en r8 est comparée à ces références. C'est la garantie que le travail r4 ne change rien pour les utilisateurs actuels.
2. **r4 contre références r8** : les références r8 sont copiées dans `Data_<prod>_r4`, puis on lance la branche en r4. Les références sont converties en float32 à la lecture. Tolérances r4 de `KCore.test` : 1e-5 en absolu et en relatif.
3. **Banc « r8 arrondi »** (utilisé pendant le développement) : le test tourne avec le build r8, mais tous les tableaux réels en entrée et en sortie de chaque fonction compilée sont arrondis au float. Si ce banc échoue aussi, l'écart vient de la précision des données ; s'il passe, l'écart r4 est suspect et doit être examiné.

## 5. Résultats

### 5.1 Historique

| Run | Banc | r4 | r8 |
|---|---|---|---|
| premier run, juno (gcc) | branche d'origine | 851 échecs (dont ~550 dus au banc de comparaison) | — |
| 16/11, juno | après Nuga en double (`4a86414`) | 399 échecs | — |
| 17/11, juno | après tolérances par défaut, garde-fous (`5fe788a`) | 306 échecs, 1 TIMEOUT | — |
| 17/11, Ubuntu | `21d83ba` | 1161 OK, 267 échecs | 1417 OK, 11 échecs (environnement), identique au r8 de `dev` |
| 19/11, Ubuntu | `65bb11a` | 1227 OK, 201 échecs | 1417 OK, 11 échecs, identique |

### 5.2 Validation de la branche propre (26/11/2026, conteneur Ubuntu 24.04, gcc 13, numpy 2.5, Python 3.13)

Conteneur Ubuntu 24.04 (4 cœurs), gcc 13, numpy 2.5, Python 3.13, OpenMPI, HDF5 parallèle, OpenCASCADE 7.6, OSMesa. Les 19 modules sont compilés dans les trois configurations ci-dessous. La base de tests comporte 1440 tests.

| Configuration | OK | Échecs | Durée | Remarques |
|---|---|---|---|---|
| `dev` r8 (`9b1e420`), génère les références | 1428 | 11 + 1 TIMEOUT | 12,5 min | 11 échecs d'environnement : `tkPlotXY_m1` (tkinter absent) et 10 tests OCC qui lisent un `cube.cgns` produit par un autre test. TIMEOUT de `adaptMeshPT_m1` (MPI) : blocage ponctuel, le test passe seul en 1 s. |
| branche r8 (`827e2f6`) | 1429 | 11 | 8,5 min | les mêmes 11 échecs d'environnement ; **aucune différence avec `dev`** sur les 1429 autres tests (`adaptMeshPT_m1` comparé à part, avec ses références générées par `dev`) |
| branche r4 (`827e2f6`), contre les références r8 | 1232 | 208 | 8,5 min | 85,6 % de réussite, voir § 6 |

Par rapport au 19/11 (1227 OK, 201 échecs, sur 1428 tests), la base a gagné 12 tests et le nombre d'échecs déjà connus n'a pas changé.

**Second run, même jour, après fusion de `dev` `922ccdf`** (synchronisé avec onera/Cassiopee, dont le correctif de la racine CGNS #876 et des corrections de portabilité macOS ; branche `fa93ce3`). Références régénérées par `dev` :

| Configuration | OK | Échecs | Remarques |
|---|---|---|---|
| `dev` r8 (`922ccdf`) | 1429 | 11 | les 11 échecs d'environnement ; pas de TIMEOUT cette fois |
| branche r8 (`fa93ce3`) | 1429 | 11 | **mêmes échecs que `dev`, aucune différence** |
| branche r4 (`fa93ce3`) | 1233 | 207 | les mêmes échecs qu'au premier run, sauf `joinPT_t4`, qui passe cette fois : c'est attendu pour un échec dû à de la mémoire non initialisée (voir § 6) |

**Troisième run, 27/11, après fusion de `dev` `d427d86`** (dont #882 et la refonte AMR #867) et reprise des 5 correctifs de `codex/fp32-plot3d-mpi` (branche `b0d798c`). Références régénérées par `dev` ; la base compte 1446 tests.

| Configuration | OK | Échecs | Remarques |
|---|---|---|---|
| `dev` r8 (`d427d86`) | 1432 | 11 + 1 TIMEOUT | les 11 échecs d'environnement ; de nouveau le blocage ponctuel d'`adaptMeshPT_m1` |
| branche r8 (`b0d798c`) | 1435 | 11 | **mêmes échecs que `dev`, aucune différence** |
| branche r4 (`b0d798c`) | 1237 | 209 | les 207 du deuxième run, plus les 2 tests AMR ajoutés par `dev` (`prepareAMRDataPT_t3`, `_m3`) |

Les nouveaux tests des correctifs repris (`maskXRayThin_t1`, `blankCellsTriTolerance_t1`, et les assertions ajoutées à `getCircumCircleMap_t1` et `mapSplitPT_t1`) passent en r4 et en r8 ; ils échouaient tous en r4 avant reprise. Les tests X-Ray déjà en échec (`maskXRay_t1`, `maskXRayPT_t1`, `blankCells_t2`, rayon tangent au cercle) gardent le même écart.

En analysant `prepareAMRDataPT_m3`, il est apparu qu'en r4, l'identification géométrique des faces de paroi IBM (tolérance absolue de 1e-9 dans `AMR.py`) en perdait 7 sur 96. Avec cette tolérance passée par `realTol` (commit suivant `b0d798c`, sans effet en r8), les 9 tests qui utilisent `Connector.AMR` ont été relancés en r4 et en r8 : en r8, aucun changement ; en r4, `prepAMRFull_m1`, `_t1` et `_t2` passent (ils étaient classés « reproduit » à tort), et `prepareAMRDataPT_m3` ne diffère plus que par la distance à la paroi (L0 = 1,7e-5). Le nombre d'échecs r4 attendu est donc de 206.

**Quatrième run, 03/12, après fusion de `dev` `8515b8c`** (358 fichiers modifiés depuis `d427d86`, dont les correctifs zfp #892 et #893, plot3d #884 et la mise à jour de la syntaxe `newPyTree` ; branche `38d9655`). Références régénérées par `dev` :

| Configuration | OK | Échecs | Remarques |
|---|---|---|---|
| `dev` r8 (`8515b8c`) | 1432 | 11 + 1 TIMEOUT | les 11 échecs d'environnement ; de nouveau le blocage ponctuel d'`adaptMeshPT_m1` |
| branche r8 (`38d9655`) | 1435 | 11 | **mêmes échecs que `dev`, aucune différence** |
| branche r4 (`38d9655`) | 1240 | 206 | exactement les échecs attendus : ceux du troisième run, moins les 3 tests `prepAMRFull_*` corrigés ; aucun nouvel échec apporté par `dev` |

**Sixième run, 14/12, après fusion de `dev` `f6781e7`** (412 fichiers, dont la réorganisation de `Generator/AMR.py` et de `Connector/AMR.py` et le nouveau module `Apps/Adapt` ; branche `74e1087`) : `dev` r8 1436 OK et 11 + 1 TIMEOUT (`adaptMeshPT_m1`, blocage ponctuel) ; branche r8 1439 OK et 11 échecs, **les mêmes que `dev`** ; branche r4 1245 OK et **205 échecs** (1450 tests). Par rapport au cinquième run, `prepareAMRDataPT_t1` et `prepareAMRDataPT_m1` passent désormais en r4 (refonte AMR de `dev`, #906), et `joinPT_t4` échoue de nouveau : c'est le bug de `joinAll` (§ 6), intermittent (une exécution sur trois réduit une zone à un seul point), corrigé par diarrar/Cassiopee#18.

**Cinquième run, 07/12, après fusion de `dev` `4cac089`** (47 fichiers ; branche `118e045`) : `dev` r8 1435 OK et 11 + 1 TIMEOUT (`adaptMeshPT_m1`, blocage ponctuel) ; branche r8 1438 OK et 11 échecs, **les mêmes que `dev`** ; branche r4 1243 OK et **206 échecs, exactement les mêmes qu'au quatrième run** (la base compte 1449 tests).

### 5.3 Validation sur juno (pile Intel, 07/12/2026)

Branche compilée avec la pile Intel de juno, comparée aux références r8 de `dev` d'onera/Cassiopee.

- **r8** : tous les tests passent.
- **r4** : 211 échecs. 188 sont communs avec le r4 gcc local ; les 18 échecs locaux absents sur juno sont les 16 d'environnement du conteneur (rendus OSMesa, tkinter, tests OCC) plus `prepareAMRDataPT_m3` et `enforceCurvaturePT_t1`, qui passent avec Intel.

Les 23 échecs propres à juno, d'après leurs lignes `DIFF` :

| Groupe | Tests | Lecture |
|---|---|---|
| bug de `dev` | `joinPT_t4` | la zone `join.11` passe de 469 points à 1 : le bug de `joinAll` (§ 6), qui dépend du contenu de la mémoire ; corrigé par diarrar/Cassiopee#18 |
| dérive juste au-dessus de 1e-5 | `merge_t1` (L0 1,0008e-5), `computeGrad2_t1` (1,8e-5), `collarMesh_t1`, `collarMeshPT_t1` (1,5e-5 à 6e-5), `computeCurl_t1`, `computeNormCurlPT_t1`, `computeNormCurlPT_t2` (4,3e-5) | même famille que les dérives du § 6 : l'arithmétique en float place l'écart d'un côté ou de l'autre de la tolérance selon le compilateur |
| décision qui bascule | `enforceCurvature2_t1`, `enforceCurvature2PT_t1` (165 points au lieu de 164 ; pendant d'`enforceCurvaturePT_t1`, qui échoue en gcc et passe avec Intel), `prepareAMRDataPT_t2` (80124 points au lieu de 80138), `setInterpDataIBMPT_t1`, `setInterpTransfersPT_t4` (donneurs), `MirabelleRefine_t1` (raccords), `booleanUnionPT_t1` (connectivité) | même profil que les tests de la même famille déjà classés |
| à examiner | `coarsenPT_t1`, `refinePT_t1` (connectivité différente, coordonnées à 1,2 près), `streamSurf_t1`, `streamSurfPT_t1` (jusqu'à 3,8 en z), `getCellPlanarity_t1`, `getCellPlanarityPT_t1` (0,17 sur la distance de planéité), `stitchedHat_t1`, `stitchedHatPT_t1` (0,06 en y) | écarts trop grands pour une dérive ; à passer au script de comparaison géométrique (§ 5.4) sur juno |

Hypothèse pour les écarts entre gcc et Intel : Intel compile en `-fp-model=precise`, mais avec `-xHost` il peut contracter multiplications et additions en FMA (un seul arrondi), ce que le gcc du conteneur ne fait pas faute de cibler un processeur qui l'offre. En float, cela suffit à faire passer un test limite d'un côté ou de l'autre de la tolérance. Non vérifié sur juno.

### 5.4 Comparaison géométrique des échecs

Le script [`SinglePrecision_compare.py`](SinglePrecision_compare.py) relance chaque test en échec et compare géométriquement chaque appel `testT` / `testA` à sa référence : nœuds appariés au plus proche voisin (tolérance 1e-5 de la diagonale), éléments et faces NGON comparés comme ensembles de nœuds appariés, champs comparés après renumérotation. Il classe ainsi chaque échec, et donne une liste à discuter avec les développeurs sans relire tous les `DIFF` :

```
cd $CASSIOPEE/Cassiopee     # environnement r4 chargé, références dans Data_<prod>_r4
python3 ../docs/developers/SinglePrecision_compare.py ValidData_<prod>_r4/session-<date>.log -o r4compare.md
```

Il lit la liste des échecs dans le journal de session de `validCassiopee` (ou dans un fichier `Module/test.py`, ou sur la ligne de commande) et écrit un rapport Markdown, un CSV et les résultats bruts (JSON). Il ne juge que les coordonnées, la connectivité et les champs : un écart dans les conditions limites ou les raccords n'apparaît que dans les `DIFF` de `validCassiopee` (verdict `SAME_MESH`).

Résultat sur les 206 échecs r4 du conteneur (gcc, 07/12) :

| Verdict | Tests | Sens |
|---|---|---|
| `SAME_MESH` | 19 | coordonnées, connectivité et champs identiques à la tolérance près : l'écart est ailleurs (BC, raccords, données IBM) |
| `SAME_MESH_RENUMBERED` | 20 | même maillage, autrement numéroté (tous dans Intersector) |
| `SAME_MESH_FIELD_DRIFT` | 37 | même maillage, un champ diffère de moins de 1e-2 en relatif (gradients, divergences, cartes de qualité, Initiator) |
| `SAME_MESH_FIELDS_DIFFER` | 26 | même maillage, un champ diffère de plus de 1e-2 : cellN, indicateurs, distances, ratios (décisions sur les champs) |
| `DIFFERENT_CONNECTIVITY` | 13 | mêmes nœuds, éléments différents : Delaunay, booléens, `adaptCells`, `extractPlane` |
| `DIFFERENT_NODES` | 17 | même nombre de nœuds, positions différentes : X-Ray, boîte orientée d'un cube, TTM, `enforcePoint`, `projectOrtho`, lignes de courant |
| `DIFFERENT_SIZE` | 52 | taille différente : AMR, booléens NGON, mailleurs (T3mesher, mmgs, gapfixer), Modeler, OCC, `extractPlane` |
| `NOT_JUDGED` | 11 | comparaisons d'objets ou de fichiers (`testO`, `testF`) |
| `NO_COMPARISON` | 11 | environnement du conteneur (tkinter, tests OCC qui ne trouvent pas `cube.cgns`) |

Soit 76 tests où le maillage est le même (avec, au plus, une dérive des champs), et 108 où le résultat change par une décision qui bascule. Le détail test par test est produit par le script.

### 5.5 Validation à faire

Passer le script sur juno, d'abord sur les 8 échecs « à examiner » du § 5.3, puis sur l'ensemble des échecs, pour avoir le même classement avec la pile Intel.

## 6. Écarts r4 restants

Les 208 échecs r4 du 26/11 se répartissent ainsi :

| Statut | Nombre | Détail |
|---|---|---|
| reproduit | 94 | dont 9 cartes de qualité de Generator, renommées depuis dans `dev` (`getCellSkewnessMap`, `getGridSkewnessMap`, `getVolumeRatioMap`) |
| vérifié | 63 | identiques au 19/11 |
| dérive | 28 | identiques au 19/11 |
| environnement | 16 | identiques au 19/11 |
| nouveau : AMR | 6 | `generateAMRMeshStep*`, tests ajoutés par la refonte AMR de `dev` (#865). Quelques cellules diffèrent sur la surface décalée (2844 éléments au lieu de 2848, 3997 points au lieu de 3996) : même profil que les autres tests AMR, sensibles par construction. `generateAMRMeshStepPT_t2` fait aussi planter `KCore.test.checkObject_` (`IndexError` quand deux listes n'ont pas la même longueur, au lieu d'un écart signalé). |
| nouveau : bug latent r8 | 1 | `joinPT_t4` : voir ci-dessous |

**`joinPT_t4`, un bug de `dev` révélé par le r4.** Dans la branche multi-éléments de `K_TRANSFORM::joinAll`, `npts += nptsk` est dans la boucle sur les connectivités de la zone. Les points d'une zone à plusieurs types d'éléments sont donc comptés plusieurs fois : pour ce cas, 378 points alloués pour 189 recopiés, et la moitié du tableau passe non initialisée dans `V_cleanConnectivity`.
- En r8, ces points sont éliminés comme orphelins, mais ils sont lus : valgrind signale 124 lectures de valeurs non initialisées sur `dev`.
- En r4, la tolérance de fusion relative à la plus grande coordonnée devient énorme quand une valeur aberrante s'y trouve, et tous les points fusionnent en un seul. C'est un échec intermittent, selon le contenu de la mémoire.

Un correctif est prêt, mais pas encore proposé : compter les points une fois par zone gardée, et ne recopier que les zones gardées. Avec lui, `joinPT_t4` passe en r4 et en r8, et les lectures non initialisées issues de `joinAll` disparaissent.

Pour mémoire, la classification du 19/11 (201 échecs, [`SinglePrecision_r4_failures.md`](SinglePrecision_r4_failures.md)) était :

| Statut | Nombre | Signification |
|---|---|---|
| vérifié | 63 | cause établie test par test : égalité dans les données, problème dégénéré, comparaison octet à octet… |
| reproduit | 94 | le banc r8 arrondi échoue aussi : l'écart vient de la précision des données |
| dérive | 28 | écart faible (L0 < 1e-2) dû à l'arithmétique interne en float |
| environnement | 16 | propre au conteneur : rendus OSMesa, tkinter, dépendances entre tests |

Les familles d'écarts « par construction » sont celles où le résultat dépend de manière combinatoire des données : mailleurs Delaunay et booléens de Nuga, AMR, `adaptMesh`, masques et recherche de donneurs. Pour ces tests, le critère en r4 est l'absence de plantage et un résultat plausible ; des références r4 propres seraient nécessaires pour une non-régression.

## 7. Limites connues du mode r4

- **Coordonnées en float** : la résolution est de 1,2e-7 autour de 1, 2e-6 autour de 30 et 2e-3 autour de 30 000. Un maillage de couche limite résolue à la paroi (première maille d'environ 1e-6 de la longueur de référence) n'est pas représentable sur une géométrie réelle. C'est la principale limite physique d'un r4 global.
- **Indices stockés dans des champs réels** : exacts seulement jusqu'à 2^24 (16,7 millions de points par zone). `getInterpolatedPoints`, `getEXPoints`, `identifyMatching*` et `getIndexField` lèvent une erreur au-delà. En `_r4_i8`, `createGlobalIndex` refuse plus de 2^31 points.
- **Tolérances C++ en dur** : environ 500 lignes entre 1e-10 et 1e-15. Elles ne sont traitées qu'au cas par cas (`E_REALTOL`, `realMergeTol`), quand la validation les désigne.
- **Algorithmes sensibles aux entrées** (Delaunay, booléens, AMR, agglomération) : résultats différents du r8 par construction ; netgen et tetgen y sont eux-mêmes sensibles.
- **Pas de références r4** : la non-régression du mode r4 repose sur les références r8 et des tolérances relâchées.

## 8. Bugs présents aussi en double précision, trouvés grâce au r4

| Bug | Devenir |
|---|---|
| isoSurfMC : 3/4 de la sortie non initialisés ; netgen : `api` passé comme `center` ; masque X-Ray : `indir` non initialisé ; netgen/tetgen : connectivité fausse en api 3 | fusionnés dans onera/Cassiopee (#873) |
| Écriture FSDM en i8 : tampons int32 écrits en INT64 (segfault) | corrigé en amont (#874) |
| `Geom/pyproject.toml` : fichier `UIUCAirfoils.cgns` non installé | corrigé en amont (`cf31cad`) |
| Lecteurs CGNS : racine renvoyée incomplète | #7 → onera #876 |
| v3d et plot3d : fichiers de l'autre précision illisibles ; plot3d : ordre des octets, placement des champs, format du fichier de fonctions, entiers 8 octets | #8 à #11 → onera #881 à #884 |
| Scalaires `numpy.float32` refusés ou mal aiguillés | #3 |
| FSDM : conditions limites NGON en `PointRange` | #6 |
| zfp : tableaux 2D Fortran mal disposés ; entrées float32 ou non contiguës | #12, #13 |
| `joinAll` (Transform) : points des zones multi-éléments comptés une fois par connectivité, moitié du tableau de sortie non initialisée | correctif prêt (§ 6), PR à ouvrir |
| `FldArray<int>::releaseMemory` lit un membre non initialisé sur les `FldArrayI` multi-éléments de `getFromArray3` (valgrind) | à examiner |
| `KCore.test.checkObject_` plante sur des listes de longueurs différentes | à corriger dans l'outillage de test |
| `Converter.Mpi4py.bcastZone` : avec des variables aux centres puis aux nœuds, les rangs non racines plantent (conteneur aux nœuds jamais créé) ; trouvé dans `codex/fp32-plot3d-mpi`, reproduit sur `dev` | PR à ouvrir (correctif court) |
| `mapSplit` : la somme des longueurs normalisées peut dépasser 1 d'un arrondi, et `getDistantIndex` échoue | repris dans cette branche (fréquent en r4, possible en r8) |
| Restent à traiter : lecteur VTK legacy (ASCII, POLYDATA binaire, `FIELD`), compresseurs sz/fpc/cellN, `Gmsh.py` en i8, `spline`, `Internal.isValue` ; à discuter : garde-fous de dtype dans KCore, graine du masque X-Ray, `extractPlane` sur une surface | voir `point_extraction_r8.md` (branche `claude/zen-brown-uv22o1`) |

## 9. Bilan et leçons

- **Coût d'un r4 global**, en ordre de grandeur :
  - 436 fichiers modifiés, dont 127 pour faire calculer Nuga en double ;
  - environ 1100 créations numpy sans dtype dans les modules, traitées seulement là où un test les a révélées ;
  - environ 500 tolérances en dur ;
  - un second jeu de références à créer et à maintenir.
- **Ce qui a bien marché** :
  - le contrôle systématique « r8 identique » à chaque étape ;
  - le banc « r8 arrondi », qui sépare les écarts dus à la précision des données des vrais bugs ;
  - la comparaison géométrique des maillages, qui ignore la renumérotation ;
  - valgrind sur les échecs intermittents.
- **Ce que le r4 a appris sur le code** : beaucoup de seuils absolus (1e-10, 1e-12) supposent des coordonnées autour de 1 et le double. Les rendre relatifs à la taille du maillage améliore la robustesse en r8 aussi.
- **Limite de l'approche** : une précision unique, fixée à la compilation, ne permet ni la précision mixte, ni le fp16, ni une précision variable dans l'espace. C'est pourtant la trajectoire visée pour Fast.

## 10. Recommandation et réutilisation

La suite retenue est la **précision par tableau dans un seul build** ([`MixedPrecision_design.md`](MixedPrecision_design.md)). Ce qui est réutilisable de ce travail :

| Élément | Réutilisation |
|---|---|
| Calculs internes en double (générateurs, `rotate`, `onedmap`, tanh, Musker, rayon-triangle, Eikonal, Delaunay…) | directe : rend les algorithmes robustes à des entrées float32, sans rien changer en r8 |
| Tolérances relatives (`realMergeTol`, seuils à la résolution des coordonnées) | directe |
| Lecteurs indépendants de la précision du build | déjà en PR |
| Garde-fous de dtype | sous forme d'accesseurs typés, sans conversion sur place |
| Infrastructure `_r4` | à garder éventuellement comme détecteur en CI |
| Nuga en `nuga_real_t` | inutile si `E_Float` reste `double` |

## 11. Reprendre le travail

```
export ELSAPROD=<prod>_r4      # ou MACHINE=<prod>_r4 avec Envs/sh_Cassiopee_local
./install
```
- **Références** : copier `*/test/Data_<prod>` en `*/test/Data_<prod>_r4`. Les références r8 sont converties en float32 à la lecture.
- **Lancer la base** : `validCassiopee -r`. Pour les tests MPI hors `mpirun` sur un nœud alloué, utiliser `OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,vader`.
- **Vérifier** que la branche compilée en r8 reste identique à `dev` avant toute modification.
