# Simulation d'un cycle Rankine OTEC à l'ammoniac : Python vs DWSIM

## 1. Présentation du projet

Ce projet porte sur la modélisation et la simulation d'un cycle Rankine à l'ammoniac (NH₃), appliqué à un système OTEC (*Ocean Thermal Energy Conversion*), utilisant une source d'eau chaude en surface et une source d'eau froide en profondeur.

Le modèle de référence est un flowsheet réalisé sous DWSIM. L'objectif est de reproduire les principaux calculs du procédé avec Python, puis de comparer les résultats obtenus afin d'évaluer la cohérence du modèle développé.

Le projet s'appuie sur le document de référence :

**Rankine Cycle utilizing Ammonia with Surface and Deep-Water Heat Exchange**

## 2. Objectifs du travail

Les objectifs principaux sont :

- Comprendre le fonctionnement du cycle Rankine utilisant l'ammoniac.
- Reproduire le cycle thermodynamique sous Python à partir du flowsheet DWSIM.
- Programmer les calculs des propriétés thermodynamiques avec l'équation d'état de Peng–Robinson.
- Modéliser la turbine, la pompe et les échangeurs thermiques.
- Calculer les débits des circuits d'eau à partir des bilans énergétiques.
- Comparer les résultats de Python avec ceux de DWSIM.
- Identifier les écarts et les points nécessitant des améliorations.

## 3. Description du procédé

Le système étudié comprend trois courants de fluide répartis en deux circuits d'échange thermique et une boucle fermée d'ammoniac.

### 3.1. Boucle de travail : ammoniac

L'ammoniac est le fluide de travail du cycle. Il circule dans une boucle fermée comprenant quatre opérations principales :

1. **Turbine X-1 :** la vapeur d'ammoniac se détend et produit un travail mécanique.
2. **Échangeur HX-3 (condenseur) :** l'ammoniac cède sa chaleur à l'eau profonde et se condense.
3. **Pompe PUMP-1 :** l'ammoniac liquide est comprimé afin d'augmenter sa pression.
4. **Échangeur HX-2 (évaporateur) :** l'ammoniac reçoit la chaleur de l'eau de surface et se vaporise.

### 3.2. Circuit d'eau de surface

L'eau de surface est représentée par de l'eau pure (H₂O). Elle entre à 25 °C et se refroidit à 23,43416 °C en fournissant la chaleur nécessaire à la vaporisation de l'ammoniac dans HX-2.

### 3.3. Circuit d'eau profonde

Conformément au flowsheet DWSIM de référence, le courant d'eau profonde est représenté dans le modèle par un mélange contenant :

- 50 % molaire de NH₃ ;
- 50 % molaire de H₂O.

Il entre à 5 °C et sort à 7,04328 °C après avoir reçu la chaleur rejetée par l'ammoniac dans HX-3.

Cette composition est conservée dans le modèle Python pour reproduire les hypothèses du flowsheet de référence.

## 4. Outils et bibliothèques utilisés

| Outil / bibliothèque | Rôle dans le projet |
|---|---|
| Python | Langage de programmation du simulateur |
| NumPy | Calculs numériques et manipulation des tableaux |
| SciPy | Outils de calcul scientifique et méthodes numériques |
| Pandas | Organisation des résultats et création des tableaux comparatifs |
| Matplotlib | Non utilisé dans le script fourni |
| DWSIM | Simulation de référence et extraction des résultats |
| Git / GitHub | Gestion et partage du code (si utilisés dans le dépôt) |

### Modèle thermodynamique

Le programme utilise l'équation d'état de Peng–Robinson (PR), implémentée dans le module `pr_eos.py`.

Ce module fournit notamment les fonctions utilisées pour :

- Calculer la pression de saturation (`psat`).
- Déterminer les propriétés des fluides purs (`pure_state_PT`, `pure_sat_PQ`).
- Calculer les états thermodynamiques à partir de la pression et de la qualité ou de l'entropie (`pure_state_PX`).
- Calculer les propriétés des phases liquide et vapeur (`phase_props`).
- Déterminer l'état du mélange NH₃/H₂O (`mixture_state_mass`).
- Estimer la densité du NH₃ liquide (`liquid_density_nh3`).

**Paramètres thermodynamiques utilisés :**

| Paramètre | Valeur |
|---|---:|
| Modèle thermodynamique | Peng–Robinson |
| Paramètre d'interaction binaire NH₃/H₂O | -0,2533 |
| Rendement isentropique turbine | 75 % |
| Rendement pompe | 75 % |
| Composition molaire eau profonde | 50 % NH₃ / 50 % H₂O |
| Débit massique d'ammoniac | 1 kg/s |

Les rendements et le paramètre d'interaction binaire sont repris du fichier DWSIM de référence.

## 5. Développement du modèle Python

Le programme `rankine_nh3_otec_v2.py` est organisé en plusieurs parties.

### 5.1. Définition des données d'entrée

Les températures de fonctionnement, les compositions des fluides, les rendements des équipements et les paramètres thermodynamiques sont définis à partir du flowsheet DWSIM.

### 5.2. Modélisation du cycle ammoniac

Le programme calcule les états thermodynamiques des courants :

| Courant | Description |
|---|---|
| Stream 1 | Vapeur d'ammoniac à l'entrée de la turbine |
| Stream 2 | Ammoniac après détente |
| Stream 3 | Ammoniac liquide après condensation |
| Stream 4 | Ammoniac liquide après pompage |
| Stream 1A | Ammoniac après vaporisation |

La pression de saturation est calculée aux températures d'évaporation et de condensation.

La turbine est modélisée en deux étapes : calcul de l'état isentropique, puis détermination de l'état réel à partir du rendement de 75 %.

La pompe est calculée à partir de la relation :

\[
W_{pompe}=\frac{v\Delta P}{\eta_{pompe}}
\]

où \(v\) représente le volume spécifique du liquide.

### 5.3. Modélisation des échangeurs thermiques

Deux échangeurs sont étudiés :

- **HX-2 :** transfert thermique de l'eau de surface vers l'ammoniac.
- **HX-3 :** transfert thermique de l'ammoniac vers le mélange NH₃/H₂O représentant l'eau profonde.

Les puissances thermiques sont calculées à partir des variations d'enthalpie.

Les débits massiques des circuits d'eau sont ensuite déterminés par les bilans énergétiques :

\[
Q=m\left(h_{entrée}-h_{sortie}\right)
\]

La convention de signe est adaptée selon que le fluide cède ou reçoit de la chaleur.

### 5.4. Bilans énergétiques du cycle

Le programme calcule :

\[
W_{net}=W_{turbine}-W_{pompe}
\]

Le rendement thermique du cycle est déterminé par :

\[
\eta_{th}=\frac{W_{net}}{Q_{évaporateur}}
\]

Le rendement de Carnot est également calculé pour les températures de fonctionnement du cycle.

### 5.5. Comparaison avec DWSIM

Les résultats de DWSIM sont intégrés dans le programme comme valeurs de référence.

Le script compare notamment :

- Les températures et les pressions des courants.
- Les enthalpies et les entropies.
- Les fractions vapeur.
- Les puissances de la turbine et de la pompe.
- Les puissances thermiques des échangeurs.
- Les débits massiques des circuits d'eau.

L'écart relatif est calculé avec :

\[
Ecart(\%)=\frac{Valeur_{Python}-Valeur_{DWSIM}}
{|Valeur_{DWSIM}|}\times100
\]

Les résultats sont organisés dans des tableaux Pandas et exportés au format CSV.

## 6. Résultats et comparaison Python / DWSIM

Les résultats de la version 2 montrent une bonne concordance pour plusieurs paramètres du cycle.

### 6.1. Comparaison des principaux résultats

| Grandeur | Python v2 | DWSIM | Écart relatif |
|---|---:|---:|---:|
| Pression Stream 1 (atm) | 8,45444 | 8,43441 | 0,23747 % |
| Pression Stream 2 (atm) | 6,05652 | 6,05127 | 0,08683 % |
| Fraction vapeur Stream 2 | 0,98453 | 0,98468 | 0,01567 % |
| Puissance turbine (kW) | 32,35213 | 32,21004 | 0,44113 % |
| Puissance pompe (kW) | 0,51996 | 0,51675 | 0,61998 % |
| Duty HX-2 (kW) | 1275,44336 | 1275,52596 | 0,00648 % |
| Duty HX-3 (kW) | 1243,61120 | 1243,83278 | 0,01781 % |
| Débit eau de surface (kg/s) | 180,75937 | 180,77146 | 0,00669 % |
| Débit eau profonde NH₃/H₂O (kg/s) | 31,31152 | 35,35638 | 11,44025 % |

### 6.2. Performances énergétiques obtenues

| Grandeur | Résultat Python v2 |
|---|---:|
| Puissance turbine | 32,352 kW |
| Puissance pompe | 0,520 kW |
| Puissance nette | 31,832 kW |
| Chaleur reçue dans HX-2 | 1275,443 kW |
| Chaleur rejetée dans HX-3 | 1243,611 kW |
| Rendement thermique | 2,496 % |
| Rendement de Carnot | 3,411 % |

Les résultats montrent que les puissances thermiques des deux échangeurs et les principales propriétés du circuit ammoniac présentent des écarts relativement faibles par rapport à DWSIM.

En revanche, le débit du mélange NH₃/H₂O présente un écart plus important. Ce résultat nécessite une investigation complémentaire.

## 7. Analyse des écarts et points à améliorer

### 7.1. Amélioration du calcul d'équilibre du mélange NH₃/H₂O

Le principal écart concerne le circuit d'eau profonde.

Le modèle Python calcule une fraction vapeur de 0,16922 à l'entrée, contre 0,17236 sous DWSIM.

À la sortie, les valeurs sont plus proches : 0,18994 sous Python contre 0,19005 sous DWSIM.

Cette différence sur l'état d'équilibre à l'entrée influence la variation d'enthalpie du mélange et, par conséquent, le débit massique calculé.

**Améliorations envisagées :**

- Examiner le calcul du flash liquide-vapeur du mélange.
- Comparer les compositions des phases liquide et vapeur.
- Vérifier les fractions molaires et les fractions massiques.
- Examiner les enthalpies calculées pour chaque phase.
- Vérifier la cohérence des bilans de matière du mélange.

### 7.2. Amélioration du calcul de la pompe

Le programme utilise une méthode basée sur le volume spécifique du liquide et la différence de pression.

Une variante utilisant directement l'état isentropique calculé par Peng–Robinson est également disponible pour comparaison.

L'écart entre ces deux méthodes montre qu'il faut approfondir la détermination de la densité liquide et la méthode de calcul employée par DWSIM.

**Améliorations envisagées :**

- Vérifier la méthode de calcul de la densité liquide utilisée par DWSIM.
- Comparer les densités calculées par les deux approches.
- Examiner l'influence de la densité sur le travail de la pompe.
- Documenter précisément les hypothèses de calcul.

### 7.3. Vérification des bilans énergétiques

Les échangeurs HX-2 et HX-3 présentent de bonnes concordances entre les puissances calculées côté chaud et côté froid.

Il reste néanmoins important de vérifier systématiquement les bilans de matière et d'énergie pour chaque courant et chaque équipement.

### 7.4. Vérification des références thermodynamiques

Les enthalpies et les entropies dépendent notamment des conventions de référence utilisées par les modèles thermodynamiques.

Il est donc nécessaire de vérifier que les états de référence et les propriétés des phases sont cohérents entre Python et DWSIM.

### 7.5. Amélioration de l'organisation du code

Le développement peut également être amélioré en séparant les différentes parties du programme dans des modules indépendants :

- Module thermodynamique.
- Module de définition des courants.
- Module turbine.
- Module pompe.
- Module échangeurs.
- Module bilans énergétiques.
- Module validation et comparaison.

Cette organisation facilitera la maintenance, les tests et les futures évolutions du simulateur.

## 8. Fichiers générés

À l'exécution du programme, un dossier `resultats_v2/` est créé automatiquement.

Il contient les fichiers CSV suivants :

| Fichier | Contenu |
|---|---|
| comparaison.csv | Comparaison des propriétés des courants entre Python et DWSIM |
| rendements.csv | Rendements des équipements et du cycle |
| echangeurs.csv | Données thermiques des échangeurs |
| bilans_echangeurs.csv | Vérification des bilans thermiques |
| diagnostic.csv | Tests diagnostiques sur le mélange et les échangeurs |
| sensibilite.csv | Étude de sensibilité des débits aux variations de température |

Ces fichiers permettent d'exploiter les résultats séparément et de faciliter leur analyse.

## 9. Conclusion

La version 2 du simulateur permet de reproduire sous Python les principales opérations d'un cycle Rankine OTEC à l'ammoniac, en s'appuyant sur les paramètres du flowsheet DWSIM.

Les résultats obtenus présentent une bonne concordance pour le circuit ammoniac, les puissances thermiques des échangeurs et le débit d'eau de surface.

Les principales difficultés concernent encore le calcul de l'équilibre liquide-vapeur du mélange NH₃/H₂O et la détermination de la densité utilisée pour le calcul du travail de la pompe.

Les prochaines étapes consisteront à améliorer ces calculs, à approfondir la validation thermodynamique et à renforcer l'organisation du code afin d'obtenir un simulateur fiable et bien documenté.

---

