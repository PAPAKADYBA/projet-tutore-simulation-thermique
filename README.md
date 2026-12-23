\# Simulation numérique du chauffage d'une habitation par la méthode des éléments finis P1



\## Présentation du projet



Ce projet tutoré, réalisé dans le cadre de la Licence 3 Mathématiques et Modélisation à l'Université Amadou Mahtar Mbow (UAM), porte sur la modélisation mathématique et la simulation numérique du chauffage stationnaire d'une habitation en deux dimensions.



L'objectif est d'étudier la répartition de la température dans un logement équipé de radiateurs, en utilisant la méthode des éléments finis de Lagrange P1.



Le maillage triangulaire est construit avec \*\*FreeFem++\*\*, tandis que l'assemblage du système linéaire et sa résolution numérique sont implémentés en \*\*Python\*\*, notamment avec NumPy et SciPy.



\## Objectifs



\- Modéliser mathématiquement le transfert thermique dans une habitation.

\- Formuler le problème sous forme forte et variationnelle.

\- Construire un maillage triangulaire du domaine avec FreeFem++.

\- Discrétiser l'équation de la chaleur par éléments finis P1.

\- Assembler la matrice de rigidité et le second membre.

\- Imposer les conditions aux limites de Dirichlet et de Neumann.

\- Résoudre le système linéaire obtenu.

\- Visualiser et analyser le champ de température.

\- Étudier l'influence de la puissance des radiateurs.



\## Modèle mathématique



Le problème étudié repose sur l'équation de la chaleur stationnaire :



\\\[

\-\\operatorname{div}(\\lambda(\\mathbf{x})\\nabla u(\\mathbf{x}))=f(\\mathbf{x})

\\]



où :



\- \\(u\\) représente la température ;

\- \\(\\lambda\\) désigne la conductivité thermique ;

\- \\(f\\) représente la source de chaleur.



Le domaine comporte deux milieux :

\- L'air ambiant.

\- Les radiateurs en aluminium.



Deux configurations de conditions aux limites sont étudiées, avec des conditions de Neumann homogènes ou non homogènes et des conditions de Dirichlet sur les frontières concernées.



\## Méthodes numériques



La résolution repose sur les étapes suivantes :



1\. Construction de la géométrie de l'habitation.

2\. Génération du maillage triangulaire.

3\. Définition des fonctions de base P1.

4\. Calcul des matrices de rigidité locales.

5\. Assemblage de la matrice globale.

6\. Imposition des conditions aux limites.

7\. Résolution du système linéaire creux.

8\. Post-traitement et visualisation des résultats.



\## Technologies et outils utilisés



| Outil | Utilisation |

|---|---|

| Python | Implémentation du solveur numérique |

| NumPy | Calcul matriciel |

| SciPy | Assemblage et résolution des systèmes creux |

| Matplotlib | Visualisation des résultats |

| FreeFem++ | Construction des maillages et vérification numérique |

| LaTeX | Rédaction du rapport scientifique |

| Git / GitHub | Gestion et partage du code source |



\## Organisation du dépôt



\- `chauffage.py` : solveur Python des étapes 2 à 4.

\- `chauffage\_etape5.py` : implémentation numérique de l'étape 5.

\- `chauffage.edp` : construction du maillage initial.

\- `etape5\_maillage.edp` : génération du maillage de l'étape 5.

\- `etape6\_option3.edp` : résolution de vérification avec FreeFem++.

\- `habitation.mesh` : maillage de l'habitation.

\- `habitation\_etape5.mesh` : maillage utilisé à l'étape 5.

\- `monprojet.tex` : source LaTeX du rapport.

\- `monprojet.pdf` : rapport final.

\- Les fichiers `.csv`, `.json` et `.txt` : données et résultats numériques.

\- Les fichiers `.png` : figures et visualisations.



\## Exécution du projet



\### Prérequis



\- Python 3

\- FreeFem++

\- NumPy

\- SciPy

\- Matplotlib



Installation des bibliothèques Python :



```bash

pip install numpy scipy matplotlib

```



\### Étapes 2 à 4



Depuis le dossier contenant les fichiers du projet :



```bash

python chauffage.py

```



Ce programme lit `habitation.mesh`, effectue les calculs numériques et produit les tableaux de résultats ainsi que les figures.



\### Étape 5



```bash

python chauffage\_etape5.py

```



Ce programme utilise `habitation\_etape5.mesh` et étudie le cas avec condition de Neumann non homogène sur la frontière concernée.



\### Étape 6



```bash

FreeFem++ etape6\_option3.edp

```



Cette étape permet une vérification numérique avec FreeFem++.



\## Résultats et visualisations



Les résultats du projet comprennent notamment :



\- Le maillage triangulaire de l'habitation.

\- La distribution spatiale de la température.

\- Les courbes de température.

\- L'influence de la puissance des radiateurs.

\- Les comparaisons entre différentes configurations de conditions aux limites.



Les simulations mettent notamment en évidence une température élevée au voisinage des radiateurs et une diminution à proximité des fenêtres froides, conformément au modèle physique retenu.



\## Rapport scientifique



Le rapport complet présente la modélisation physique, la formulation variationnelle, la discrétisation P1, l'implémentation informatique et l'analyse des résultats numériques.



\*\*Document :\*\* `monprojet.pdf`



\## Auteur



\*\*Papa Kady BA\*\*



Licence 3 Mathématiques et Modélisation  

Université Amadou Mahtar Mbow (UAM)  

UFR Sciences et Technologies Avancées



\*\*Encadreur :\*\* M. Cheikh Diop



\---



\*Projet académique – Mathématiques appliquées, modélisation et simulation numérique.\*

