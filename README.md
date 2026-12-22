MODE D'EMPLOI
Prérequis : FreeFem++, Python 3 avec numpy, scipy, matplotlib.
Lancer les commandes depuis le dossier des codes.

1. Étapes 2 à 4 : python3 chauffage.py
   (lit habitation.mesh ; produit les tableaux CSV/JSON et les figures)
2. Étape 5 : python3 chauffage_etape5.py
   (lit habitation_etape5.mesh ; F1 en Neumann g=5, F2 en Dirichlet)
3. Étape 6 : FreeFem++ etape6_option3.edp
   (lit habitation_etape5.mesh et habitation_etape5.mesh.gmsh)

chauffage.edp et etape5_maillage.edp régénèrent les maillages : après
régénération, les résultats peuvent changer légèrement.
