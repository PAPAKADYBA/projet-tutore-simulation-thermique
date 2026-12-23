## Modèle mathématique

Le problème étudié repose sur l'équation de la chaleur stationnaire :

$$
-\operatorname{div}\left(\lambda(\mathbf{x})\nabla u(\mathbf{x})\right)=f(\mathbf{x})
$$

où :

- $u(\mathbf{x})$ désigne la température au point $\mathbf{x}$ ;
- $\lambda(\mathbf{x})$ représente la conductivité thermique du milieu ;
- $\nabla u(\mathbf{x})$ désigne le gradient de température ;
- $f(\mathbf{x})$ représente la source volumique de chaleur ;
- $\operatorname{div}$ désigne l'opérateur divergence.

**Interprétation physique :**

Cette équation traduit l'équilibre thermique stationnaire dans l'habitation. Elle exprime que la chaleur produite à l'intérieur du domaine est équilibrée par les flux thermiques résultant de la conduction.

Le domaine étudié comporte deux milieux :

1. **L'air ambiant :** milieu dans lequel la chaleur se propage par conduction.
2. **Les radiateurs en aluminium :** zones caractérisées par une conductivité thermique différente et intervenant dans le modèle de chauffage.

La conductivité thermique $\lambda(\mathbf{x})$ dépend donc de la nature du matériau considéré.

L'objectif est de déterminer numériquement le champ de température $u(\mathbf{x})$ dans toute l'habitation à partir de l'équation précédente et des conditions aux limites imposées.
