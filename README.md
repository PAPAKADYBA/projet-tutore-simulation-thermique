## Modèle mathématique

Le problème étudié repose sur l'équation de la chaleur stationnaire :

$$
-\nabla \cdot \left(\lambda(\mathbf{x})\nabla u(\mathbf{x})\right)=f(\mathbf{x})
$$

**Signification des termes :**

- $u(\mathbf{x})$ : température au point $\mathbf{x}$.
- $\lambda(\mathbf{x})$ : conductivité thermique du milieu.
- $\nabla u(\mathbf{x})$ : gradient de température.
- $f(\mathbf{x})$ : source volumique de chaleur.
- $\nabla \cdot$ : opérateur divergence.

**Interprétation physique :**

Cette équation traduit l'équilibre thermique stationnaire dans l'habitation. Elle exprime l'équilibre entre les sources de chaleur et les flux thermiques résultant de la conduction.

**Description des milieux :**

Le domaine étudié comporte deux milieux :

1. **L'air ambiant :** milieu dans lequel la chaleur se propage par conduction.
2. **Les radiateurs en aluminium :** zones caractérisées par une conductivité thermique différente.

La conductivité thermique $\lambda(\mathbf{x})$ dépend donc de la nature du matériau considéré.

L'objectif est de déterminer numériquement le champ de température $u(\mathbf{x})$ dans toute l'habitation, à partir de l'équation précédente et des conditions aux limites imposées.
