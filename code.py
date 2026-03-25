import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

# Remplacez par votre chemin absolu
chemin_fichier = r'C:\Users\nolhan\Drive\OneDrive\Documents\Ecole\E4 Machine learning\dataset_lymphocytes_annotes.h5ad'

print("Chargement des données...")
adata = sc.read_h5ad(chemin_fichier)

# ==========================================
# 1. ANALYSE DES DONNÉES MANQUANTES
# ==========================================
print("\n--- 1. DONNÉES MANQUANTES ---")
# On vérifie s'il y a des "trous" (NaN) dans nos étiquettes et informations
valeurs_nulles = adata.obs.isnull().sum()
print("Valeurs nulles dans les métadonnées (cellules) :")
print(valeurs_nulles[valeurs_nulles > 0]) # N'affiche que les colonnes ayant des trous

if valeurs_nulles.sum() == 0:
    print("-> Parfait ! Aucune donnée manquante dans les métadonnées.")

# Particularité single-cell : la "Sparsité" (matrice creuse)
# Une cellule n'exprime pas tous ses gènes en même temps (beaucoup de zéros)
sparsite = 1.0 - (adata.X.nnz / (adata.shape[0] * adata.shape[1]))
print(f"-> Sparsité de la matrice génétique : {sparsite * 100:.2f}% de zéros.")


# ==========================================
# 2. ANALYSE DES DÉSÉQUILIBRES (Imbalance)
# ==========================================
print("\n--- 2. DÉSÉQUILIBRE DES CLASSES ---")
# Compter le nombre de cellules par type
comptage_classes = adata.obs['cell_type'].value_counts()
print(comptage_classes)

# Créer un beau graphique en barres
plt.figure(figsize=(10, 6))
sns.barplot(x=comptage_classes.index, y=comptage_classes.values, palette='viridis')
plt.title("Répartition des types cellulaires (Déséquilibre des classes)")
plt.ylabel("Nombre de cellules")
plt.xticks(rotation=45, ha='right') # Incline les étiquettes pour qu'elles soient lisibles
plt.tight_layout()
# plt.savefig('desequilibre_classes.png') # Décommentez pour sauvegarder l'image
plt.show()


# ==========================================
# 3. ANALYSE DES CORRÉLATIONS
# ==========================================
print("\n--- 3. CORRÉLATIONS DES GÈNES ---")
# ATTENTION : Faire une matrice de corrélation sur 32 000 gènes ferait exploser la RAM de l'ordinateur.
# En bio-informatique, on sélectionne les gènes clés pour notre problématique (La Vigueur !)

genes_cibles = [
    'CD8A',  # Marqueur général T Cytotoxique
    'GZMB',  # Arme de destruction (Vigueur)
    'PRF1',  # Autre arme de destruction (Perforine)
    'IFNG',  # Signal d'alerte (Cytokine)
    'CCR7',  # Marqueur de cellule naïve / au repos
    'IL7R'   # Marqueur de survie (mémoire)
]

# On vérifie quels gènes sont bien présents dans notre matrice
genes_presents = [gene for gene in genes_cibles if gene in adata.var_names]

# On extrait l'expression de ces gènes dans un tableau Pandas classique
df_genes = sc.get.obs_df(adata, keys=genes_presents)

# On calcule la corrélation de Pearson
matrice_correlation = df_genes.corr()

# On affiche la carte de chaleur (Heatmap)
plt.figure(figsize=(8, 6))
sns.heatmap(matrice_correlation, annot=True, cmap='coolwarm', center=0, vmin=-1, vmax=1)
plt.title("Matrice de Corrélation : Gènes de Vigueur vs Repos")
plt.tight_layout()
# plt.savefig('correlation_genes.png') # Décommentez pour sauvegarder
plt.show()
