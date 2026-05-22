import anndata as ad
from sklearn.metrics import pairwise_distances

def main():
    tam = ad.read("./tam.h5ad")
    coulton = ad.read_h5ad("./mac-atlas.h5ad", backed="r")

    coulton, tam = _coulton_kathi_preprocessing(coulton, tam)

    distances = pairwise_distances(coulton.X.toarray(), tam.X.toarray(),
                                   metric="euclidean", n_jobs=32)

    distances = ad.AnnData(distances)
    distances.obs = coulton.obs
    distances.var = tam.obs

    distances.write("distances.h5ad")
