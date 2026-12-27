"""Vértices de un .mesh de medit en la malla de una corrida.

Las corridas ordenan los vértices y las celdas por cercanía en el espacio (clave
renumber=1), y sus campos siguen ese orden, no el del archivo. Los triángulos con
etiqueta solo están en el archivo: para usarlos con los campos hay que llevar sus
índices a los de la corrida, y eso se hace por la posición de los vértices.
"""

import sys

import numpy as np
from scipy.spatial import cKDTree

TOLERANCE = 1e-6  # distancia admitida, relativa al tamaño de la malla


def run_vertices(V, X):
    """Índice en la corrida (posiciones X, en m) de cada vértice V del archivo.

    La unidad de V es indiferente: se escala al tamaño de X.
    """
    if len(V) != len(X):
        sys.exit(f"El archivo de malla tiene {len(V)} vértices y la corrida {len(X)}: "
                 "no es la malla de la corrida.")
    size = np.ptp(X, axis=0).max()
    distance, index = cKDTree(X).query(V * (size / np.ptp(V, axis=0).max()))
    if distance.max() > TOLERANCE * size or len(np.unique(index)) != len(X):
        sys.exit("El archivo de malla no es el de la corrida: sus vértices no coinciden.")
    return index
