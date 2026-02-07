#ifndef FLOYD_MPI_HPP
#define FLOYD_MPI_HPP

/**
 * @brief Calcule la matrice des plus courts chemins avec Floyd-Warshall parallèle (MPI).
 *
 * La matrice n×n est découpée en blocs b×b, répartis sur une grille 2D de processus
 * de taille q×q avec q = n / b. Chaque processus met à jour son bloc en utilisant
 * l'algorithme de Floyd, en échangeant au besoin les blocs de la ligne et de la
 * colonne du pivot.
 *
 * Contraintes :
 * - n doit être divisible par b
 * - le nombre de processus doit vérifier p = (n/b)²
 *
 * @param n Taille globale de la matrice (nombre de sommets).
 * @param matrice_adjacence_racine Matrice d'adjacence initiale (entièrement sur le rang 0).
 * @param b Taille d'un bloc (découpage en blocs b×b).
 * @param infini Valeur utilisée pour représenter l'infini (par ex. 1000).
 *
 * @return Sur le rang 0 : pointeur vers la matrice n×n des plus courtes distances.
 *         Sur les autres rangs : nullptr.
 */
int* calculer_floyd_mpi(int n, const int* matrice_adjacence_racine, int b, int infini);

#endif
