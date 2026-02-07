#ifndef FLOYD_MPI_HPP
#define FLOYD_MPI_HPP


#include <iostream>


/**
 * @brief Calcule la matrice des plus courts chemins avec Floyd-Warshall parallèle (MPI).
 *
 * La matrice n×n est découpée en blocs b×b, répartis sur une grille 2D de processus
 * de taille q×q avec q = n / b. Chaque processus met à jour son bloc en utilisant
 * l’algorithme de Floyd, en échangeant au besoin les blocs de la ligne et de la
 * colonne du pivot.
 *
 * Contraintes :
 * - n doit être divisible par b
 * - le nombre de processus doit vérifier p = (n/b)²
 *
 * @param n Taille globale de la matrice (nombre de sommets).
 * @param matrice_adjacence_racine Matrice d'adjacence initiale (entièrement sur le rang 0).
 * @param b Taille d'un bloc (découpage en blocs b×b).
 * @param infini Valeur utilisée pour représenter l’infini (par ex. 1000).
 *
 * @return Sur le rang 0 : pointeur vers la matrice n×n des plus courtes distances.
 *         Sur les autres rangs : nullptr.
 */

int* calculer_floyd_mpi(int n, const int* matrice_adjacence_racine, int b, int INFINI);


/**
 * @brief met à jour un bloc C (b×b) en testant les chemins via un bloc intermédiaire.
 *
 * Pour tous i, j, k dans le bloc, on applique la détente de Floyd :
 * C[i,j] = min(C[i,j], A[i,k] + B[k,j]),
 * en ignorant les valeurs >= infini.
 *
 * Les blocs A, B et C sont stockés en 1D (index i*b + j) et ont b*b éléments.
 *
 * @param b      Taille du bloc (nombre de lignes/colonnes).
 * @param A      Bloc A (d(i,k)).
 * @param B      Bloc B (d(k,j)).
 * @param C      Bloc C à mettre à jour (d(i,j)).
 * @param infini Valeur représentant l'absence de chemin
 */

void detente_interieure(int b, const int *A, const int *B, int *C, int infini);

/**
 * @brief Initialise la grille 2D de processus et cree les communicateurs
 *
 * @param q Nombre de blocs par dimension
 * @param ma_ligne Position de ligne du processus dans la grille
 * @param ma_colonne Position de colonne du processus dans la grille
 * @param comm_ligne Communicateur pour la ligne
 * @param comm_colonne Communicateur pour la colonne
 */
void initialiser_grille_processus(int q, int &ma_ligne, int &ma_colonne,
                                         MPI_Comm &comm_ligne, MPI_Comm &comm_colonne);

/**
 * @brief Distribue les blocs de la matrice a tous les processus
 *
 * @param n Taille de la matrice globale
 * @param b Taille d'un bloc
 * @param q Nombre de blocs par dimension
 * @param D_temp Matrice complète à distribuer (sur rang 0)
 * @param bloc_local Bloc local à remplir
 */
void distribuer_blocs(int n, int b, int q, const int *D_temp, int *bloc_local);

/**
 * @brief Collecte tous les blocs locaux vers le rang 0 pour reconstruire la matrice finale
 *
 * @param n Taille de la matrice globale
 * @param b Taille d'un bloc
 * @param q Nombre de blocs par dimension
 * @param bloc_local Bloc local du processus
 * @return Matrice complète (sur rang 0), nullptr sur les autres rangs
 */

int *collecter_resultat(int n, int b, int q, const int *bloc_local); 
#endif 