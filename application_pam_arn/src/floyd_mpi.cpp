#include <mpi.h>
#include <iostream>
#include <cstring>
#include <algorithm>
#include "floyd_mpi.hpp"
#include "ForGraph.hpp"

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

static void detente_interieure(int b, const int *A, const int *B, int *C, int infini)
{
    for (int i = 0; i < b; ++i)
    {
        const int* row_A = &A[i * b];  // Pointeur vers la ligne i de A
        int* row_C = &C[i * b];         // Pointeur vers la ligne i de C
        
        for (int k = 0; k < b; ++k)
        {
            int a_ik = row_A[k]; // d(i,k) dans le bloc A
            if (a_ik >= infini)
                continue;

            const int* row_B = &B[k * b];  // Pointeur vers la ligne k de B
            
            for (int j = 0; j < b; ++j)
            {

                int b_kj = row_B[j]; // d(k,j) dans le bloc B

                if (b_kj >= infini)
                    continue;

                int dist = a_ik + b_kj;
                // on garde la plus petite distance pour i->j
                if (dist < row_C[j])
                {
                    row_C[j] = dist;
                }
            }
        }
    }
}

/**
 * @brief Initialise la grille 2D de processus et cree les communicateurs
 *
 * @param q Nombre de blocs par dimension
 * @param ma_ligne Position de ligne du processus dans la grille
 * @param ma_colonne Position de colonne du processus dans la grille
 * @param comm_ligne Communicateur pour la ligne
 * @param comm_colonne Communicateur pour la colonne
 */
static void initialiser_grille_processus(int q, int &ma_ligne, int &ma_colonne,
                                         MPI_Comm &comm_ligne, MPI_Comm &comm_colonne)
{
    int rang_global;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang_global);

    // Calcule de position dans la grille de processus
    /* Exemple avec q=3 :
       rang 0 : (0,0)   rang 1 : (0,1)   rang 2 : (0,2)
       rang 3 : (1,0)   rang 4 : (1,1)   rang 5 : (1,2)
       rang 6 : (2,0)   rang 7  (2,1)   rang 8 : (2,2)
    */
    ma_ligne = rang_global / q;
    ma_colonne = rang_global % q;

    // creation  des communicateurs pour lignes et colonnes
    MPI_Comm_split(MPI_COMM_WORLD, ma_ligne, ma_colonne, &comm_ligne);
    MPI_Comm_split(MPI_COMM_WORLD, ma_colonne, ma_ligne, &comm_colonne);
}


/**
 * @brief Distribue les blocs de la matrice a tous les processus
 *
 * @param n Taille de la matrice globale
 * @param b Taille d'un bloc
 * @param q Nombre de blocs par dimension
 * @param D_temp Matrice complète à distribuer (sur rang 0)
 * @param bloc_local Bloc local à remplir
 */
static void distribuer_blocs(int n, int b, int q, const int *D_temp, int *bloc_local)
{
    int rang_global;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang_global);

    // Tampon temporaire pour stocker un bloc b x b avant de l'envoyer ou de le copier
    int *tampon_io = new int[b * b];

    //  le rang 0 envoie les blocs à tous les processus
    if (rang_global == 0)
    {
        // decouper et envoyer  chaque bloc au processus correspondant
        for (int i = 0; i < q; ++i) // i ligne de blocs
        {
            for (int j = 0; j < q; ++j) // j col de bloc
            {
                // extraire le bloc [i,j] dans tampon_io
                for (int bi = 0; bi < b; ++bi) // bi = ligne a l'intérieur du bloc (0..b-1)
                {
                    for (int bj = 0; bj < b; ++bj) // bi = col a l'intérieur du bloc (0..b-1)
                    {

                        //    tampon_io[index_local] = D_temp[index_global];
                        tampon_io[bi * b + bj] = D_temp[(i * b + bi) * n + (j * b + bj)];
                    }
                }

                // je garde mon bloc 0,0
                if (i == 0 && j == 0)
                {
                    // on copie dans le bloc local

                    std::memcpy(bloc_local, tampon_io, b * b * sizeof(int));
                }
                else
                {

                    // quel processus va recevoir le bloc (i,j)
                    int dest = i * q + j;

                    // envoi ddu bloc i,j à dest
                    MPI_Send(tampon_io, b * b, MPI_INT, dest, 0, MPI_COMM_WORLD);
                }
            }
        }
    }
    else
    {

        // Tous les processus autres que 0 reçoivent leur bloc b×b
        // envoyé par le rang 0 et le stockent dans bloc_local.
        MPI_Recv(bloc_local, b * b, MPI_INT, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
    }

    delete[] tampon_io;
}

/**
 * @brief Collecte tous les blocs locaux vers le rang 0 pour reconstruire la matrice finale
 *
 * @param n Taille de la matrice globale
 * @param b Taille d'un bloc
 * @param q Nombre de blocs par dimension
 * @param bloc_local Bloc local du processus
 * @return Matrice complète (sur rang 0), nullptr sur les autres rangs
 */

static int *collecter_resultat(int n, int b, int q, const int *bloc_local)
{
    int rang_global;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang_global);

    int *resultat = nullptr;

    // Seul le rang 0 alloue la matrice globale n×n qui contiendra le résultat
    if (rang_global == 0)
        resultat = new int[n * n];

    // Tampon temporaire pour recevoir / copier un bloc b×b
    int *tampon_io = new int[b * b];

    // Rang 0 : reçoit tous les blocs pour reconstruire la matrice complète
    if (rang_global == 0)
    {
        for (int i = 0; i < q; ++i) // i ligne
        {
            for (int j = 0; j < q; ++j) // j col
            {
                if (i == 0 && j == 0)
                {

                    // Le bloc (0,0) est déjà local (bloc_local sur le rang 0)
                    // on le recopie dans le tampon
                    std::memcpy(tampon_io, bloc_local, b * b * sizeof(int));
                }
                else
                { 
                    // on reçoit les autre bloc

                    // envoyé par le processus de rang (i*q + j), avec tag 1
                    MPI_Recv(tampon_io, b * b, MPI_INT, i * q + j, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                }
                for (int bi = 0; bi < b; ++bi) //bi ligne local 
                {
                    for (int bj = 0; bj < b; ++bj) // bj col local 
                    {

                          //  - ligne globale   = i*b + bi
                        //  - colonne globale = j*b + bj
                        resultat[(i * b + bi) * n + (j * b + bj)] = tampon_io[bi * b + bj];
                    }
                }
            }
        }
    }
    else
    { 
        // tous les rangs (sauf 0) envoie leurs bloc
        MPI_Send(bloc_local, b * b, MPI_INT, 0, 1, MPI_COMM_WORLD);
    }

    delete[] tampon_io;
    return resultat;
}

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

int *calculer_floyd_mpi(int n, const int *matrice_adjacence_racine, int b, int infini)
{
    // Initialisation 
    int rang_global, p;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang_global);
    MPI_Comm_size(MPI_COMM_WORLD, &p);

    // Broadcast de n  b a tous les processus
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&b, 1, MPI_INT, 0, MPI_COMM_WORLD);

    int q = n / b; // nb de bloc par dimension (pour avoir une grille de q*q de blocs)

    // contrainte non réspecté : message d'erreur et return nullptr
    if (p != q * q)
    {
        if (rang_global == 0)
            std::cerr << "Erreur: Il faut " << q * q << " processus." << std::endl;
        return nullptr;
    }

    // Initialisation de la grille 2D et des communicateurs
    int ma_ligne, ma_colonne;
    MPI_Comm comm_ligne, comm_colonne;
    initialiser_grille_processus(q, ma_ligne, ma_colonne, comm_ligne, comm_colonne);

    // Allocation des tampons locaux
    /*
    1- pour bloc local (D[ligne , colonne])
    2- pour envoi/recevoir
     */
    int *bloc_local = new int[b * b];

    // Initialisation et distribution des blocs
    if (rang_global == 0)
    {
    int *D_temp = InitDk(n, const_cast<int*>(matrice_adjacence_racine));        distribuer_blocs(n, b, q, D_temp, bloc_local);
        delete[] D_temp;
    }
    else
    {
        distribuer_blocs(n, b, q, nullptr, bloc_local);
    }

    int *bloc_diag = new int[b * b];  // Pour le bloc diagonal D[k,k]
    int *bloc_row_k = new int[b * b]; // Pour D[i,k]
    int *bloc_col_k = new int[b * b]; // Pour D[k,j]

    for (int k = 0; k < q; ++k)
    {
        int owner_diag = k * q + k;
        
        // 1 mettre a jour le bloc DIAGONAL D[k,k]
        if (ma_ligne == k && ma_colonne == k)
        {
            // je suis le bloc diagonal : je me mets à jour moi même
            detente_interieure(b, bloc_local, bloc_local, bloc_local, INF);
        }

        // Broadcast du bloc diagonal à tout le monde
        if (ma_ligne == k && ma_colonne == k)
        {
            // broadcast directement depuis bloc_local
            MPI_Bcast(bloc_local, b * b, MPI_INT, owner_diag, MPI_COMM_WORLD);
            std::memcpy(bloc_diag, bloc_local, b * b * sizeof(int));
        }
        else
        {
            MPI_Bcast(bloc_diag, b * b, MPI_INT, owner_diag, MPI_COMM_WORLD);
        }

        
        //   mettre a jour ligne k et colonne k
        
        if (ma_ligne == k && ma_colonne != k)
        {
            // je suis sur la ligne k : mise à jour avec le bloc diagonal
            detente_interieure(b, bloc_diag, bloc_local, bloc_local, INF);
        }

        if (ma_colonne == k && ma_ligne != k)
        {
            // Je suis sur la colonne k : mise à jour avec le bloc diagonal
            detente_interieure(b, bloc_local, bloc_diag, bloc_local, INF);
        }

        //  mettre à jour tous les autres blocs

        // Broadcast dans la ligne pour obtenir D[i,k]
        if (ma_colonne == k)
        {
            MPI_Bcast(bloc_local, b * b, MPI_INT, k, comm_ligne);
            std::memcpy(bloc_row_k, bloc_local, b * b * sizeof(int));
        }
        else
        {
            MPI_Bcast(bloc_row_k, b * b, MPI_INT, k, comm_ligne);
        }

        // broadcast dans la colonne pour obtenir D[k,j]
        if (ma_ligne == k)
        {
            MPI_Bcast(bloc_local, b * b, MPI_INT, k, comm_colonne);
            std::memcpy(bloc_col_k, bloc_local, b * b * sizeof(int));
        }
        else
        {
            MPI_Bcast(bloc_col_k, b * b, MPI_INT, k, comm_colonne);
        }

        // mise a jour de D[i,j] (pour i != k ET j != k)
        if (ma_ligne != k && ma_colonne != k)
        {
            detente_interieure(b, bloc_row_k, bloc_col_k, bloc_local, INF);
        }
    }

    // collecte des resultats vers le rang 0
    int *resultat = collecter_resultat(n, b, q, bloc_local);

    // liberer 
    MPI_Comm_free(&comm_ligne);
    MPI_Comm_free(&comm_colonne);
    delete[] bloc_local;
    delete[] bloc_diag;
    delete[] bloc_row_k;
    delete[] bloc_col_k;

    return resultat;
}