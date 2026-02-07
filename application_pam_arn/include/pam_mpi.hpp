#ifndef PAM_MPI_HPP
#define PAM_MPI_HPP

#include <vector>
using namespace std;

/**
 * @brief Structure pour stocker les résultats de PAM
 * 
 */
struct PamResult {
    std::vector<int> medoids;        // Indices des médoïdes
    std::vector<int> assignments;    // Assignation de chaque point
    double total_cout;               // Coût total
    int iterations;                  // Nombre d'itérations
};

/**
 * @brief Structure pour représenter un candidat au swap
 */
struct SwapCandidate {
    double cout;  
    int h;          // Nouveau médoïde
    int m_id;      // id du médoïde à remplacer
};


/**
 * @brief Calcule le clustering PAM en parallèle avec MPI
 * @param n Nombre de points
 * @param k Nombre de clusters
 * @param matrice_distance Matrice des distances (sur rang 0)
 * @param max_iter Nombre maximum d'itérations
 * @return Résultat du clustering (valide sur rang 0)
 */
PamResult calculer_pam_mpi(int n, int k, const int* matrice_distance, int max_iter);

/**
 * @brief Calcule le coût total du clustering actuel
 * @param n nb de points
 * @param D Matrice des distances (sur rang 0)
 * @param medoids Indices des médoïdes initiaux
 *
 */
int calculer_cout_total(int n, const vector<int> &D, const vector<int> &medoids);


/**
 * @brief Fonction qui trouve le meilleur swap local pour chaque processus
 * @param n Nombre de points
 * @param k Nombre de clusters
 * @param rang Rang du processus MPI
 * @param nb_procs Nombre total de processus MPI
 * @param D Matrice des distances
 * @param medoids Médoïdes actuels
 * @param cout_actuel Coût total actuel
 * @return Le meilleur candidat au swap local
 */

SwapCandidate trouver_meilleur_swap_local(int n, int k, int rang, int nb_procs,
    const vector<int> &D,    vector<int> &medoids, int cout_actuel);


/**
 * @brief Effectue une itération de la phase swap PAM en parallèle avec MPI
 * @param n Nombre de points
 * @param k Nombre de clusters
 * @param rang Rang du processus MPI
 * @param nb_procs Nombre total de processus MPI
 * @param D Matrice des distances
 * @param medoids Médoïdes actuels (modifiés si swap effectué)
 * @param total_cout Coût total actuel (modifié si swap effectué)
 * @return true si un swap a été effectué (amélioration), false sinon
 *  */

bool iteration_swap(
    int n, int k, int rang, int nb_procs,
    const vector<int> &D, vector<int> &medoids, int &total_cout);

#endif
