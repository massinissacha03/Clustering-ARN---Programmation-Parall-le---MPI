#include <mpi.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <limits>
#include <cstdlib>
#include <ctime>
#include "pam_mpi.hpp"
#include "ForGraph.hpp"

using namespace std;

/**
 * @brief Calcule le coût total du clustering actuel
 * @param n nb de points
 * @param D Matrice des distances (sur rang 0)
 * @param medoids Indices des médoïdes initiaux
 *
 */
int calculer_cout_total(int n, const vector<int> &D, const vector<int> &medoids)
{
    int total_cout = 0; // on initialise le cout total a 0
    for (int i = 0; i < n; ++i)
    {                       // on parcourt tous les points
        int min_dist = INF; // on initialise la distance minimale a l'infini
        for (int m : medoids)
        {                         // pour chaque médoïde
            int d = D[i * n + m]; // on récupère la distance entre le point i et le médoïde m
            if (d < min_dist)
                min_dist = d; // soit la distance minimale est d soit on garde min_dist
        }
        total_cout += min_dist;
    }
    return total_cout;
}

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

SwapCandidate trouver_meilleur_swap_local(
    int n, int k, int rang, int nb_procs,
    const vector<int> &D,
    vector<int> &medoids,
    int cout_actuel)
{
    SwapCandidate local_best;      // on déclare le meilleur swap local et on l'initialise
    local_best.cout = cout_actuel; // disons que le cout actuel est le meilleur cout local
    local_best.h = -1;
    local_best.m_id = -1;

    vector<bool> is_medoid(n, false); // on crée un tableau pour affecter à chaque point s'il est médoïde ou pas
    for (int m : medoids)
        is_medoid[m] = true; // on remplit ce tableau

    /*

    exemple : si on a 20points et 4 processus
    processus 0  teste les points 0,4,8,12,16
    processus 1  teste les points 1,5,9,13,17
    processus 2  teste les points 2,6,10,14,18
    processus 3  teste les points 3,7,11,15,19

    */
    for (int h = rang; h < n; h += nb_procs)
    { // chaque processuus va parcourir et tester les points
        if (is_medoid[h])
            continue;

        for (int m_id = 0; m_id < k; ++m_id)
        { // parcours des medoides
            int original_medoid = medoids[m_id];

            // tmp swap
            medoids[m_id] = h;
            int new_cout = calculer_cout_total(n, D, medoids);

            // après avoir calculé le cout on regarde si c'est le meilleur local
            if (new_cout < local_best.cout)
            {
                local_best.cout = new_cout;
                local_best.h = h;
                local_best.m_id = m_id;
            }

            // on remet le medoide original
            medoids[m_id] = original_medoid;
        }
    }

    return local_best;
}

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
    const vector<int> &D, vector<int> &medoids, int &total_cout)
{
    // Trouver le meilleur swap local pour ce processus
    SwapCandidate local = trouver_meilleur_swap_local(
        n, k, rang, nb_procs, D, medoids, total_cout);

    // structure pour envoyer le meilleur swap local a MPI_Allreduce
    struct
    {
        int cout;
        int rank;
    } local_info, global_info;

    local_info.cout = local.cout; // Coût du meilleur swap local de ce processus
    local_info.rank = rang;       // Rang de ce processus

    // Réduction pour trouver le meilleur swap global parmi tous les processus
    MPI_Allreduce(&local_info, &global_info, 1, MPI_2INT, MPI_MINLOC, MPI_COMM_WORLD);

    // si une amelioration a ete trouvée ( global <  actuel)
    if (global_info.cout < total_cout)
    {
        total_cout = global_info.cout; // mise a jour du cout total

        // Le processus qui a trouvé le meilleur swap local
        // va envoyer les informations du swap à tous les autres processus
        int swap_info[2] = {0, 0};
        if (rang == global_info.rank)
        {
            swap_info[0] = local.h;
            swap_info[1] = local.m_id;
        }

        // broadcast du swap_info à tous les processus
        MPI_Bcast(swap_info, 2, MPI_INT, global_info.rank, MPI_COMM_WORLD);

        // tous les processus appliquent le meme swap
        medoids[swap_info[1]] = swap_info[0];

        return true; // Amélioration trouvee
    }

    return false; // Pas d'amélioration, convergence atteinte
}
/**
 * @brief Fonction qui calcule les assignations finales des points aux clusters
 * @param n Nombre de points
 * @param k Nombre de clusters
 * @param D Matrice des distances
 * @param medoids Médoïdes finaux
 * @return Vecteur des assignations (index du cluster pour chaque point)
 */
vector<int> calculer_assignations(int n, int k, const vector<int> &D,
                                  const vector<int> &medoids)
{
    // Vecteur pour stocker les assignations
    vector<int> assignments(n);

    for (int i = 0; i < n; ++i)
    {
        int min_d = INF;       // dist minimale initialisée à l'infini
        int best_cluster = -1; // index du meilleur cluster

        for (int id = 0; id < k; ++id)
        {
            int d = D[i * n + medoids[id]];
            if (d < min_d)
            {
                min_d = d;
                best_cluster = id;
            }
        }

        assignments[i] = best_cluster;
    }

    return assignments;
}

/**
 * @brief Calcule le clustering PAM en parallèle avec MPI
 * @param n Nombre de points
 * @param k Nombre de clusters
 * @param matrice_distance Matrice des distances (sur rang 0)
 * @param max_iter Nombre maximum d'itérations
 * @return Résultat du clustering (valide sur rang 0)
 */
PamResult calculer_pam_mpi(int n, int k, const int *matrice_distance,
                           int max_iter)
{
    // Initialisation MPI
    int rang, nb_procs;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang);
    MPI_Comm_size(MPI_COMM_WORLD, &nb_procs);

    // on declare la matrice de distance D de taille n*n
    vector<int> D(n * n);
    if (rang == 0)
    {

        std::copy(matrice_distance, matrice_distance + n * n, D.begin());
    }

    // on fait un bcast de D vers tous les processus
    MPI_Bcast(D.data(), n * n, MPI_INT, 0, MPI_COMM_WORLD);

    // initialisation des medoides d"nne façon aleatoire
    vector<int> medoids(k);
    if (rang == 0)
    {

        srand(time(NULL));
        vector<bool> is_medoid(n, false);

        int count = 0;
        while (count < k)
        {
            int candidat = rand() % n;
            if (!is_medoid[candidat])
            {
                medoids[count] = candidat;
                is_medoid[candidat] = true;
                count++;
            }
        }
    }

    // bcast des medoids vers les procs

    MPI_Bcast(medoids.data(), k, MPI_INT, 0, MPI_COMM_WORLD);

    int total_cout = calculer_cout_total(n, D, medoids); // on calcule le cout total initial
    int iterations = 0;

    // phase du swap
    bool improved = true;
    while (improved && iterations < max_iter)
    {
        improved = iteration_swap(n, k, rang, nb_procs, D, medoids, total_cout);
        if (improved)
            iterations++;
    }

    // au rang 0 a la fin je prepare le resultat pour le retourner
    PamResult res;
    if (rang == 0)
    {
        res.medoids = medoids;
        res.total_cout = total_cout;
        res.iterations = iterations;
        res.assignments = calculer_assignations(n, k, D, medoids);
    }

    return res;
}