#include <mpi.h>
#include <iostream>
#include <vector>
#include <string>
#include <cstring>
#include <map>
#include <iomanip>
#include <cmath>

#include "ForGraph.hpp"
#include "Utils.hpp"
#include "floyd_mpi.hpp"
#include "pam_mpi.hpp"

using namespace std;

#define MAX_ITER_PAM 100


/**
 * @brief Programme principal : FLOYD + PAM MPI
 */

int main(int argc, char** argv) {
    // initialisation MPI
    MPI_Init(&argc, &argv);

    int rang, p;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang);
    MPI_Comm_size(MPI_COMM_WORLD, &p);

    int n = 0;               
    int* adj_matrice = NULL;  
    int* dist_matrice = NULL;
    int k = 0;       
    int b = 0;              

    map<string,int> node_map;

    
    int q = (int)sqrt(p);
    if (q * q != p) {
        if (rang == 0) {
            cerr << "Erreur: p=" << p << " doit être un carré parfait (1, 4, 9, 16, 25...)" << endl;
        }
        MPI_Finalize();
        return 1;
    }

    if (rang == 0) {
        if (argc < 2) {
            cerr << "Usage: " << argv[0] << " <fichier.dot> [k]" << endl;
            MPI_Abort(MPI_COMM_WORLD, 1); // fin tout 
        }

        char* filename = argv[1];
        k = 4;
        if (argc >= 3) k = std::stoi(argv[2]);

        cout << "=== Chargement du graphe : " << filename << " ===" << endl;

        adj_matrice = lectureGraphe(filename, &n, &node_map);

        b = n / q;

        if (n % b != 0) {
            cerr << "Erreur: n=" << n << " doit être divisible par b=" << b << endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        cout << "Nombre de sommets (n) : " << n << endl;
        cout << "Nombre de clusters (k) : " << k << endl;
        cout << "Taille de bloc (b) : " << b << endl;
        cout << "Nombre de processus : " << p << endl;
    }

    // Diffusion de n et k a tous les processus
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&k, 1, MPI_INT, 0, MPI_COMM_WORLD);

    // floyd MPI
    if (rang == 0) {
        cout << "\n>>> Démarrage Floyd..." << endl;
    }

    double t_start_floyd = MPI_Wtime();

    dist_matrice = calculer_floyd_mpi(n, adj_matrice, b, INF);

    double t_floyd = MPI_Wtime() - t_start_floyd;

    MPI_Barrier(MPI_COMM_WORLD);

    // pam MPI
    if (rang == 0) {
        cout << ">>> Démarrage PAM..." << endl;
    }
    double t_start_pam = MPI_Wtime();

    PamResult result = calculer_pam_mpi(n, k, dist_matrice, MAX_ITER_PAM);

    double t_pam = MPI_Wtime() - t_start_pam;

    // affichage des résultats au rank 0 
    if (rang == 0) {

        vector<int> cluster_counts(k, 0);
        vector<vector<int>> cluster_points(k);

        for (int i = 0; i < n; ++i) {
            int c = result.assignments[i];
            if (c < 0 || c >= k) continue;
            cluster_counts[c]++;
            cluster_points[c].push_back(i);
        }

        cout << "\n=== Résultats ===" << endl;
        cout << "Coût total : " << result.total_cout << endl;
        cout << "Médoïdes : ";
        for (size_t c = 0; c < result.medoids.size(); ++c) {
            cout << result.medoids[c];
            if (c + 1 < result.medoids.size()) cout << " ";
        }
        cout << endl;

        cout << "\n=== Points par médoïde ===" << endl;
        for (int c = 0; c < k; ++c) {
            int medoid_id = (c < (int)result.medoids.size())
                             ? result.medoids[c]
                             : -1;

            cout << "Médoïde " << medoid_id << " : ";
            for (size_t j = 0; j < cluster_points[c].size(); ++j) {
                cout << cluster_points[c][j];
                if (j + 1 < cluster_points[c].size()) cout << " ";
            }
            cout << endl;
        }

        cout << "\n=== Durées ===" << endl;
        cout << "Floyd : " << t_floyd << " s" << endl;
        cout << "PAM   : " << t_pam << " s" << endl;
        cout << "Total : " << (t_floyd + t_pam) << " s" << endl;


        if (adj_matrice)  delete[] adj_matrice;
        if (dist_matrice) delete[] dist_matrice;
    }

    MPI_Finalize();
    return 0;
}
