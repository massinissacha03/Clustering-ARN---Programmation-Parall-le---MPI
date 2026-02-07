#include <iostream>
#include <string>
#include <map>
#include <vector>
#include <chrono> // pour mesurer le temps
#include <iomanip>
#include "Utils.hpp"
#include "ForGraph.hpp"
using namespace std;

int main(int argc, char *argv[])
{
    /* code fourni */
    
    // Détection de l'option CSV
    bool mode_csv = false;
    if (argc >= 2 && string(argv[argc - 1]) == "csv")
    {
        mode_csv = true;
        argc--;
    }
    
    if (argc != 2)
    {
        cout << "Usage : ./main fichier.dot (graphe au format dot)";
        return EXIT_FAILURE;
    }
    char *file_name = argv[1];
    map<string, int> my_nodes; // Dans le .dot les sommets sont désignés par un nom
    int nb_nodes;
    int *mat_adjacence = lectureGraphe(file_name, &nb_nodes, &my_nodes);
    
    if (!mode_csv)
    {
        cout << "matrice d'adjacence" << endl;
        affichage(mat_adjacence, nb_nodes, nb_nodes, 2);
        cout << endl;
    }
    
    // ---- début chrono 
    auto t0 = std::chrono::high_resolution_clock::now();
    int *Dk = MatDistance(nb_nodes, mat_adjacence);
    // ---- fin chrono ----
    auto t1 = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> duree = t1 - t0;
    
    if (mode_csv)
    {
        // Format CSV
        cout << "algo=Floyd"
             << ";n=" << nb_nodes
             << ";b=" << nb_nodes
             << ";nb_procs=1"
             << ";time=" << fixed << setprecision(6) << duree.count()
             << endl;
    }
    else
    {
        cout << "La matrice de distances" << endl;
        affichage(Dk, nb_nodes, nb_nodes, 3);
        // Afficher le temps (en secondes)
        cout << "\n[INFO] n=" << nb_nodes
             << "  ->  Temps sequentiel (calcul) = "
             << duree.count() << " s" << endl;
    }
    
    delete[] mat_adjacence;
    delete[] Dk;
    return 0;
}