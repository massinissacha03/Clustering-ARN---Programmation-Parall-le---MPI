#include <mpi.h>
#include <iostream>
#include <map>
#include <string>
#include <iomanip>
#include <cmath>
#include <vector>
#include "ForGraph.hpp"
#include "Utils.hpp"
#include "floyd_mpi.hpp"

/**
 * @brief Vérifie les arguments de la ligne de commande
 */
bool verifier_arguments(int argc, char** argv, int rang)
{
    // On permet un argument de plus pour "csv"
    if (argc < 2)
    {
        if (rang == 0)
        {
            std::cout << "Usage :\n"
                      << "  mpirun -np P ./floyd_mpi fichier.dot [csv]\n"
                      << "  mpirun -np P ./floyd_mpi random <n> [densite] [csv]\n";
        }
        return false;
    }

    // Si "random" est utilisé, vérification basique
    if (std::string(argv[1]) == "random" && argc < 3)
    {
        if (rang == 0)
        {
            std::cout << "Usage random : mpirun -np P ./floyd_mpi random <n> [densite] [csv]\n";
        }
        return false;
    }

    return true;
}

/**
 * @brief Lit le graphe depuis un fichier .dot
 */
int* lire_graphe(char* nom_fichier, int &n, bool afficher_matrice)
{
    std::map<std::string, int> noms_vers_indices;
    int* adj = lectureGraphe(nom_fichier, &n, &noms_vers_indices);

    if (afficher_matrice)
    {
        std::cout << "Matrice d'adjacence (rang 0)\n";
        affichage(adj, n, n, 2);
        std::cout << '\n';
    }

    return adj;
}

/**
 * @brief Exécute Floyd-Warshall avec chronométrage
 */
static int* executer_floyd_avec_chrono(int n, int* adj, int taille_bloc, double &duree_max)
{
    MPI_Barrier(MPI_COMM_WORLD);
    double t0 = MPI_Wtime();

    int* distances = calculer_floyd_mpi(n, adj, taille_bloc, INF);

    MPI_Barrier(MPI_COMM_WORLD);
    double t1 = MPI_Wtime();
    double duree_locale = t1 - t0;

    MPI_Reduce(&duree_locale, &duree_max, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    return distances;
}

/**
 * @brief Affiche les résultats (Standard ou CSV)
 */
void afficher_resultats(int* distances, int n, int taille_bloc, int nb_procs, double duree_max, bool mode_csv)
{
    if (mode_csv)
    {
        // Format CSV demandé : algo=Floyd;n=...;b=...;nb_procs=...;time=...
        std::cout << "algo=Floyd"
                  << ";n=" << n
                  << ";b=" << taille_bloc   // b remplace k dans le contexte de Floyd
                  << ";nb_procs=" << nb_procs
                  << ";time=" << std::fixed << std::setprecision(6) << duree_max
                  << std::endl;
    }
    else
    {
        // Affichage verbeux classique
        if (distances)
        {
            std::cout << "Matrice des distances (MPI)\n";
            affichage(distances, n, n, 3);
        }

        std::cout << std::fixed << std::setprecision(6)
                  << "\n[INFO] n=" << n
                  << ", b=" << taille_bloc
                  << ", p=" << nb_procs
                  << "  ->  Temps MPI (calcul) = " << duree_max << " s\n";
    }
}

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    
    int rang = 0, nb_procs = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang);
    MPI_Comm_size(MPI_COMM_WORLD, &nb_procs);

    // 1. Détection de l'option CSV (si présente à la fin)
    bool mode_csv = false;
    if (argc >= 2 && std::string(argv[argc - 1]) == "csv")
    {
        mode_csv = true;
        argc--; // On réduit argc pour que les autres fonctions ignorent "csv"
    }

    if (!verifier_arguments(argc, argv, rang))
    {
        MPI_Finalize();
        return 1;
    }

    // Vérification carré parfait pour p
    int q = (int)sqrt(nb_procs);
    if (q * q != nb_procs)
    {
        if (rang == 0 && !mode_csv) // On évite les erreurs polluantes en mode CSV
            std::cerr << "Erreur: p=" << nb_procs << " doit être un carré parfait (1, 4, 9, 16...)\n";
        MPI_Finalize();
        return 1;
    }

    int n = 0;
    int* adj = nullptr;
    int taille_bloc = 0;
    
    if (rang == 0)
    {
        std::string mode = argv[1];

        // Pour ne pas polluer le CSV, on n'affiche les infos de génération que si !mode_csv
        if (mode == "random") 
        {
            n = std::stoi(argv[2]);
            double densite = (argc >= 4) ? std::stod(argv[3]) : 0.5;
            
            if (!mode_csv) {
                std::cout << ">>> Mode Random : Génération graphe n=" << n << " (d=" << densite << ")\n";
            }
            adj = generer_graphe_aleatoire(n, densite, !mode_csv); // Afficher matrice seulement si pas CSV
        }
        else 
        {
            if (!mode_csv) std::cout << ">>> Mode Fichier : " << argv[1] << "\n";
            adj = lire_graphe(argv[1], n, !mode_csv);
        }
        
        taille_bloc = n / q;
        
        if (n % q != 0) 
        {
            if (!mode_csv) std::cerr << "Erreur: n=" << n << " non divisible par q=" << q << "\n";
            if (adj) delete[] adj;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
    }

    // Diffusion de n et taille_bloc pour que tous les procs aient les infos (si nécessaire pour logiques futures)
    // Note: calculer_floyd_mpi fait déjà ses bcasts, mais c'est plus sûr pour main
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&taille_bloc, 1, MPI_INT, 0, MPI_COMM_WORLD);


    double duree_max = 0.0;
    int* distances = executer_floyd_avec_chrono(n, adj, taille_bloc, duree_max);

    if (rang == 0)
    {
        afficher_resultats(distances, n, taille_bloc, nb_procs, duree_max, mode_csv);
        
        delete[] distances;
        delete[] adj;
    }

    MPI_Finalize();
    return 0;
}