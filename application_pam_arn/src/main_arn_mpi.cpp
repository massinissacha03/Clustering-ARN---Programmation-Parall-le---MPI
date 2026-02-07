#include <mpi.h>
#include <iostream>
#include <vector>
#include <string>
#include <cstring>
#include <cmath>
#include <iomanip>
#include <fstream>
#include "floyd_mpi.hpp"
#include "pam_mpi.hpp"
#include "Utils.hpp"
#include "ForGraph.hpp"
using namespace std;
/**
 * @brief Calcule la distance de Hamming entre deux séquences
 * @param seq1 Première séquence
 * @param seq2 Deuxième séquence
 * @return Distance de Hamming
 */
static int distance_hamming(const string &seq1, const string &seq2)
{
    int distance = 0;
    for (size_t i = 0; i < seq1.length(); i++)
    {
        if (seq1[i] != seq2[i])
        {
            distance++; // a chaque elem different la distance augmente de 1
        }
    }
    return distance;
}
/**
 * @brief Programme principal : ARN MPI (Hamming + Floyd + PAM)
 */
int main(int argc, char **argv)
{
    MPI_Init(&argc, &argv);
    // Initialisation MPI
    int rang, nb_procs;
    MPI_Comm_rank(MPI_COMM_WORLD, &rang);
    MPI_Comm_size(MPI_COMM_WORLD, &nb_procs);
    // Détection de l'option CSV
    bool mode_csv = false;
    if (argc >= 2 && string(argv[argc - 1]) == "csv")
    {
        mode_csv = true;
        argc--;
    }
    // Lecture des arguments
    if (argc < 2)
    {
        if (rang == 0)
        {
            cerr << "Usage: mpirun -np P ./arn_mpi <fasta> [k] [epsilon] [csv]" << endl;
        }
        MPI_Finalize();
        return 1;
    }
    string fichier_fasta = argv[1];
    int k = 4;
    int epsilon = 70;
    if (argc >= 3)
        k = stoi(argv[2]);
    if (argc >= 4)
        epsilon = stoi(argv[3]);
    
    // Vérifier l'existence du fichier
    if (rang == 0)
    {
        ifstream fichier(fichier_fasta);
        if (!fichier.good())
        {
            if (!mode_csv)
                cerr << "Erreur: fichier " << fichier_fasta << " introuvable" << endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        fichier.close();
    }
    
    // Calcul de q à partir de nb_procs
    int q = (int)sqrt(nb_procs);
    if (q * q != nb_procs)
    {
        if (rang == 0 && !mode_csv)
        {
            cerr << "Erreur: p=" << nb_procs << endl;
        }
        MPI_Finalize();
        return 1;
    }
    MPI_Barrier(MPI_COMM_WORLD); // on synchronise avant de commencer le calcul du temps
    double t_debut = MPI_Wtime();
    // Lecture des seqs (rang 0)
    vector<string> sequences;
    int n = 0;
    int b = 0;
    if (rang == 0)
    {
        sequences = Lecture(fichier_fasta);
        n = sequences.size();
        b = n / q;
        if (n % b != 0)
        {
            if (!mode_csv)
                cerr << "Erreur: n=" << n << " doit être divisible par b=" << b << endl;
            MPI_Abort(MPI_COMM_WORLD, 1);
        }
        if (!mode_csv)
        {
            cout << "Séquences: " << n << endl;
            cout << "k: " << k << endl;
            cout << "epsilon: " << epsilon << endl;
            cout << "Taille de bloc (b): " << b << endl;
        }
    }
    // bcat de n
    MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (rang != 0)
    {
        sequences.resize(n);
    }
    // bcast longueur et seqs
    int longueur = 0;
    if (rang == 0)
        longueur = sequences[0].size();
    MPI_Bcast(&longueur, 1, MPI_INT, 0, MPI_COMM_WORLD);
    char *buffer = new char[n * longueur];
    if (rang == 0)
    {
        for (int i = 0; i < n; i++)
        {
            memcpy(buffer + i * longueur, sequences[i].c_str(), longueur);
        }
    }
    MPI_Bcast(buffer, n * longueur, MPI_CHAR, 0, MPI_COMM_WORLD);
    if (rang != 0)
    {
        for (int i = 0; i < n; i++)
        { 
            sequences[i] = string(buffer + i * longueur, longueur);
        }
    }
    delete[] buffer;
    // Calcul Hamming parallèle
    if (rang == 0 && !mode_csv)
    {
    //au rank 0 
        cout << "\n>>> Démarrage Hamming..." << endl;
    }
    double t0 = MPI_Wtime();
    int lignes_par_proc = n / nb_procs; //on partage les lignes de la matrice entre les processus
    int *local_adj = new int[lignes_par_proc * n];
    for (int i_loc = 0; i_loc < lignes_par_proc; i_loc++) // chaque processus calcule ses lignes locales
    {
// conversion indice local -> global , 
// ex : rang 2 , lignes_par_proc = 5 , i_loc = 3  => 2*5 + 3 = 13
        int i_global = rang * lignes_par_proc + i_loc; 
        
        for (int j = 0; j < n; j++)
        {
            if (i_global == j)
            {
                local_adj[i_loc * n + j] = 0; // diagonale 
            }
            else
            {
                //  : on calcule la distance de Hamming entre deux seq 
                int dist = distance_hamming(sequences[i_global], sequences[j]);
            
                
                local_adj[i_loc * n + j] = (dist < epsilon) ? dist : 0;
            }
        }
    }
    int *matrice_adj = nullptr;
    if (rang == 0)
        matrice_adj = new int[n * n];
    
    // on fait la collection de toutes les parties vers la matrice au ran 0  
    MPI_Gather(local_adj, lignes_par_proc * n, MPI_INT,
               matrice_adj, lignes_par_proc * n, MPI_INT,
               0, MPI_COMM_WORLD);
    delete[] local_adj;
    // chaque processus libère la mémoire de sa portion locale
   
    double t_hamming = MPI_Wtime() - t0;
    // Floyd-Warshall MPI
    if (rang == 0 && !mode_csv)
    {
        cout << ">>> Démarrage Floyd..." << endl;
    }
    MPI_Barrier(MPI_COMM_WORLD);
    t0 = MPI_Wtime();
    int *dist_matrice = calculer_floyd_mpi(n, matrice_adj, b, INF);
    double t_floyd = MPI_Wtime() - t0;
    if (rang == 0)
        delete[] matrice_adj;
    // PAM MPI
    if (rang == 0 && !mode_csv)
    {
        cout << ">>> Démarrage PAM..." << endl;
    }
    MPI_Barrier(MPI_COMM_WORLD);
    t0 = MPI_Wtime();
    PamResult resultat = calculer_pam_mpi(n, k, dist_matrice, 100);
    double t_pam = MPI_Wtime() - t0;
    // Affichage résultats
    if (rang == 0)
    {
        double t_total = MPI_Wtime() - t_debut;
        if (mode_csv)
        {
            // Format CSV
            cout << "algo=PAM"
                 << ";n=" << n
                 << ";k=" << k
                 << ";epsilon=" << epsilon
                 << ";nb_procs=" << nb_procs
                 << ";time=" << fixed << setprecision(6) << t_total
                 << endl;
        }
        else
        {
            // Répartition par cluster
            vector<vector<int>> cluster_points(k);
            for (int i = 0; i < n; ++i)
            {
                int c = resultat.assignments[i];
                if (c >= 0 && c < k)
                {
                    cluster_points[c].push_back(i);
                }
            }
            cout << "\n=== Résultats ===" << endl;
            cout << "Coût total : " << resultat.total_cout << endl;
            cout << "Médoïdes : ";
            for (size_t c = 0; c < resultat.medoids.size(); ++c)
            {
                cout << resultat.medoids[c];
                if (c + 1 < resultat.medoids.size())
                    cout << " ";
            }
            cout << endl;
            cout << "\n=== Points par médoïde ===" << endl;
            for (int c = 0; c < k; ++c)
            {
                int medoid_id = (c < (int)resultat.medoids.size())
                                    ? resultat.medoids[c]
                                    : -1;
                cout << "Médoïde " << medoid_id << " : ";
                for (size_t j = 0; j < cluster_points[c].size(); ++j)
                {
                    cout << cluster_points[c][j];
                    if (j + 1 < cluster_points[c].size())
                        cout << " ";
                }
                cout << endl;
            }
            cout << "\n=== Durées ===" << endl;
            cout << "Hamming : " << t_hamming << " s" << endl;
            cout << "Floyd   : " << t_floyd << " s" << endl;
            cout << "PAM     : " << t_pam << " s" << endl;
            cout << "Total   : " << t_total << " s" << endl;
        }
        
        delete[] dist_matrice;
    }
    MPI_Finalize();
    return 0;
}