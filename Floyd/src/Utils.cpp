#include "Utils.hpp"
#include <random>
#include <iostream>
#include <iomanip>
#include <ForGraph.hpp>
using namespace std;

void affichage (int* tab, int n, int m, int format) {
    for (int i=0; i<n; i++) {
        for (int j=0; j<m; j++)
            cout << setw(format) << tab[i*m+j] << " ";
        cout << endl;
    }
}




int* generer_graphe_aleatoire(int n, double densite, bool afficher_matrice)
{
    int* adj = new int[n * n];

    // Initialisation : diag = 0, autres = INF
    for (int i = 0; i < n; ++i)
    {
        for (int j = 0; j < n; ++j)
        {
            if (i == j)
                adj[i * n + j] = 0;
            else
                adj[i * n + j] = INF;
        }
    }

    // RNG
    std::random_device rd;
    std::mt19937 gen(rd());
    std::uniform_real_distribution<> proba(0.0, 1.0);
    std::uniform_int_distribution<> poids(1, 10);

    // On génère un graphe non orienté : i<j puis symétrie
    for (int i = 0; i < n; ++i)
    {
        for (int j = i + 1; j < n; ++j)
        {
            if (proba(gen) < densite)
            {
                int w = poids(gen);
                adj[i * n + j] = w;
                adj[j * n + i] = w;
            }
        }
    }

    if (afficher_matrice)
    {
        std::cout << "Matrice d'adjacence aléatoire (rang 0)\n";
        affichage(adj, n, n, 2);
        std::cout << '\n';
    }

    return adj;
}


