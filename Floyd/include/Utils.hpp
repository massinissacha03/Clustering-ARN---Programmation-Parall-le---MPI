#ifndef UTILS_HPP
#define UTILS_HPP

#include <iostream>
#include <iomanip>

using namespace std;
/**
 * @brief Pour faciliter l'affichage
 * 
 * @param tab représentant une matrice de taille n x m
 * @param n 
 * @param m 
 * @param format pour un affichage aligné.
 */

void affichage (int* tab, int n, int m, int format);
/**
 * @brief Génère une matrice d'adjacence aléatoire (graphe non orienté pondéré)
 * @param n Nombre de sommets
 * @param densite Probabilité d'existence d'une arête entre deux sommets (0.0 à 1.0)
 * @param afficher_matrice Si true, affiche la matrice sur la sortie standard
 * @return Pointeur vers la matrice d'adjacence (taille n*n)
 *
 */
int* generer_graphe_aleatoire(int n, double densite, bool afficher_matrice);

#endif