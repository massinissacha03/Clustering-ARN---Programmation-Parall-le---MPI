#ifndef UTILS_HPP
#define UTILS_HPP

#include <vector>
#include <string>
#include <iomanip>
#include <iostream>

using namespace std;

/**
 * @brief Affiche une matrice
 */
void affichage(int* tab, int n, int m, int format);

/**
 * @brief Lit un fichier FASTA et retourne les séquences
 */
std::vector<string> Lecture(string file_name);

#endif