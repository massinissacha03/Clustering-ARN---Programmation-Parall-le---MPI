#include "Utils.hpp"
#include <iostream>
#include <fstream>
#include <string>
#include <vector>
using namespace std;

/* Affiche un tableau 2D */
void affichage(int *tab, int n, int m, int format)
{
    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < m; j++)
            cout << setw(format) << tab[i * m + j] << " ";
        cout << endl;
    }
}
/* Lecture d'un fichier fasta */
std::vector<string> Lecture(string file_name)
{
    std::vector<string> V;
    ifstream f;
    f.open(file_name, ifstream::in);
    string line;
    string seq = "";
    getline(f, line);
    getline(f, line);
    while (!f.eof())
    {
        if (line[0] != '>')
            seq += line;
        else
        {
            V.push_back(seq);
            seq = "";
        }
        getline(f, line);
    }
    V.push_back(seq);
    f.close();
    return V;
}

/*   */




