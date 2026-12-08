#ifndef CODON_DATA_H
#define CODON_DATA_H

#include<string>
#include <vector>

struct Organism {
    std::string kingdom;
    std::string name;
    std::vector<double> freq;
    double gc = 0;
    double gc3 = 0;
};

struct Dataset {
    std::vector<std::string> codons;
    std::vector<Organism> rows;
    std::vector<std::string> kingdoms;
};

bool loadDataset(const std::string& filename, Dataset& data);
std::string kingdomName(const std::string& code);
int kingdomIndex(const Dataset& data, const std::string& code);

#endif