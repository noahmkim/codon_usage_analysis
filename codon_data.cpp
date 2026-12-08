#include "codon_data.h"
#include <fstream>
#include <sstream>
#include <iostream>
using namespace std;

static vector<string> splitLine(const string &line) {
    vector<string> parts;
    string piece;
    stringstream ss(line);
    while (getline(ss, piece, ',')) {
        parts.push_back(piece);
    }
    return parts;
}

string kingdomName(const string &code) {
    if (code == "arc") {
        return "Archaea";
    }
    if (code == "bct") {
        return "Bacteria";
    }
    if (code == "phg") {
        return "Phage";
    }
    if (code == "plm") {
        return "Plasmid";
    }
    if (code == "vrl") {
        return "Virus";
    }
    if (code == "pln") {
        return "Plant";
    }
    if (code == "inv") {
        return "Invertebrate";
    }
    if (code == "vrt") {
        return "Vertebrate";
    }
    if (code == "mam") {
        return "Mammal";
    }
    if (code == "rod") {
        return "Rodent";
    }
    if (code == "pri") {
        return "Primate";
    }
    return code;
}

int kingdomIndex(const Dataset &data, const string &code) {
    for (int i = 0; i < data.kingdoms.size(); i++) {
        if (data.kingdoms[i] == code) {
            return i;
        }
    }
    return -1;
}

bool loadDataset(const string &filename, Dataset &data) {
    ifstream file(filename);
    if (!file.is_open()) {
        cout << "Could not open " << filename << endl;
        return false;
    }
    string line;
    getline(file, line);
    if (!line.empty() && line.back() == '\r') {
        line.pop_back();
    }

    // from the UCI codon dataset,
    /*Column 1: Kingdom
    Column 2: DNAtype
    Column 3: SpeciesID
    Column 4: Ncodons
    Column 5: SpeciesName
    Columns 6-69: codon (header: nucleotide bases; entries: frequency of usage (5 digit floating point number)) */
    vector<string> header = splitLine(line);
    for (int i = 5; i < (int) header.size(); i++) {
        data.codons.push_back(header[i]);
    }
    int numCodons = data.codons.size();
    int skipped = 0;
    while (getline(file, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        vector<string> parts = splitLine(line);
        if ((int) parts.size() < 5 + numCodons) {
            skipped++;
            continue;
        }

        Organism org;
        org.kingdom = parts[0];
        org.name = parts[4];

        int start = parts.size() - numCodons;
        bool badRow = false;
        for (int i = start; i < (int) parts.size(); i++) {
            try {
                org.freq.push_back(stod(parts[i]));
            } catch (...) {
                // catching if any rows are bad
                badRow = true;
                break;
            }
        }
        if (badRow) {
            skipped++;
            continue;
        }
        // i have to count the number of G's and C's in each codon.
        double total = 0;
        double gcSum = 0;
        double gc3Sum = 0;
        for (int i = 0; i < numCodons; i++) {
            string c = data.codons[i];
            int gcCount = 0;
            for (char base: c) {
                if (base == 'G' || base == 'C') {
                    gcCount++;
                }
            }
            total += org.freq[i];
            gcSum += org.freq[i] * gcCount;
            if (c[2] == 'G' || c[2] == 'C') {
                gc3Sum += org.freq[i];
            }
        }
        if (total <= 0) {
            skipped++;
            continue;
        }
        org.gc = gcSum / (3 * total);
        org.gc3 = gc3Sum / total;
        data.rows.push_back(org);
    }
    vector<string> order = {"arc", "bct", "phg", "plm","vrl", "pln", "inv", "vrt", "mam", "rod", "pri"};
    for (string k : order) {
        for (const Organism& org : data.rows) {
            if (org.kingdom == k) {
                data.kingdoms.push_back(k);
                break;
            }
        }
    }
    cout << "Loaded " << data.rows.size() << " organisms (" << skipped << " bad rows skipped)" << endl;
    return true;

}
