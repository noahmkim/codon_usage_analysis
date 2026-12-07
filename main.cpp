#include <algorithm>
#include <filesystem>
#include <iostream>
#include <matplot/matplot.h>

//#include "anaylsis.h"
//#include "codon_data.h"

using namespace std;
using namespace matplot;

// creates readable names from kingdom
vector<string> kingdomLabels(const Dataset& data) {
    vector<string> names;
    for (string k : data.kingdoms) {
        names.push_back(kingdomName(k));
    }
    return names;
}

