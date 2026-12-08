#ifndef ANALYSIS_H
#define ANALYSIS_H
#include <vector>
#include "codon_data.h"

struct Split {
    std::vector<int> train;
    std::vector<int> test;
};

struct KMeansResult {
    std::vector<int> cluster;
    std::vector<std::vector<double>> centers;
    int iterations = 0;
};

Split trainTestSplit(int n, double testFraction, unsigned seed);
double distance(const std::vector<double>& a, const std::vector<double>& b);
std::vector<std::vector<int>> nearestLabels(const Dataset& data, const Split& split, int maxK);

int vote(const std::vector<int>& neighborLabels, int k, int numClasses);
KMeansResult kMeans(const Dataset& data, int k, int maxIterations, unsigned seed);

#endif
