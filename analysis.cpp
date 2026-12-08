#include "analysis.h"
#include <algorithm>
#include <cmath>
#include <random>

using namespace std;

Split trainTestSplit(int n, double testFraction, unsigned seed) {
    vector<int> idx(n);
    for (int i = 0; i < n; i++) {
        idx[i] = i;
    }
    mt19937 rng(seed);
    shuffle(idx.begin(), idx.end(), rng);
    int numTest = n * testFraction;
    Split s;
    for (int i = 0; i < n; i++) {
        if (i < numTest) {
            s.test.push_back(idx[i]);
        } else {
            s.train.push_back(idx[i]);
        }
    }
    return s;
}

double distance(const vector<double> &a, const vector<double> &b) {
    double sum = 0;
    for (int i = 0; i < (int) a.size(); i++) {
        double d = a[i] - b[i];
        sum += d * d;
    }
    return sqrt(sum);
}

vector<vector<int> > nearestLabels(const Dataset &data, const Split &split, int maxK) {
    vector<vector<int> > result;
    for (int t: split.test) {
        vector<pair<double, int> > dists;
        for (int r: split.train) {
            double d = distance(data.rows[t].freq, data.rows[r].freq);
            int label = kingdomIndex(data, data.rows[r].kingdom);
            dists.push_back({d, label});
        }
        partial_sort(dists.begin(), dists.begin() + maxK, dists.end());
        vector<int> labels;
        for (int i = 0; i < maxK; i++) {
            labels.push_back(dists[i].second);

        }
        result.push_back(labels);
    }
        return result;

}

int vote(const vector<int> &neighborLabels, int k, int numClasses) {
    vector<int> counts(numClasses, 0);
    for (int i = 0; i < k; i++) {
        counts[neighborLabels[i]]++;
    }
        int best = *max_element(counts.begin(), counts.end());
        for (int i = 0; i < k; i++) {
            if (counts[neighborLabels[i]] == best) {
                return neighborLabels[i];
            }
        }
        return neighborLabels[0];

}

KMeansResult kMeans(const Dataset &data, int k, int maxIterations, unsigned seed) {
    int n = data.rows.size();
    int dims = data.rows[0].freq.size();
    KMeansResult res;
    res.cluster.assign(n, -1);

    vector<int> idx(n);
    for (int i = 0; i < n; i++) {
        idx[i] = i;
    }
    mt19937 rng(seed);
    shuffle(idx.begin(), idx.end(), rng);
    for (int c = 0; c < k; c++) {
        res.centers.push_back(data.rows[idx[c]].freq);
    }
    for (int iter = 0; iter < maxIterations; iter++) {
        res.iterations = iter + 1;

        bool changed = false;
        for (int i = 0; i < n; i++) {
            int bestC = 0;
            double bestD = distance(data.rows[i].freq, res.centers[0]);

            for (int c = 1; c < k; c++) {
                double d = distance(data.rows[i].freq, res.centers[c]);
                if (d < bestD) {
                    bestD = d;
                    bestC = c;
                }
            }
            if (res.cluster[i] != bestC) {
                res.cluster[i] = bestC;
                changed = true;
            }
        }

        if (!changed) {
            break;
        }
        vector<vector<double> > sums(k, vector<double>(dims, 0));
        vector<int> counts(k, 0);
        for (int i = 0; i < n; i++) {
            int c = res.cluster[i];
            counts[c]++;
            for (int d = 0; d < dims; d++) {
                sums[c][d] += data.rows[i].freq[d];
            }
        }
        for (int c = 0; c < k; c++) {
            if (counts[c] == 0) {
                continue;
            }
            for (int d = 0; d < dims; d++) {
                res.centers[c][d] = sums[c][d] / counts[c];
            }
        }
    }
    return res;
}
