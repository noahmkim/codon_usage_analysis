#include <algorithm>
#include <filesystem>
#include <iostream>
#include <matplot/matplot.h>

//#include "anaylsis.h"
#include "analysis.h"
#include "codon_data.h"

using namespace std;
using namespace matplot;

// creates readable names from kingdom
vector<string> kingdomLabels(const Dataset &data) {
    vector<string> names;
    for (string k: data.kingdoms) {
        names.push_back(kingdomName(k));
    }
    return names;
}

void plotKingdomCounts(const Dataset &data) {
    vector<double> counts(data.kingdoms.size(), 0);
    for (const Organism &org: data.rows) {
        counts[kingdomIndex(data, org.kingdom)]++;
    }
    auto f = figure(true);
    f->size(900, 600);
    bar(counts);
    gca()->x_axis().ticklabels(kingdomLabels(data));
    xtickangle(45);
    title("Number of organisms in each kingdom");
    ylabel("Count");
    f->save("../figures/1_kingdom_counts.png");
}

void plotGCHistograms(const Dataset &data) {
    auto f = figure(true);
    f->size(1300, 1100);
    for (int k = 0; k < data.kingdoms.size(); k++) {
        vector<double> gcValues;
        for (const Organism &org: data.rows) {
            if (org.kingdom == data.kingdoms[k]) {
                gcValues.push_back(org.gc);
            }
        }
        subplot(3, 4, k);
        hist(gcValues, 20);
        xlim({0.2, 0.8});
        title(kingdomName(data.kingdoms[k]));
        xlabel("GC content");
    }
    f->save("../figures/2_gc_histograms.png");
}

 void plotGCScatter(const Dataset &data) {
    auto f = figure(true);
    f->size(1000,750);
    hold(on);
    for (string k: data.kingdoms) {
        vector<double> x, y;
        for (const Organism &org: data.rows) {
            if (org.kingdom == k) {
                x.push_back(org.gc);
                y.push_back(org.gc3);
            }
        }
        auto s = scatter(x,y);
        s->marker_size(4);
        s->marker_face(true);
    }
    hold(off);
    auto lgd = legend(kingdomLabels(data));
    lgd -> location(legend::general_alignment::topleft);
    title("Overal GC content vs GC at 3rd codon position");
    xlabel("GC content");
    ylabel("GC3 content");
    f->save("../figures/3_gc_vs_gc3.png");
}

// codon frequencies for few kingdoms
void plotCodonBars(const Dataset& data) {
    int numK = data.kingdoms.size();
    int numCodons = data.codons.size();
    vector<vector<double>> means(numK, vector<double>(numCodons,0));
    vector<int> counts(numK, 0);
    for (const Organism& org : data.rows) {
        int k = kingdomIndex(data, org.kingdom);
        counts[k]++;
        for (int c = 0; c < numCodons; c++) {
            means[k][c] += org.freq[c];
        }
    }
        for (int k =0; k < numK; k++) {
            for (int c =0; c < numCodons; c++) {
                means[k][c] /= counts[k];
            }
        }
        vector<pair<double,int>> spread;
        for (int c= 0; c<numCodons; c++) {
            double avg = 0;
            for (int k = 0; k < numK; k++) {
                avg += means[k][c];
            }
            avg /= numK;
            double var = 0;
            for (int k = 0; k < numK; k++) {
                var += (means[k][c] - avg) * (means[k][c] - avg);
            }
            spread.push_back({var/numK, c});
        }
        sort(spread.rbegin(), spread.rend());
        // biggest first sorting

        vector<string> show = {"bct", "vrl", "pln", "inv", "pri"};
        vector<vector<double>> y;
        vector<string> legendNames;
        for (string k : show) {
            int ki = kingdomIndex(data, k);
            if (ki == -1) {
                continue;
            }
            vector<double> row;
            for (int i = 0; i < 10; i++){
                row.push_back(means[ki][spread[i].second]);
            }
            y.push_back(row);
            legendNames.push_back(kingdomName(k));
        }
            vector<string> codonNames;
            for (int i = 0; i < 10; i ++) {
                codonNames.push_back(data.codons[spread[i].second]);
            }
            auto f = figure(true);
            f->size(1200,650);
            hold(on);
            double width = 0.8/y.size();
            for (int s = 0; s < (int)y.size(); s++){
                vector<double> x;
                for (int i = 0; i < 10; i++) {
                    x.push_back(i+1+(s-(y.size()-1)/2.0) * width);
                }
                auto b = bar(x,y[s]);
                b->bar_width(width * 0.9);
            }
            hold(off);
            xticks({1,2,3,4,5,6,7,8,9,10});
            xticklabels(codonNames);
            legend(legendNames);
            title("Average frequency of the 10 codons that differ most between kingdoms");
            xlabel("Codon");
            ylabel("Average frequency");
            f->save("../figures/4_codon_bars.png");
        }

// KNN plot kNN accuracy as k changes

void plotKnnAccuracy(const vector<int>& ks, const vector<double>& acc) {
    vector<double> x(ks.begin(), ks.end());
    vector<double> y;
    for (double a : acc) y.push_back(a*100);
    auto f = figure(true);
    f->size(900,600);
    plot(x,y,"-o");
    grid(on);
    title("kNN test accuracy vs k");
    xlabel("k (number of neighbors)");
    ylabel("Accuracy (%)");
    f->save("../figures/5_knn_accuracy.png");
}

void plotHeatmap(vector<vector<double>> table, const vector<string>& rowNames, const vector<string>& colNames, string plotTitle, string xName, string yName, string filename) {
    for (auto& row : table) {
        double total = 0;
        for (double v : row) {
            total += v;
        }
        if (total == 0) {
            continue;
        }
        for (double& v : row) {
            v = 100 * v / total;
        }
    }
    auto f = figure(true);
    f->size(1000,800);
    auto h= heatmap(table);
    h->always_hide_labels(true);

    hold(on);
    for (int r = 0;  r < (int)table.size(); r++) {
        for (int c=0; c < (int)table[r].size(); c++) {
            auto t = text(c+1, r+1, to_string((int)round(table[r][c])));
            if (table[r][c] > 50) {
                t-> color("white");
            }
        }
    }

    hold(off);
    auto ax = gca();
    ax->x_axis().ticklabels(colNames);
    ax->y_axis().ticklabels(rowNames);
    xtickangle(45);
    title(plotTitle);
    xlabel(xName);
    ylabel(yName);
    f->save(filename);
}

int main(int argc, char** argv) {
    string filename = "../codon_usage.csv";
    if (argc > 1) {
        filename = argv[1];
    }
    Dataset data;
    if (!loadDataset(filename, data)) {
        return 1;
    }
    filesystem::create_directories("../figures");
    int numK = data.kingdoms.size();
    cout << "Kingdoms found: " << numK << endl;

    cout << "\nAverage GC content by the kingdom:" << endl;
    for (string k : data.kingdoms) {
        double sum = 0;
        int count = 0;
        for (const Organism& org : data.rows) {
            if (org.kingdom == k) {
                sum += org.gc;
                count++;
            }
        }
        cout << " " << kingdomName(k)<< ": " << sum / count << "  (" << count << " organisms)" << endl;
    }
    plotKingdomCounts(data);
    plotGCHistograms(data);
    plotGCScatter(data);
    plotCodonBars(data);

    cout << "\nRunning kNN ..." << endl;
    Split split = trainTestSplit(data.rows.size(), 0.2,42);
    vector<int> ks = {1,3,5,7,9,11,15,19,25};
    int maxK = ks.back();
    vector<vector<int>> neighbors = nearestLabels(data, split, maxK);
    vector<double> accuracies;
    int bestK = ks[0];
    double bestAcc = 0;
    for (int k : ks) {
        int correct = 0;
        for (int t = 0; t < (int)split.test.size();t++) {
            int guess = vote(neighbors[t], k, numK);
            int actual = kingdomIndex(data, data.rows[split.test[t]].kingdom);
            if (guess == actual) {
                correct++;
            }
        }
        double acc = (double)correct / split.test.size();
        accuracies.push_back(acc);
        cout << " k = " << k << " accuracy = " << acc * 100 << "%" << endl;
        if (acc > bestAcc) {
            bestAcc = acc;
            bestK = k;
        }
    }
    cout << "Best k = " << bestK << " with " << bestAcc * 100 << "% acuracy" << endl;
    plotKnnAccuracy(ks, accuracies);

    vector<vector<double>> confusion (numK, vector<double>(numK, 0));
    for (int t = 0; t < (int)split.test.size(); t++) {
        int guess = vote(neighbors[t], bestK, numK);
        int actual = kingdomIndex(data, data.rows[split.test[t]].kingdom);
        confusion[actual][guess]++;
    }
    plotHeatmap(confusion, kingdomLabels(data), kingdomLabels(data),
        "kNN confusion matrix (k = " + to_string(bestK) + ", % of each actual kingdom)",
        "Predicted kingdom", "Actual kingdom", "../figures/6_knn_confusion.png");

    cout << "\nRunning k-means with k = " << numK << "..." << endl;
    KMeansResult km = kMeans(data, numK, 100, 42);
    cout << " finished after " << km.iterations << " iterations" << endl;

    vector<vector<double>> table(numK, vector<double>(numK, 0));
    for (int i =0; i < (int)data.rows.size(); i++) {
        table[kingdomIndex(data, data.rows[i].kingdom)][km.cluster[i]]++;
    }
    double pure = 0;
    for (int c = 0;  c < numK; c++) {
        double most = 0;
        for (int k = 0; k < numK; k++) {
            if (table[k][c] > most) {
                most = table[k][c];
            }
        }
        pure += most;
    }
    cout << " cluster purity = " << 100 * pure / data.rows.size() << "%" << endl;
    vector<string> clusterNames;
    for (int c = 0; c < numK; c++) {
        clusterNames.push_back("C" + to_string(c));
    }
    plotHeatmap(table, kingdomLabels(data), clusterNames, "Where each kingdom ends up in k-means (% of kingdom)", "Cluster", "Actual kingdom", "../figures/7_kmeans_vs_kingdom.png");
    cout << "\nAll plots saved in figures folder" << endl;
    return 0;
}