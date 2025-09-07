#include "stdafx.h"
#include <iostream>
#include <fstream>
#include <cmath>
#include <vector>
#include <cfloat>
#include <string>
#include <sstream>

#define DIM 12         // Dimension of Ci
#define M 40000        // Universe size (example)
#define DELTA 0.00001  // Convergence threshold
#define EPS 0.03       // Epsilon for perturbation
#define MAX_K 32       // Final desired codebook size

double tokhuraWt[DIM] = {1.0, 3.0, 7.0, 13.0, 19.0, 22.0, 25.0, 33.0, 42.0, 50.0, 56.0, 61.0};
double universe[M][DIM] = {{0}}; // Universe data
int num_vectors = 0;

// Function prototypes
int read_universe_from_csv(const char* filename, double universe[M][DIM]);
double tokhura_distance(const double* vector1, const double* vector2);
double total_distortion(double centroids[MAX_K][DIM], int clusters[M], int k);
void assign_vectors_to_clusters(double centroids[MAX_K][DIM], int clusters[M], int k);
void update_centroids(double centroids[MAX_K][DIM], int clusters[M], int k);
void perturb_centroids(double centroids[MAX_K][DIM], int k);
void lloyds_kmeans(int k);
void save_codebook(const char* filename, double centroids[MAX_K][DIM], int k);
void calculate_centroid(double* centroid);

int main() {
    const char* input_file = "universe.csv";
    const char* output_file = "codebook.csv";

    // Load universe data from file
    num_vectors = read_universe_from_csv(input_file, universe);
    if (num_vectors <= 0) {
        std::cerr << "Error: No data read from universe.csv." << std::endl;
        return 1;
    }

    // Begin LBG algorithm with K = 1, doubling to MAX_K
    double centroids[MAX_K][DIM] = {{0}};
    calculate_centroid(centroids[0]);  // Initialize the first centroid as the centroid of the entire universe

    int k = 1;
    while (k <= MAX_K) {
        std::cout << "\nStarting LBG with codebook size K = " << k << std::endl;

        // Apply Lloyd's algorithm with current centroids
        lloyds_kmeans(k);

        // Output the centroids to the console
        std::cout << "Codebook (K = " << k << "):\n";
        for (int i = 0; i < k; i++) {
            std::cout << "Centroid " << i + 1 << ": ";
            for (int j = 0; j < DIM; j++) {
                std::cout << centroids[i][j] << " ";
            }
            std::cout << "\n";
        }

        // Double the codebook size by perturbing current centroids
        if (k < MAX_K) {
            perturb_centroids(centroids, k);
        }

        k *= 2;  // Increase k to the next power of 2
    }

    // Save final codebook to output file
    save_codebook(output_file, centroids, MAX_K);
    std::cout << "Final codebook saved to " << output_file << std::endl;

    return 0;
}

// Function to read universe data from CSV file
int read_universe_from_csv(const char* filename, double universe[M][DIM]) {
    std::ifstream file(filename);
    if (!file.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return -1;
    }

    std::string line;
    int count = 0;
    while (count < M && std::getline(file, line)) {
        std::stringstream ss(line);
        for (int i = 0; i < DIM; i++) {
            std::string value;
            std::getline(ss, value, ',');
            universe[count][i] = std::stod(value);
        }
        count++;
    }
    file.close();
    return count;
}

// Function to calculate Tokhura distance between two vectors
double tokhura_distance(const double* vector1, const double* vector2) {
    double distance = 0.0;
    for (int i = 0; i < DIM; i++) {
        distance += tokhuraWt[i] * pow(vector1[i] - vector2[i], 2);
    }
    return distance;
}

// Calculate total distortion for current clustering
double total_distortion(double centroids[MAX_K][DIM], int clusters[M], int k) {
    double distortion = 0.0;
    for (int i = 0; i < num_vectors; i++) {
        distortion += tokhura_distance(universe[i], centroids[clusters[i]]);
    }
    return distortion / num_vectors;
}

// Assign each vector to the closest centroid
void assign_vectors_to_clusters(double centroids[MAX_K][DIM], int clusters[M], int k) {
    for (int i = 0; i < num_vectors; i++) {
        double min_distance = DBL_MAX;
        int closest_cluster = 0;
        for (int j = 0; j < k; j++) {
            double distance = tokhura_distance(universe[i], centroids[j]);
            if (distance < min_distance) {
                min_distance = distance;
                closest_cluster = j;
            }
        }
        clusters[i] = closest_cluster;
    }
}

// Update centroids based on current cluster assignments
void update_centroids(double centroids[MAX_K][DIM], int clusters[M], int k) {
    double sum[MAX_K][DIM] = {{0}};
    int count[MAX_K] = {0};

    for (int i = 0; i < num_vectors; i++) {
        int cluster = clusters[i];
        for (int j = 0; j < DIM; j++) {
            sum[cluster][j] += universe[i][j];
        }
        count[cluster]++;
    }

    for (int i = 0; i < k; i++) {
        if (count[i] > 0) {
            for (int j = 0; j < DIM; j++) {
                centroids[i][j] = sum[i][j] / count[i];
            }
        }
    }
}

// Perturb centroids to double the codebook size
void perturb_centroids(double centroids[MAX_K][DIM], int k) {
    for (int i = 0; i < k; i++) {
        for (int j = 0; j < DIM; j++) {
            centroids[k + i][j] = centroids[i][j] * (1 + EPS);
            centroids[i][j] *= (1 - EPS);
        }
    }
}

// Lloyd's K-means algorithm for a given codebook size k
void lloyds_kmeans(int k) {
    double centroids[MAX_K][DIM];
    int clusters[M];
    double prev_distortion, curr_distortion = DBL_MAX;
    int iteration = 0;

    do {
        prev_distortion = curr_distortion;
        assign_vectors_to_clusters(centroids, clusters, k);
        update_centroids(centroids, clusters, k);
        curr_distortion = total_distortion(centroids, clusters, k);
        iteration++;
        std::cout << "Iteration " << iteration << ": Distortion = " << curr_distortion << std::endl;
    } while (fabs(prev_distortion - curr_distortion) > DELTA && iteration < 100);
}

// Calculate the centroid of the entire universe
void calculate_centroid(double* centroid) {
    for (int j = 0; j < DIM; j++) {
        centroid[j] = 0.0;
        for (int i = 0; i < num_vectors; i++) {
            centroid[j] += universe[i][j];
        }
        centroid[j] /= num_vectors;
    }
}

// Save the final codebook to a CSV file
void save_codebook(const char* filename, double centroids[MAX_K][DIM], int k) {
    std::ofstream outfile(filename);
    if (!outfile.is_open()) {
        std::cerr << "Error: Could not open file " << filename << std::endl;
        return;
    }

    for (int i = 0; i < k; i++) {
        for (int j = 0; j < DIM; j++) {
            outfile << centroids[i][j];
            if (j < DIM - 1) {
                outfile << ",";
            }
        }
        outfile << "\n";
    }
    outfile.close();
}