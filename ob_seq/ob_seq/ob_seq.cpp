#include "stdafx.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <fstream>
#include <iostream>

#define FRAME_SIZE 320
#define ORDER 12
#define K 32         // Codebook size
#define DIM 12       // Dimensionality of vectors
#define M_PI 3.142857142857
double acorr[ORDER + 1] = {0};

double sig_buf[FRAME_SIZE * 500];
int sig_len;
double tokhuraWt[DIM] = {1.0, 3.0, 7.0, 13.0, 19.0, 22.0, 25.0, 33.0, 42.0, 50.0, 56.0, 61.0};
double centroids[K][DIM] = {{0}};  // Codebook (centroids)

// Function prototypes
// Function prototypes
void Calculate_Ci(const double* lpc_coeffs, double* ci_coeffs, const double* autocorr);
void load_signal(const char* filename);
void DC_Shift_and_Normalization(double* signal, int length);
void Hamming_Window(double* frame);
void Calculate_Ri(const double* frame, double* autocorr);
void Calculate_Ai(const double* autocorr, double* lpc_coeffs);
void Calculate_Ci(const double* lpc_coeffs, double* ci_coeffs);
double tokhura_distance(double vec1[DIM], double vec2[DIM]);
void calculate_observation_sequence(const char* filename, double centroids[K][DIM], int observation_sequence[100]);
int read_codebook_from_csv(const char* filename, double centroids[K][DIM]);

// Tokhura distance calculation
double tokhura_distance(double vec1[DIM], double vec2[DIM]) {
    double distance = 0.0;
    for (int i = 0; i < DIM; i++) {
        distance += tokhuraWt[i] * pow(vec1[i] - vec2[i], 2);
    }
    return distance;
}
/*
// Calculate observation sequence for a signal file
void calculate_observation_sequence(const char* filename, double centroids[K][DIM], int observation_sequence[100]) {
    load_signal(filename);
    DC_Shift_and_Normalization(sig_buf, sig_len);

    int frame_count = 0;
    int num_frames = 100;  // Number of frames to process

    // Loop over each frame
    for (int frame_index = 0; frame_index < num_frames; frame_index++) {
        // Extract frame from the signal buffer
        double frame[FRAME_SIZE] = {0};
        for (int i = 0; i < FRAME_SIZE; i++) {
            int idx = frame_index * FRAME_SIZE + i;
            if (idx < sig_len) {
                frame[i] = sig_buf[idx];
            } else {
                frame[i] = 0.0;  // Zero-padding
            }
        }

        // Apply Hamming window
        Hamming_Window(frame);

        // Calculate Ci values for this frame
        double autocorr[ORDER + 1] = {0};
        double lpc_coeffs[ORDER + 1] = {0};
        double ci[ORDER + 1] = {0};

        Calculate_Ri(frame, autocorr);
        Calculate_Ai(autocorr, lpc_coeffs);
        Calculate_Ci(lpc_coeffs, ci);

        // Find the closest centroid using Tokhura distance
        double min_distance = DBL_MAX;
        int closest_centroid = 0;
        for (int j = 0; j < K; j++) {
            double distance = tokhura_distance(ci + 1, centroids[j]);  // ci + 1 skips ci[0]
            if (distance < min_distance) {
                min_distance = distance;
                closest_centroid = j;
            }
        }

        // Store the closest centroid index as the observation for this frame
        observation_sequence[frame_index] = closest_centroid;
    }
}
*/

// Load codebook from CSV file
int read_codebook_from_csv(const char* filename, double centroids[K][DIM]) {
    FILE* file = fopen(filename, "r");
    if (!file) {
        printf("Error: Could not open file %s\n", filename);
        return -1;
    }

    int count = 0;
    while (count < K && fscanf(file, "%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf",
           &centroids[count][0], &centroids[count][1], &centroids[count][2],
           &centroids[count][3], &centroids[count][4], &centroids[count][5],
           &centroids[count][6], &centroids[count][7], &centroids[count][8],
           &centroids[count][9], &centroids[count][10], &centroids[count][11]) == DIM) {
        count++;
    }

    fclose(file);
    printf("Successfully read %d centroids from %s\n", count, filename);
    return count;
}

// Placeholder for signal-related functions
void load_signal(const char* filename) {
    FILE* file = fopen(filename, "r");
    if (!file) {
        printf("Error opening file %s\n", filename);
        exit(1);
    }

    sig_len = 0;
    while (fscanf(file, "%lf", &sig_buf[sig_len]) != EOF) {
        sig_len++;
    }
    fclose(file);
}

void DC_Shift_and_Normalization(double* signal, int length) {
    double sum = 0.0;
    for (int i = 0; i < length; i++) {
        sum += signal[i];
    }
    double dc_offset = sum / length;
    for (int i = 0; i < length; i++) {
        signal[i] -= dc_offset;
    }

    double max_amp = fabs(signal[0]);
    for (int i = 1; i < length; i++) {
        if (fabs(signal[i]) > max_amp) {
            max_amp = fabs(signal[i]);
        }
    }

    for (int i = 0; i < length; i++) {
        signal[i] = -5000 + ((signal[i]) * 10000.0) / (2 * max_amp);
    }
}

void Hamming_Window(double* frame) {
    for (int i = 0; i < FRAME_SIZE; i++) {
        frame[i] = frame[i] * (0.54 - 0.46 * cos((2 * M_PI * i) / (FRAME_SIZE - 1)));
    }
}

void Calculate_Ri(const double* frame, double* autocorr) {
    for (int i = 0; i <= ORDER; i++) {
        autocorr[i] = 0.0;
        for (int j = 0; j < FRAME_SIZE - i; j++) {
            autocorr[i] += frame[j] * frame[j + i];
        }
    }
}

void Calculate_Ai(const double* autocorr, double* lpc_coeffs) {
    double E[ORDER + 1] = {0};
    double k[ORDER + 1] = {0};
    double alpha[ORDER + 1][ORDER + 1] = {0};

    E[0] = autocorr[0];

    for (int i = 1; i <= ORDER; i++) {
        double sum = 0.0;
        for (int j = 0; j <= i - 1; j++) {
            sum += alpha[j][i - 1] * autocorr[i - j];
        }
        k[i] = (autocorr[i] - sum) / E[i - 1];
        alpha[i][i] = k[i];

        for (int j = 1; j <= i - 1; j++) {
            alpha[j][i] = alpha[j][i - 1] - k[i] * alpha[i - j][i - 1];
        }

        E[i] = (1 - k[i] * k[i]) * E[i - 1];
    }

    for (int i = 1; i <= ORDER; i++) {
        lpc_coeffs[i] = alpha[i][ORDER];
    }
}

//////////////////////////////////////

// Calculate observation sequence for a signal file
void calculate_observation_sequence(const char* filename, double centroids[K][DIM], int observation_sequence[100]) {
    load_signal(filename);
    DC_Shift_and_Normalization(sig_buf, sig_len);

    int frame_count = 0;
    int num_frames = 100;  // Number of frames to process

    // Loop over each frame
    for (int frame_index = 0; frame_index < num_frames; frame_index++) {
        double frame[FRAME_SIZE] = {0};
        for (int i = 0; i < FRAME_SIZE; i++) {
            int idx = frame_index * FRAME_SIZE + i;
            if (idx < sig_len) {
                frame[i] = sig_buf[idx];
            } else {
                frame[i] = 0.0;  // Zero-padding
            }
        }

        // Apply Hamming window
        Hamming_Window(frame);

        // Calculate Ci values for this frame
        double autocorr[ORDER + 1] = {0};
        double lpc_coeffs[ORDER + 1] = {0};
        double ci[ORDER + 1] = {0};

        Calculate_Ri(frame, autocorr);
        Calculate_Ai(autocorr, lpc_coeffs);
        Calculate_Ci(lpc_coeffs, ci, autocorr);  // Updated to pass autocorr

        // Find the closest centroid using Tokhura distance
        double min_distance = DBL_MAX;
        int closest_centroid = 0;
        for (int j = 0; j < K; j++) {
            double distance = tokhura_distance(ci + 1, centroids[j]);  // ci + 1 skips ci[0]
            if (distance < min_distance) {
                min_distance = distance;
                closest_centroid = j;
            }
        }

        // Store the closest centroid index as the observation for this frame
        observation_sequence[frame_index] = closest_centroid;
    }
}

// Calculate Ci values (cepstral coefficients)
void Calculate_Ci(const double* lpc_coeffs, double* ci_coeffs, const double* autocorr) {
    ci_coeffs[0] = log(autocorr[0] * autocorr[0]);  // Use autocorr for Ci[0]

    for (int m = 1; m <= ORDER; m++) {
        double sum = 0.0;
        for (int k = 1; k <= m; k++) {
            sum += (k / (double)m) * ci_coeffs[k] * lpc_coeffs[m - k];
        }
        ci_coeffs[m] = lpc_coeffs[m] + sum;
    }
}


int main() {
    // Load the codebook (centroids) from codebook.csv
    const char* codebook_file = "codebook.csv";
    if (read_codebook_from_csv(codebook_file, centroids) <= 0) {
        return -1;
    }

    // Loop through all files and generate their observation sequences
    for (int digit = 0; digit <= 9; ++digit) {
        for (int file_num = 1; file_num <= 30; ++file_num) {  // Assuming 30 files per digit
            char filename[100];
			sprintf(filename, "input/recordings/Digit %d/244101030_E_%d_%d.txt", digit,digit, file_num);

            // Prepare to store the observation sequence
            int observation_sequence[100] = {0};  // Assuming 100 frames per file

            // Calculate the observation sequence
            calculate_observation_sequence(filename, centroids, observation_sequence);

            // Print the observation sequence for this file
            printf("Observation sequence for %s:\n", filename);
            for (int i = 0; i < 100; i++) {
                printf("%d ", observation_sequence[i]);
            }
            printf("\n");

            // Optionally, write the observation sequence to a file
            char obs_file[100];
			sprintf(obs_file, "./obs/244101030_E_%d_%d_obs.txt", digit, file_num);
			//sprintf(filename, "input/recordings/Digit %d/244101041_E_%d_%d.txt", digit,digit, file_num);
            FILE* obs_out = fopen(obs_file, "w");
            if (obs_out) {
                for (int i = 0; i < 100; i++) {

                    fprintf(obs_out, "%d\n", observation_sequence[i]);
                }
                fclose(obs_out);
            }
        }
    }

    return 0;
}