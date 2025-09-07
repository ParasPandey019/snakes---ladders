#include "stdafx.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fstream>
#include <float.h>
#include <iostream>

#define FRAME_SIZE 320
#define ORDER 12
#define M_PI 3.141592653589793
#define DELTA 0.00001  // Delta value for stopping criteria
#define EPS 0.03       // Epsilon value for codebook perturbation
#define K 32           // Final desired codebook size
#define M 40000          // Universe size (example)
#define DIM 12         // Dimension of Ci

// Global variables
double sig_buf[FRAME_SIZE * 500];
int sig_len;
double autocorr[ORDER + 1] = {0};
double tokhuraWt[DIM] = {1.0, 3.0, 7.0, 13.0, 19.0, 22.0, 25.0, 33.0, 42.0, 50.0, 56.0, 61.0};
double universe[M][DIM] = {{0}}; // Universe data
int num_vectors;

// Function prototypes
void load_signal(const char* filename);
void DC_Shift_and_Normalization(double* signal, int length);
void Hamming_Window(double* frame);
void Calculate_Ri(const double* frame, double* autocorr);
void Calculate_Ai(const double* autocorr, double* lpc_coeffs);
void Calculate_Ci(const double* lpc_coeffs, double* ci_coeffs);
void Save_Ci_To_UniverseCSV(const char* output_filename, int digit, int file_num, double ci[ORDER + 1]);

void load_signal(const char* filename) {
    FILE* file = fopen(filename, "r");
    if (!file) {
        printf("Error opening file %s\n", filename);
        exit(1);
    }

    sig_len = 0;
    while (fscanf(file, "%lf", &sig_buf[sig_len]) != EOF && sig_len < FRAME_SIZE * 500) {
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
        frame[i] *= (0.54 - 0.46 * cos((2 * M_PI * i) / (FRAME_SIZE - 1)));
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

void Calculate_Ci(const double* lpc_coeffs, double* ci_coeffs) {
    ci_coeffs[0] = log(lpc_coeffs[0] * lpc_coeffs[0]);

    for (int m = 1; m <= ORDER; m++) {
        double sum = 0.0;
        for (int k = 1; k <= m; k++) {
            sum += (k / (double)m) * ci_coeffs[k] * lpc_coeffs[m - k];
        }
        ci_coeffs[m] = lpc_coeffs[m] + sum;
    }
}

void Save_Ci_To_UniverseCSV(const char* output_filename, int digit, int file_num, double ci[ORDER + 1]) {
    std::ofstream outfile(output_filename, std::ios_base::app);
    if (!outfile) {
        printf("Error opening file %s for appending results.\n", output_filename);
        return;
    }

    // Write digit, file number, and Ci values
    for (int i = 1; i <= ORDER; i++) {
        outfile << ci[i] << (i < ORDER ? "," : "\n"); // Comma separated except for the last entry
    }
    outfile.close();
}

int main() {
    printf("Started building the universe process\n");
    const char* output_file = "universe.csv";
    std::ofstream outfile(output_file);
    if (!outfile) {
        printf("Error opening file %s for saving results.\n", output_file);
        return 1;
    }

    outfile.close(); // Close file after creation

    // Loop through each digit and file number to process
    for (int digit = 0; digit <= 9; ++digit) {
        for (int file_num = 1; file_num <= 30; ++file_num) {
            char filename[100];
            sprintf(filename, "input/recordings/Digit %d/244101030_E_%d_%d.txt", digit,digit, file_num);

			printf("file_E_%d_%d.txt\t", digit, file_num);
            // Load the signal
            load_signal(filename);
            DC_Shift_and_Normalization(sig_buf, sig_len);

            // Process frames from the loaded signal
            for (int frame_index = 0; frame_index < sig_len / FRAME_SIZE; ++frame_index) {
                double frame[FRAME_SIZE] = {0};
                
                // Extract a frame
                for (int i = 0; i < FRAME_SIZE; ++i) {
                    int idx = frame_index * FRAME_SIZE + i;
                    if (idx < sig_len) {
                        frame[i] = sig_buf[idx];
                    } else {
                        break; // Avoid accessing beyond the loaded signal length
                    }
                }

                // Apply Hamming window and calculate Ri, Ai, Ci
                Hamming_Window(frame);
                double autocorr[ORDER + 1] = {0};
                double lpc_coeffs[ORDER + 1] = {0};
                double ci[ORDER + 1] = {0};

                Calculate_Ri(frame, autocorr);
                Calculate_Ai(autocorr, lpc_coeffs);
                Calculate_Ci(lpc_coeffs, ci);

                // Save Ci to universe.csv
                Save_Ci_To_UniverseCSV(output_file, digit, file_num, ci);
            }
        }
    }

    printf("\nFinished building the universe\n");
    return 0;
}