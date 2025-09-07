#include "stdAfx.h"
#include <stdio.h>
#include <stdlib.h>
#include <sys/stat.h>
#include <direct.h>

#define S 5    // Number of states
#define N 32   // Number of observation symbols
#define T 85   // Length of each observation sequence

// Global Variables
long double A[S][S], B[S][N], pie[S], alpha[T][S], beta[T][S];
long double gamma[T][S], delta[T][S], eeta[T][S][S];
int sai[T][S], q[T], obv[T];

// Function Declarations
void initialize_model();
void read_observations(const char* filename);
long double forward();
void viterbi();
void backward();
void EM();
void eeta_gamma_cal();
void reestimate();
void save_model(const char* filename);

int main() {
    char filename[50];
    long double probs[30];  // Array to store probabilities for each sequence

    for (int digit = 0; digit < 10; digit++) {  // Iterate over each digit (0-9)
        for (int seq = 1; seq <= 30; seq++) {   // Iterate over each sequence (1-30)
            initialize_model();  // Initialize or reset the HMM model parameters

            // Generate the filename based on the digit and sequence
            sprintf(filename, "obs/244101030_E_%d_%d_obs.txt", digit, seq);
            read_observations(filename);  // Load observation sequence for training

            long double prev = -1, p = 0;
            int iter = 1;

            // Iterative training loop with convergence check
            while (iter < 1001 && p > prev) {
                prev = p;
                forward();      // Perform the forward algorithm
                backward();     // Perform the backward algorithm
                viterbi();      // Decode the sequence using Viterbi
                EM();           // Expectation-Maximization step
                p = forward();  // Update probability after EM

                if (p > prev) {
                    printf("Iteration %d: Probability: %Le\n", iter, p);
                }

                iter++;
            }

            probs[seq - 1] = prev;  // Store the final probability for this sequence

            // Create directory for digit if it doesn't exist
            char dir_name[20];
            sprintf(dir_name, "HMMs/%d", digit);
            mkdir(dir_name);

            // Save the trained model parameters
            char model_filename[50];
            sprintf(model_filename, "HMMs/training_%d_%d.txt", digit, seq);
            save_model(model_filename);  // Save the trained model parameters
        }
    }

    return 0;
}

// Initialize the HMM model parameters
void initialize_model() {
    for (int i = 0; i < S; i++) {
        pie[i] = 1.0 / S;  // Initialize initial state distribution
        for (int j = 0; j < S; j++) {
            A[i][j] = 1.0 / S;  // Initialize transition probabilities
        }
        for (int k = 0; k < N; k++) {
            B[i][k] = 1.0 / N;  // Initialize observation probabilities
        }
    }
}

// Read Observations from file
void read_observations(const char* filename) {
    FILE* fptr = fopen(filename, "r");
    if (!fptr) {
        printf("Error opening file %s\n", filename);
        exit(1);
    }

    for (int i = 0; i < T; i++) {
        fscanf(fptr, "%d", &obv[i]);
    }

    fclose(fptr);
}

// Forward Algorithm
long double forward() {
    for (int i = 0; i < S; i++) {
        alpha[0][i] = pie[i] * B[i][obv[0] - 1];
    }

    for (int t = 1; t < T; t++) {
        for (int j = 0; j < S; j++) {
            alpha[t][j] = 0;
            for (int i = 0; i < S; i++) {
                alpha[t][j] += alpha[t - 1][i] * A[i][j];
            }
            alpha[t][j] *= B[j][obv[t] - 1];
        }
    }

    long double result = 0;
    for (int i = 0; i < S; i++) {
        result += alpha[T - 1][i];
    }

    return result;
}

// Backward Algorithm
void backward() {
    for (int i = 0; i < S; i++) {
        beta[T - 1][i] = 1;
    }

    for (int t = T - 2; t >= 0; t--) {
        for (int i = 0; i < S; i++) {
            beta[t][i] = 0;
            for (int j = 0; j < S; j++) {
                beta[t][i] += A[i][j] * B[j][obv[t + 1] - 1] * beta[t + 1][j];
            }
        }
    }
}

// Viterbi Algorithm
void viterbi() {
    for (int i = 0; i < S; i++) {
        delta[0][i] = pie[i] * B[i][obv[0] - 1];
        sai[0][i] = 0;
    }

    for (int t = 1; t < T; t++) {
        for (int j = 0; j < S; j++) {
            long double max_v = 0;
            int max_s = 0;
            for (int i = 0; i < S; i++) {
                if (delta[t - 1][i] * A[i][j] > max_v) {
                    max_v = delta[t - 1][i] * A[i][j];
                    max_s = i;
                }
            }
            delta[t][j] = max_v * B[j][obv[t] - 1];
            sai[t][j] = max_s;
        }
    }

    long double max_prob = -1;
    for (int i = 0; i < S; i++) {
        if (delta[T - 1][i] > max_prob) {
            max_prob = delta[T - 1][i];
            q[T - 1] = i;
        }
    }

    for (int t = T - 2; t >= 0; t--) {
        q[t] = sai[t + 1][q[t + 1]];
    }
}

// Expectation-Maximization step
void EM() {
    eeta_gamma_cal();
    reestimate();
}

// Calculate Eeta and Gamma values
void eeta_gamma_cal() {
    for (int t = 0; t < T - 1; t++) {
        long double d = 0;
        for (int i = 0; i < S; i++)
            for (int j = 0; j < S; j++)
                d += alpha[t][i] * A[i][j] * B[j][obv[t + 1] - 1] * beta[t + 1][j];
        
        if (d == 0) d = 1e-10;

        for (int i = 0; i < S; i++) {
            gamma[t][i] = 0;
            for (int j = 0; j < S; j++) {
                eeta[t][i][j] = (alpha[t][i] * A[i][j] * B[j][obv[t + 1] - 1] * beta[t + 1][j]) / d;
                gamma[t][i] += eeta[t][i][j];
            }
        }
    }
}

// Reestimate Model Parameters
void reestimate() {
    for (int i = 0; i < S; i++) {
        pie[i] = gamma[0][i];
        for (int j = 0; j < S; j++) {
            long double num = 0, deno = 0;
            for (int t = 0; t < T - 1; t++) {
                num += eeta[t][i][j];
                deno += gamma[t][i];
            }
            A[i][j] = num / deno;
        }
    }

    for (int j = 0; j < S; j++) {
        for (int k = 0; k < N; k++) {
            long double num = 0, deno = 0;
            for (int t = 0; t < T; t++) {
                if (obv[t] - 1 == k) num += gamma[t][j];
                deno += gamma[t][j];
            }
            B[j][k] = num / deno;
        }
    }
}

// Save the model parameters to a file
void save_model(const char* filename) {
    FILE* fptr = fopen(filename, "w");
    if (!fptr) {
        printf("Error saving model to %s\n", filename);
        exit(1);
    }

    for (int i = 0; i < S; i++) {
        for (int j = 0; j < S; j++) {
            fprintf(fptr, "%Le ", A[i][j]);
        }
        fprintf(fptr, "\n");
    }

    for (int i = 0; i < S; i++) {
        for (int k = 0; k < N; k++) {
            fprintf(fptr, "%Le ", B[i][k]);
        }
        fprintf(fptr, "\n");
    }

    for (int i = 0; i < S; i++) {
        fprintf(fptr, "%Le ", pie[i]);
    }
    fprintf(fptr, "\n");

    fclose(fptr);
}