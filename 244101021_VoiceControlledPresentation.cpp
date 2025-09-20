// 244101021_VoiceControlledPresentation.cpp : Defines the entry point for the console application.

#include "stdafx.h"
#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#include <string.h>
#include <ctype.h>  // For 'isdigit'
#include <limits.h>
#include <float.h>  // For DBL_MAX

#include <iostream>
#include <Windows.h>
#include <mmsystem.h>
#include <direct.h>  // For creating directories
#include <string>
#include <sstream>   // For stringstream
#pragma comment(lib, "winmm.lib")
using namespace std;

// Disable warnings about unsafe functions
#define _CRT_SECURE_NO_WARNINGS

// Constants
#define FRAME_SIZE 320
#define WAV_LENGTH (16025 * 3)
#define MAX_REPETITIONS 40  // Limit for command repetitions

// HMM and Codebook Parameters
#define P 12
#define F 50 // Count of stable frames
#define PI 3.14159265358979323846
#define CODEBOOK_SIZE 32
#define STATES 5 // Number of states in HMM
#define OBSERVATIONS 32 // Size of observation sequence (codebook size)
#define FILES_PER_COMMAND 30 // 30 recordings per command
#define COMMANDS 2 // "previous" and "next"
#define MAX_ITERATIONS 1000
#define DISTORTION_THRESHOLD 0.0001
const double THRESHOLD = 5000.0; // Threshold for normalization

// Global variables
double max_value; // To find max value sample
double dc, nF; // DC shift and normalization factor
long Size;     // Size of the sample data
int files = 0; // To track the number of files processed

// Arrays for samples, energy, frame-wise samples, Ai values, auto-correlation values
double nums[200000], energy[100000], stableFrames[F][FRAME_SIZE];

// Arrays for storing the values of Ri, Ai, Ci, CiTrain
double R[F][P + 1], Ai[F][P + 1], C[F][P + 1], CiTrain[COMMANDS][FILES_PER_COMMAND][F][P + 1];
double codebook[CODEBOOK_SIZE][P + 1]; // Codebook for LBG

// Tokhura weights
double tokhuraWeights[] = {1.0, 3.0, 7.0, 13.0, 19.0, 22.0, 25.0, 33.0, 42.0, 50.0, 56.0, 61.0};

// HMM Parameters
double A[COMMANDS][FILES_PER_COMMAND][STATES][STATES];        // Transition matrix for each file
double B[COMMANDS][FILES_PER_COMMAND][STATES][OBSERVATIONS];  // Observation matrix for each file
double Pi[COMMANDS][FILES_PER_COMMAND][STATES];               // Initial state probabilities for each file

// Averages of HMM models
double A_avg[COMMANDS][STATES][STATES];
double B_avg[COMMANDS][STATES][OBSERVATIONS];
double Pi_avg[COMMANDS][STATES];

// Function prototypes
void readInputFile(char *filename, int commandIndex, int fileIndex);
void calc_dcShift(char *filename);
void calc_nFactor(char *filename);
void findStableFrames();
void applyHammingWindow();
void computeAutocorrelation();
void ComputeDurbinAlgorithm(int commandIndex, int fileIndex);
void ComputeDurbinAlgorithm_Test(); // For testing
void prepareCodebook();
void lbg(double ciTrain[][FILES_PER_COMMAND][F][P + 1], double codebook[][P + 1], int totalFiles, int codebookSize);
void generateObservationSequence(double ciTrain[F][P + 1], int observationSequence[F], double codebook[CODEBOOK_SIZE][P + 1]);
void initializeHMM(int commandIndex, int fileIndex);
void updateHMM(int commandIndex, int fileIndex, int observationSequence[F]);
void calculateAverageHMM(int commandIndex);
void trainHMM(int commandIndex);
void TrainingCommands();
double calculateTokhuraDistance(double vec1[], double vec2[]);
void testCommands();
double forwardAlgorithm(int observationSequence[F], double A[STATES][STATES], double B[STATES][OBSERVATIONS], double Pi[STATES]);
void generateTestingObservationSequence(double testCi[F][P + 1], int observationSequence[F], double codebook[CODEBOOK_SIZE][P + 1]);
void readTestInputFile(char *filename);
void printFinalHMMModels();

// Live Recording Functions

void PlayRecord(short int* audioSample) {
    const int numSamples = WAV_LENGTH;
    int sampleRate = 16025;

    HWAVEOUT waveOut;
    WAVEFORMATEX waveFmt;
    waveFmt.wFormatTag = WAVE_FORMAT_PCM;
    waveFmt.nChannels = 1;
    waveFmt.nSamplesPerSec = sampleRate;
    waveFmt.nAvgBytesPerSec = sampleRate * 2;
    waveFmt.nBlockAlign = 2;
    waveFmt.wBitsPerSample = 16;
    waveFmt.cbSize = 0;

    if (waveOutOpen(&waveOut, WAVE_MAPPER, &waveFmt, 0L, 0L, WAVE_FORMAT_DIRECT) != MMSYSERR_NOERROR) {
        printf("Error: Unable to open audio output device.\n");
        return;
    }

    WAVEHDR waveHeaderOut;
    waveHeaderOut.lpData = (LPSTR)audioSample;
    waveHeaderOut.dwBufferLength = numSamples * 2;
    waveHeaderOut.dwBytesRecorded = 0;
    waveHeaderOut.dwUser = 0L;
    waveHeaderOut.dwFlags = 0L;
    waveHeaderOut.dwLoops = 0L;
    waveOutPrepareHeader(waveOut, &waveHeaderOut, sizeof(WAVEHDR));

    printf("Playing audio...\n");
    waveOutWrite(waveOut, &waveHeaderOut, sizeof(waveHeaderOut));

    Sleep(3 * 1000);  // Playback duration

    waveOutClose(waveOut);
}

void StartRecord(short int* audioSample) {
    const int numSamples = WAV_LENGTH;
    int sampleRate = 16025;

    HWAVEIN waveIn;
    MMRESULT result;

    WAVEFORMATEX waveFmt;
    waveFmt.wFormatTag = WAVE_FORMAT_PCM;
    waveFmt.nChannels = 1;
    waveFmt.nSamplesPerSec = sampleRate;
    waveFmt.nAvgBytesPerSec = sampleRate * 2;
    waveFmt.nBlockAlign = 2;
    waveFmt.wBitsPerSample = 16;
    waveFmt.cbSize = 0;

    result = waveInOpen(&waveIn, WAVE_MAPPER, &waveFmt, 0L, 0L, WAVE_FORMAT_DIRECT);

    if (result != MMSYSERR_NOERROR) {
        printf("Error: Unable to open audio input device. Error code: %d\n", result);
        return;
    }

    WAVEHDR waveHeaderIn;
    waveHeaderIn.lpData = (LPSTR)audioSample;
    waveHeaderIn.dwBufferLength = numSamples * 2;
    waveHeaderIn.dwBytesRecorded = 0;
    waveHeaderIn.dwUser = 0L;
    waveHeaderIn.dwFlags = 0L;
    waveHeaderIn.dwLoops = 0L;
    waveInPrepareHeader(waveIn, &waveHeaderIn, sizeof(WAVEHDR));

    result = waveInAddBuffer(waveIn, &waveHeaderIn, sizeof(WAVEHDR));
    if (result != MMSYSERR_NOERROR) {
        printf("Error: Unable to add buffer to input device. Error code: %d\n", result);
        waveInClose(waveIn);
        return;
    }

    result = waveInStart(waveIn);
    if (result != MMSYSERR_NOERROR) {
        printf("Error: Unable to start audio input device. Error code: %d\n", result);
        waveInClose(waveIn);
        return;
    }

    printf("Recording audio for 3 seconds...\n");
    Sleep(3 * 1000);  // Duration of recording

    waveInClose(waveIn);
    PlayRecord(audioSample);
}

// Helper function to convert int to string using stringstream (compatible with VS2010)
std::string int_to_string(int value) {
    std::ostringstream oss;
    oss << value;
    return oss.str();
}

// Function to create directories and handle errors
bool create_directory(const std::string& path) {
    if (_mkdir(path.c_str()) != 0) {
        if (errno == EEXIST) {
            // Directory already exists
            return true;
        }
        else {
            // Failed to create directory
            printf("Failed to create directory: %s. Error code: %d\n", path.c_str(), errno);
            return false;
        }
    }
    return true;
}

// Function to save audio data to a text file
bool save_data(int command, int utterance, short int* audioSample) {
    // Define command names
    const char* commandNames[COMMANDS] = { "previous", "next" };
    std::string commandName = commandNames[command];

    char filePath[1000];
    sprintf(filePath, "English/txt/%s/244101021_%s_%d.txt", commandName.c_str(), commandName.c_str(), utterance);

    FILE* file = fopen(filePath, "w+");
    if (!file) {
        printf("Error opening file %s for writing.\n", filePath);
        return false;  // Return false instead of exiting
    }

    for (int idx = 0; idx < WAV_LENGTH; idx++) {
        fprintf(file, "%d\n", audioSample[idx]);
    }

    fclose(file);
    printf("Data saved as %s\n", filePath);
    return true;
}

// Function to save audio data to a WAV file
bool save_to_wav(int command, int utterance, short int* audioSample) {
    // Define command names
    const char* commandNames[COMMANDS] = { "previous", "next" };
    std::string commandName = commandNames[command];

    char filePath[1000];
    sprintf(filePath, "English/wav/%s/244101021_%s_%d.wav", commandName.c_str(), commandName.c_str(), utterance);

    FILE* wavFile = fopen(filePath, "wb");
    if (!wavFile) {
        printf("Error opening WAV file %s for writing.\n", filePath);
        return false;  // Return false instead of exiting
    }

    int sampleRate = 16025;
    int audioDataLength = WAV_LENGTH * 2; // 2 bytes per sample for 16-bit audio

    // Write WAV header
    fwrite("RIFF", 1, 4, wavFile);
    int chunkSize = 36 + audioDataLength;
    fwrite(&chunkSize, 4, 1, wavFile);
    fwrite("WAVE", 1, 4, wavFile);
    fwrite("fmt ", 1, 4, wavFile);
    int fmtChunkSize = 16;
    fwrite(&fmtChunkSize, 4, 1, wavFile);
    short audioFormat = 1;
    fwrite(&audioFormat, 2, 1, wavFile);
    short numChannels = 1;
    fwrite(&numChannels, 2, 1, wavFile);
    fwrite(&sampleRate, 4, 1, wavFile);
    int byteRate = sampleRate * 2;
    fwrite(&byteRate, 4, 1, wavFile);
    short blockAlign = 2;
    fwrite(&blockAlign, 2, 1, wavFile);
    short bitsPerSample = 16;
    fwrite(&bitsPerSample, 2, 1, wavFile);
    fwrite("data", 1, 4, wavFile);
    fwrite(&audioDataLength, 4, 1, wavFile);
    fwrite(audioSample, 2, WAV_LENGTH, wavFile);

    fclose(wavFile);
    printf("WAV file saved as %s\n", filePath);
    return true;
}

// Function to calculate DC shift from the input file
void calc_dcShift(char *filename) {
    FILE *ptr = fopen(filename, "r");
    if (ptr == NULL) {
        printf("File not found: %s\n", filename);
        exit(1);
    }
    dc = 0;
    double input;
    long int size = 0;
    while (fscanf(ptr, "%lf", &input) == 1) {
        dc += input;
        size++;
    }
    dc /= size;
    fclose(ptr);
}

// Function to calculate normalization factor
void calc_nFactor(char *filename) {
    calc_dcShift(filename);  // Ensure DC shift is applied first

    FILE *ptr = fopen(filename, "r");
    if (ptr == NULL) {
        printf("Error opening file: %s\n", filename);
        exit(1);
    }

    max_value = 0;
    double input;
    while (fscanf(ptr, "%lf", &input) == 1) {
        if (fabs(input) > max_value) {
            max_value = fabs(input);
        }
    }
    fclose(ptr);

    nF = (double)THRESHOLD / max_value;  

    for (int i = 0; i < Size; i++) {
        nums[i] = (nums[i] - dc) * nF;
    }
}

// Function to find stable frames based on energy
void findStableFrames() {
    long int curr = 0, indexMax = 0;
    int i = 0;
    double sum_en = 0, max_en = 0;
    int energyindex = 0;

    // Calculate energy for each frame
    while (curr < Size) {
        if (i == FRAME_SIZE) {
            sum_en /= FRAME_SIZE;
            if (max_en < sum_en) {
                max_en = sum_en;
                indexMax = energyindex;
            }
            energy[energyindex++] = sum_en;
            sum_en = 0;
            i = 0;
        }
        i++;
        sum_en += nums[curr] * nums[curr];
        curr++;
    }

    // Adjust the window to select 50 stable frames
    long leftIndex = (indexMax > 25) ? (indexMax - 25) * FRAME_SIZE : 0;  // Select 25 frames before the max energy frame
    long rightIndex = (indexMax < (energyindex - 26)) ? (indexMax + 25) * FRAME_SIZE : energyindex * FRAME_SIZE;  // Select 25 frames after the max energy frame

    // Populate stable frames
    int f = 0;
    for (int i = leftIndex, j = 0; i < rightIndex; i++) {
        stableFrames[f][j++] = nums[i];
        if (j == FRAME_SIZE) {
            f++;
            j = 0;
        }
        if (f == F) break;  // Stop once we have 50 stable frames
    }
}

// Function to apply Hamming window to stable frames
void applyHammingWindow() {
    for (int f = 0; f < F; f++) {
        for (int j = 0; j < FRAME_SIZE; j++) {
            double hammingCoeff = 0.54 - 0.46 * cos(2 * PI * j / (FRAME_SIZE - 1));
            stableFrames[f][j] *= hammingCoeff;
        }
    }
}


// Function to compute autocorrelation values
void computeAutocorrelation() {
    for (int f = 0; f < F; f++) {
        for (int i = 0; i <= P; i++) {
            R[f][i] = 0;
            for (int j = 0; j < FRAME_SIZE - i; j++) {
                R[f][i] += stableFrames[f][j] * stableFrames[f][j + i];
            }
        }
    }
}

// Function to compute cepstral coefficients using Durbin's algorithm
void ComputeDurbinAlgorithm(int commandIndex, int fileIndex) {
    double alpha[13][13], E[13], K[13];
    for (int f = 0; f < F; f++) {
        E[0] = R[f][0];
        for (int i = 1; i <= P; i++) {
            double sum = 0;
            for (int j = 1; j < i; j++) {
                sum += alpha[i - 1][j] * R[f][i - j];
            }
            K[i] = (R[f][i] - sum) / E[i - 1];
            alpha[i][i] = K[i];
            for (int j = 1; j < i; j++) {
                alpha[i][j] = alpha[i - 1][j] - K[i] * alpha[i - 1][i - j];
            }
            E[i] = (1 - K[i] * K[i]) * E[i - 1];
        }
        for (int i = 1; i <= P; i++) {
            Ai[f][i] = alpha[P][i];
        }
    }
    // Apply raised sine window to the cepstral coefficients
    for (int f = 0; f < F; f++) {
        for (int m = 1; m <= P; m++) {
            C[f][m] = Ai[f][m] * (1 + (P / 2.0) * sin((PI * m) / P));
        }
    }
    // Store the calculated C's into CiTrain for training
    for (int f = 0; f < F; f++) {
        for (int p = 1; p <= P; p++) {
            CiTrain[commandIndex][fileIndex][f][p] = C[f][p];
        }
    }
}

// Function to compute cepstral coefficients for testing
void ComputeDurbinAlgorithm_Test() {
    double alpha[13][13], E[13], K[13];
    for (int f = 0; f < F; f++) {
        E[0] = R[f][0];
        for (int i = 1; i <= P; i++) {
            double sum = 0;
            for (int j = 1; j < i; j++) {
                sum += alpha[i - 1][j] * R[f][i - j];
            }
            K[i] = (R[f][i] - sum) / E[i - 1];
            alpha[i][i] = K[i];
            for (int j = 1; j < i; j++) {
                alpha[i][j] = alpha[i - 1][j] - K[i] * alpha[i - 1][i - j];
            }
            E[i] = (1 - K[i] * K[i]) * E[i - 1];
        }
        for (int i = 1; i <= P; i++) {
            Ai[f][i] = alpha[P][i];
        }
    }
    // Apply raised sine window to the cepstral coefficients
    for (int f = 0; f < F; f++) {
        for (int m = 1; m <= P; m++) {
            C[f][m] = Ai[f][m] * (1 + (P / 2.0) * sin((PI * m) / P));
        }
    }
}

// Function to calculate cepstral coefficients and store in CiTrain
void Calculate_ais(char *filename, int commandIndex, int fileIndex) {
    calc_nFactor(filename);  
    findStableFrames();
    applyHammingWindow();
    computeAutocorrelation();
    ComputeDurbinAlgorithm(commandIndex, fileIndex);
}

// Function to read input file and compute CiTrain
void readInputFile(char *filename, int commandIndex, int fileIndex) {
    FILE *file = fopen(filename, "r");
    if (!file) {
        printf("File not found: %s\n", filename);
        exit(1);
    }

    char line[100];
    int sampleCount = 0;
    while (fgets(line, sizeof(line), file) != NULL) {
        if (isdigit(line[0]) || line[0] == '-' || line[0] == '+') {
            nums[sampleCount++] = atof(line);
        }
    }
    fclose(file);

    Size = sampleCount;  
    Calculate_ais(filename, commandIndex, fileIndex);
}

// Function to calculate Tokhura distance between two vectors
double calculateTokhuraDistance(double vec1[], double vec2[]) {
    double distance = 0;
    for (int i = 1; i <= P; i++) {
        distance += tokhuraWeights[i - 1] * pow(vec1[i] - vec2[i], 2);
    }
    return distance;
}

// LBG Algorithm for Codebook Generation
void lbg(double ciTrain[][FILES_PER_COMMAND][F][P + 1], double codebook[][P + 1], int totalFiles, int desiredCodebookSize) {
    printf("Running LBG algorithm...\n");

    // Input Validation
    if (totalFiles != COMMANDS * FILES_PER_COMMAND) {
        printf("Error: totalFiles (%d) does not match COMMANDS * FILES_PER_COMMAND (%d).\n", totalFiles, COMMANDS * FILES_PER_COMMAND);
        return;
    }

    if (desiredCodebookSize > CODEBOOK_SIZE) {
        printf("Error: Desired codebook size (%d) exceeds maximum allowed (%d).\n", desiredCodebookSize, CODEBOOK_SIZE);
        return;
    }

    // Initialization
    int codebookSizeCurrent = 1;
    double epsilon = 0.03; // Splitting perturbation factor

    // Initialize codebook with the overall mean of all frames
    for (int p = 0; p <= P; p++) {
        codebook[0][p] = 0.0;
        for (int c = 0; c < COMMANDS; c++) {
            for (int f = 0; f < FILES_PER_COMMAND; f++) {
                for (int frame = 0; frame < F; frame++) {
                    codebook[0][p] += ciTrain[c][f][frame][p];
                }
            }
        }
        codebook[0][p] /= (totalFiles * F);
    }

    // Codebook Splitting and Refinement
    while (codebookSizeCurrent < desiredCodebookSize) {
        // Check if splitting will exceed CODEBOOK_SIZE
        if (codebookSizeCurrent * 2 > CODEBOOK_SIZE) {
            printf("Error: Splitting would exceed maximum codebook size (%d).\n", CODEBOOK_SIZE);
            break;
        }

        // Split existing codebook vectors into two by perturbing with epsilon
        for (int i = 0; i < codebookSizeCurrent; i++) {
            for (int p = 0; p <= P; p++) {
                codebook[codebookSizeCurrent + i][p] = codebook[i][p] * (1.0 + epsilon);
                codebook[i][p] *= (1.0 - epsilon);
            }
        }
        codebookSizeCurrent *= 2;

        // Initialize cluster sums and counts
        double clusterSums[CODEBOOK_SIZE][P + 1];
        int clusterCounts[CODEBOOK_SIZE];
        memset(clusterSums, 0, sizeof(clusterSums));
        memset(clusterCounts, 0, sizeof(clusterCounts));

        // Initialize distortion for the first iteration
        double distortion = 0.0, prevDistortion = 0.0;
        int iteration = 0;

        // Begin refinement iterations
        do {
            prevDistortion = distortion;
            distortion = 0.0;

            // Reset cluster sums and counts for this iteration
            memset(clusterSums, 0, sizeof(clusterSums));
            memset(clusterCounts, 0, sizeof(clusterCounts));

            // Assign each frame to the nearest cluster and accumulate sums and counts
            for (int c = 0; c < COMMANDS; c++) {
                for (int f = 0; f < FILES_PER_COMMAND; f++) {
                    for (int frame = 0; frame < F; frame++) {
                        double minDist = DBL_MAX;
                        int bestCluster = 0;

                        // Find the nearest cluster (codebook vector)
                        for (int k = 0; k < codebookSizeCurrent; k++) {
                            double dist = calculateTokhuraDistance(ciTrain[c][f][frame], codebook[k]);
                            if (dist < minDist) {
                                minDist = dist;
                                bestCluster = k;
                            }
                        }

                        // Accumulate distortion
                        distortion += minDist;

                        // Update cluster sums and counts
                        for (int p = 0; p <= P; p++) {
                            clusterSums[bestCluster][p] += ciTrain[c][f][frame][p];
                        }
                        clusterCounts[bestCluster]++;
                    }
                }
            }

            // Update codebook vectors based on accumulated sums
            for (int k = 0; k < codebookSizeCurrent; k++) {
                if (clusterCounts[k] > 0) {
                    for (int p = 0; p <= P; p++) {
                        codebook[k][p] = clusterSums[k][p] / clusterCounts[k];
                    }
                }
            }

            iteration++;

            // Check for convergence or maximum iterations
            if (fabs(distortion - prevDistortion) <= DISTORTION_THRESHOLD) {
                break;
            }

            if (iteration >= MAX_ITERATIONS) {
                printf("Warning: Reached maximum iterations (%d) without full convergence.\n", MAX_ITERATIONS);
                break;
            }

        } while (1); // Controlled by break statements

        printf("Codebook size %d refinement complete, distortion: %lf\n", codebookSizeCurrent, distortion / (totalFiles * F));
    }

    printf("LBG clustering complete with codebook size %d.\n", codebookSizeCurrent);
}

// Function to prepare the codebook using all files
void prepareCodebook() {
    printf("Preparing codebook using all files...\n");
    lbg(CiTrain, codebook, COMMANDS * FILES_PER_COMMAND, CODEBOOK_SIZE);
    printf("Codebook preparation completed.\n");
}

// Function to generate observation sequence for a given file based on the codebook
void generateObservationSequence(double ciTrain[F][P + 1], int observationSequence[F], double codebook[CODEBOOK_SIZE][P + 1]) {
    for (int f = 0; f < F; f++) {  // Iterate over frames
        double minDistance = DBL_MAX;
        int bestCodeword = -1;
        for (int k = 0; k < CODEBOOK_SIZE; k++) {  // Iterate over all codewords in the codebook
            double dist = calculateTokhuraDistance(ciTrain[f], codebook[k]);  // Calculate distance between the current Ci frame and each codeword
            if (dist < minDistance) {  // Find the codeword with the minimum distance
                minDistance = dist;
                bestCodeword = k;  // Store the index of the closest codeword
            }
        }
        observationSequence[f] = bestCodeword;  // Assign the closest codeword as the observation for this frame
    }
}

// Function to initialize HMM model parameters with an inertia model
void initializeHMM(int commandIndex, int fileIndex) {
    // Initialize Pi (initial state probabilities)
    for (int i = 0; i < STATES; i++) {
        Pi[commandIndex][fileIndex][i] = 1.0 / STATES;  // Uniform distribution across states
    }

    // Initialize A (transition probabilities) with inertia
    for (int i = 0; i < STATES; i++) {
        double sum = 0.0;
        for (int j = 0; j < STATES; j++) {
            if (j == i) {
                A[commandIndex][fileIndex][i][j] = 0.7;  // High probability of staying in the same state
            }
            else if (j == i + 1 && j < STATES) {
                A[commandIndex][fileIndex][i][j] = 0.3;  // Lower probability of moving to the next state
            }
            else {
                A[commandIndex][fileIndex][i][j] = 0.0;  // No transition to non-adjacent states
            }
            sum += A[commandIndex][fileIndex][i][j];
        }
        for (int j = 0; j < STATES; j++) {
            A[commandIndex][fileIndex][i][j] /= sum;  // Normalize
        }
    }

    // Initialize B (observation probabilities) to 1/OBSERVATIONS for each observation
    for (int i = 0; i < STATES; i++) {
        for (int k = 0; k < OBSERVATIONS; k++) {
            B[commandIndex][fileIndex][i][k] = 1.0 / OBSERVATIONS;  // Uniform distribution for observations
        }
    }
}

// Function to update HMM using Baum-Welch Algorithm
void updateHMM(int commandIndex, int fileIndex, int observationSequence[F]) {
    double alpha[F][STATES], beta[F][STATES], gamma[F][STATES], xi[F - 1][STATES][STATES];
    double sumGamma[STATES] = { 0 };
    double sumGammaMinus[STATES] = { 0 };

    // Forward procedure
    for (int i = 0; i < STATES; i++) {
        alpha[0][i] = Pi[commandIndex][fileIndex][i] * B[commandIndex][fileIndex][i][observationSequence[0]];
    }
    for (int t = 1; t < F; t++) {
        for (int j = 0; j < STATES; j++) {
            double sum = 0.0;
            for (int i = 0; i < STATES; i++) {
                sum += alpha[t - 1][i] * A[commandIndex][fileIndex][i][j];
            }
            alpha[t][j] = sum * B[commandIndex][fileIndex][j][observationSequence[t]];
        }
    }

    // Backward procedure
    for (int i = 0; i < STATES; i++) {
        beta[F - 1][i] = 1.0;
    }
    for (int t = F - 2; t >= 0; t--) {
        for (int i = 0; i < STATES; i++) {
            beta[t][i] = 0.0;
            for (int j = 0; j < STATES; j++) {
                beta[t][i] += A[commandIndex][fileIndex][i][j] * B[commandIndex][fileIndex][j][observationSequence[t + 1]] * beta[t + 1][j];
            }
        }
    }

    // Compute gamma and xi
    for (int t = 0; t < F - 1; t++) {
        double denom = 0.0;
        for (int i = 0; i < STATES; i++) {
            for (int j = 0; j < STATES; j++) {
                denom += alpha[t][i] * A[commandIndex][fileIndex][i][j] * B[commandIndex][fileIndex][j][observationSequence[t + 1]] * beta[t + 1][j];
            }
        }
        for (int i = 0; i < STATES; i++) {
            gamma[t][i] = 0.0;
            for (int j = 0; j < STATES; j++) {
                xi[t][i][j] = 0.0;
                if (denom != 0.0) {
                    xi[t][i][j] = (alpha[t][i] * A[commandIndex][fileIndex][i][j] * B[commandIndex][fileIndex][j][observationSequence[t + 1]] * beta[t + 1][j]) / denom;
                }
                gamma[t][i] += xi[t][i][j];
            }
        }
    }

    // Special case for gamma_T-1(i)
    double denom = 0.0;
    for (int i = 0; i < STATES; i++) {
        denom += alpha[F - 1][i];
    }
    for (int i = 0; i < STATES; i++) {
        if (denom != 0.0) {
            gamma[F - 1][i] = alpha[F - 1][i] / denom;
        }
        else {
            gamma[F - 1][i] = 0.0;
        }
    }

    // Re-estimate Pi
    for (int i = 0; i < STATES; i++) {
        Pi[commandIndex][fileIndex][i] = gamma[0][i];
    }

    // Re-estimate A
    for (int i = 0; i < STATES; i++) {
        sumGammaMinus[i] = 0.0;
        for (int t = 0; t < F - 1; t++) {
            sumGammaMinus[i] += gamma[t][i];
        }
    }
    for (int i = 0; i < STATES; i++) {
        for (int j = 0; j < STATES; j++) {
            double numer = 0.0;
            for (int t = 0; t < F - 1; t++) {
                numer += xi[t][i][j];
            }
            if (sumGammaMinus[i] != 0.0) {
                A[commandIndex][fileIndex][i][j] = numer / sumGammaMinus[i];
            }
            else {
                A[commandIndex][fileIndex][i][j] = 0.0;
            }
        }
    }

    // Re-estimate B
    for (int i = 0; i < STATES; i++) {
        double sumGammaTotal = sumGammaMinus[i] + gamma[F - 1][i];  // Sum over all time steps
        for (int k = 0; k < OBSERVATIONS; k++) {
            double numer = 0.0;
            for (int t = 0; t < F; t++) {
                if (observationSequence[t] == k) {
                    numer += gamma[t][i];
                }
            }
            if (sumGammaTotal != 0.0) {
                B[commandIndex][fileIndex][i][k] = numer / sumGammaTotal;
            }
            else {
                B[commandIndex][fileIndex][i][k] = 0.0;
            }
        }
    }
}

// Function to calculate average HMM for a command
void calculateAverageHMM(int commandIndex) {
    for (int i = 0; i < STATES; i++) {
        Pi_avg[commandIndex][i] = 0.0;
        for (int j = 0; j < STATES; j++) {
            A_avg[commandIndex][i][j] = 0.0;
        }
        for (int k = 0; k < OBSERVATIONS; k++) {
            B_avg[commandIndex][i][k] = 0.0;
        }
    }

    for (int file = 0; file < FILES_PER_COMMAND; file++) {
        for (int i = 0; i < STATES; i++) {
            Pi_avg[commandIndex][i] += Pi[commandIndex][file][i];
            for (int j = 0; j < STATES; j++) {
                A_avg[commandIndex][i][j] += A[commandIndex][file][i][j];
            }
            for (int k = 0; k < OBSERVATIONS; k++) {
                B_avg[commandIndex][i][k] += B[commandIndex][file][i][k];
            }
        }
    }

    for (int i = 0; i < STATES; i++) {
        Pi_avg[commandIndex][i] /= FILES_PER_COMMAND;
        for (int j = 0; j < STATES; j++) {
            A_avg[commandIndex][i][j] /= FILES_PER_COMMAND;
        }
        for (int k = 0; k < OBSERVATIONS; k++) {
            B_avg[commandIndex][i][k] /= FILES_PER_COMMAND;
        }
    }
}

// Function to train HMM models for a command
void trainHMM(int commandIndex) {
    printf("Training HMM for command %d...\n", commandIndex);
    for (int i = 0; i < FILES_PER_COMMAND; i++) {
        initializeHMM(commandIndex, i);
        int observationSequence[F];
        generateObservationSequence(CiTrain[commandIndex][i], observationSequence, codebook);
        // Perform multiple iterations of Baum-Welch to refine the model
        int iterations = 100;
        for (int iter = 0; iter < iterations; iter++) {
            updateHMM(commandIndex, i, observationSequence);
        }
    }
    calculateAverageHMM(commandIndex);
}

// Function to print the final HMM models
void printFinalHMMModels() {
    int precision = 6;
    const char* commandNames[COMMANDS] = { "previous", "next" };

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        printf("\nCommand '%s' HMM Model:\n", commandNames[cmd]);

        printf("Pi: [ ");
        for (int i = 0; i < STATES; i++) {
            printf("%.*lf ", precision, Pi_avg[cmd][i]);
        }
        printf("]\n");

        printf("A Matrix:\n");
        for (int i = 0; i < STATES; i++) {
            for (int j = 0; j < STATES; j++) {
                printf("%.*lf ", precision, A_avg[cmd][i][j]);
            }
            printf("\n");
        }

        printf("B Matrix:\n");
        for (int i = 0; i < STATES; i++) {
            for (int j = 0; j < OBSERVATIONS; j++) {
                printf("%.*lf ", precision, B_avg[cmd][i][j]);
            }
            printf("\n");
        }
    }
}

// Function to perform training on all commands
void TrainingCommands() {
    printf("Starting training...\n");

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        char filename[100];
        for (int i = 0; i < FILES_PER_COMMAND; i++) {
            // Define file naming convention based on commands
            const char* commandNames[COMMANDS] = { "previous", "next" };
            sprintf(filename, "English/txt/%s/244101021_%s_%d.txt", commandNames[cmd], commandNames[cmd], i + 1);
            readInputFile(filename, cmd, i);
        }
    }

    prepareCodebook();

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        trainHMM(cmd);
    }

    printf("Training completed.\n");
    printFinalHMMModels();
}

// Function to implement the forward algorithm
double forwardAlgorithm(int observationSequence[F], double A_matrix[STATES][STATES], double B_matrix[STATES][OBSERVATIONS], double Pi_vector[STATES]) {
    double alpha[F][STATES];

    // Step 1: Initialization
    for (int i = 0; i < STATES; i++) {
        alpha[0][i] = Pi_vector[i] * B_matrix[i][observationSequence[0]];
    }

    // Step 2: Recursion
    for (int t = 1; t < F; t++) {
        for (int j = 0; j < STATES; j++) {
            double sum = 0.0;
            for (int i = 0; i < STATES; i++) {
                sum += alpha[t - 1][i] * A_matrix[i][j];
            }
            alpha[t][j] = sum * B_matrix[j][observationSequence[t]];
        }
    }

    // Step 3: Termination - Calculate the probability P(O|λ)
    double probability = 0;
    for (int i = 0; i < STATES; i++) {
        probability += alpha[F - 1][i];
    }

    return probability;
}

// Function to compute cepstral coefficients for testing
void CalculateTest_ais(char *filename) {
    calc_nFactor(filename);  
    findStableFrames();
    applyHammingWindow();
    computeAutocorrelation();
    ComputeDurbinAlgorithm_Test();  // Compute Ci for testing
}

// Function to read test input file and generate Ci values
void readTestInputFile(char *filename) {
    FILE *file = fopen(filename, "r");
    if (!file) {
        printf("File not found: %s\n", filename);
        exit(1);
    }

    char line[100];
    int sampleCount = 0;
    while (fgets(line, sizeof(line), file) != NULL) {
        if (isdigit(line[0]) || line[0] == '-' || line[0] == '+') {
            nums[sampleCount++] = atof(line);
        }
    }
    fclose(file);

    Size = sampleCount;  
    CalculateTest_ais(filename);
}

// Function to generate observation sequence for testing
void generateTestingObservationSequence(double testCi[F][P + 1], int observationSequence[F], double codebook[CODEBOOK_SIZE][P + 1]) {
    for (int f = 0; f < F; f++) {  // Iterate over frames
        double minDistance = DBL_MAX;
        int bestCodeword = -1;
        for (int k = 0; k < CODEBOOK_SIZE; k++) {  // Iterate over all codewords in the codebook
            double dist = calculateTokhuraDistance(testCi[f], codebook[k]);  // Calculate distance between the current Ci frame and each codeword
            if (dist < minDistance) {  // Find the codeword with the minimum distance
                minDistance = dist;
                bestCodeword = k;  // Store the index of the closest codeword
            }
        }
        observationSequence[f] = bestCodeword;  // Assign the closest codeword as the observation for this frame
    }
}

// Testing phase
void testCommands() {
    printf("Initiating testing phase...\n");

    int correctPredictions = 0;
    int totalTests = 0;
    int commandCorrect[COMMANDS] = { 0 }; // Array to store correct predictions for each command
    int commandTotal[COMMANDS] = { 0 };   // Array to store total tests for each command

    // Process test files for each command
    for (int targetCommand = 0; targetCommand < COMMANDS; targetCommand++) {
        const char* commandNames[COMMANDS] = { "previous", "next" };
        char filePath[100];
        for (int fileIndex = FILES_PER_COMMAND + 1; fileIndex <= FILES_PER_COMMAND + 10; fileIndex++) {  // Assuming test files are numbered 41-50
            sprintf(filePath, "English/txt/%s/244101021_%s_%d.txt", commandNames[targetCommand], commandNames[targetCommand], fileIndex);

            // Step 1: Read test file and generate CI values for testing
            readTestInputFile(filePath);  // Reads file and generates Ci values

            // Step 2: Generate observation sequence for testing
            int obsSequence[F];
            generateTestingObservationSequence(C, obsSequence, codebook);

            // Step 3: Apply forward algorithm on each command's model to determine the prediction
            double highestProb = -DBL_MAX;
            int detectedCommand = -1;

            for (int modelCommand = 0; modelCommand < COMMANDS; modelCommand++) {
                double prob = forwardAlgorithm(obsSequence, A_avg[modelCommand], B_avg[modelCommand], Pi_avg[modelCommand]);

                if (prob > highestProb) {
                    highestProb = prob;
                    detectedCommand = modelCommand;
                }
            }

            // Step 4: Compare predicted command with actual command
            if (detectedCommand == targetCommand) {
                correctPredictions++;
                commandCorrect[targetCommand]++;
            }

            commandTotal[targetCommand]++;
            totalTests++;
            printf("File %d: Actual = %s, Predicted = %s\n", fileIndex, commandNames[targetCommand], commandNames[detectedCommand]);
        }
    }

    // Step 5: Print accuracy for each command
    printf("\nCommand-wise Accuracy:\n");
    for (int c = 0; c < COMMANDS; c++) {
        const char* commandNames[COMMANDS] = { "previous", "next" };
        double commandAccuracy = (commandTotal[c] > 0) ? ((double)commandCorrect[c] / commandTotal[c] * 100.0) : 0.0;
        printf("Command '%s' Accuracy: %.2lf%% (%d/%d correct)\n", commandNames[c], commandAccuracy, commandCorrect[c], commandTotal[c]);
    }

    // Step 6: Calculate and print overall accuracy
    double overallAccuracy = (double)correctPredictions / totalTests * 100.0;
    printf("\nOverall Accuracy: %.2lf%% (%d/%d correct)\n", overallAccuracy, correctPredictions, totalTests);
}

// Function to handle live recording for testing
double TestLiveRecording(int command, int utterance, short int* audioSample) {
    // Read the saved data file
    char filePath[100];
    sprintf(filePath, "English/txt/%s/244101021_%s_%d.txt", (command == 0) ? "previous" : "next", (command == 0) ? "previous" : "next", utterance);

    // Step 1: Load file data and compute CI values
    readTestInputFile(filePath);

    // Step 2: Generate observation sequence
    int obsSequence[F];
    generateTestingObservationSequence(C, obsSequence, codebook);

    printf("Observation Sequence for File %d (Utterance %d): ", command, utterance);
    for (int f = 0; f < F; f++) {
        printf("%d ", obsSequence[f]);
    }
    printf("\n");

    // Step 3: Forward algorithm for each command model to determine the prediction
    double maxProb = -DBL_MAX;
    int detectedCommand = -1;

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        double prob = forwardAlgorithm(obsSequence, A_avg[cmd], B_avg[cmd], Pi_avg[cmd]);

        if (prob > maxProb) {
            maxProb = prob;
            detectedCommand = cmd;
        }
    }

    const char* commandNames[COMMANDS] = { "previous", "next" };
    printf("Actual = %s, Predicted = %s\n", commandNames[command], commandNames[detectedCommand]);
    return detectedCommand;  // Return detected command for accuracy calculation
}

// Function to handle live recordings for accuracy
void LiveRecording() {
    int correctCount = 0;
    int totalCount = 10;  // Total number of recordings
    int userCommand;
    short int audioSampleLocal[WAV_LENGTH];

    // Define command names
    const char* commandNames[COMMANDS] = { "previous", "next" };

    _mkdir("English");
    _mkdir("English/wav");
    _mkdir("English/txt");

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        string wav_dir = string("English/wav/") + commandNames[cmd];
        string txt_dir = string("English/txt/") + commandNames[cmd];
        create_directory(wav_dir);
        create_directory(txt_dir);
    }

    printf("Enter a command (0 for 'previous', 1 for 'next'): ");
    scanf("%d", &userCommand);

    if (userCommand < 0 || userCommand >= COMMANDS) {
        printf("Invalid entry! Input 0 for 'previous' or 1 for 'next'.\n");
        return;
    }

    for (int i = 1; i <= totalCount; i++) {  // Perform 40 recordings for accuracy test
        printf("\nRecording %d/%d for command '%s'...\n", i, totalCount, commandNames[userCommand]);
        
        // Start the recording process
        StartRecord(audioSampleLocal);
        
        // Save data to text and WAV files with utterance number
        bool dataSaved = save_data(userCommand, i, audioSampleLocal);
        bool wavSaved = save_to_wav(userCommand, i, audioSampleLocal);
        
        if (dataSaved && wavSaved) {
            printf("Recorded and saved occurrence %d for command '%s'\n", i, commandNames[userCommand]);
        }
        else {
            printf("Failed to save occurrence %d for command '%s'. Continuing to next.\n", i, commandNames[userCommand]);
            continue; // Skip to next recording if saving failed
        }
        
        // Test the live recording and get the prediction
        int predictedCommand = TestLiveRecording(userCommand, i, audioSampleLocal);

        // Compare prediction to actual command
        if (predictedCommand == userCommand) {
            correctCount++;
        }
    }

    // Calculate and print accuracy
    double accuracy = (double)correctCount / totalCount * 100.0;
    printf("\nAccuracy for command '%s' over %d recordings: %.2f%%\n", commandNames[userCommand], totalCount, accuracy);
}

// Main function
int main() {
    // Step 1: Create necessary directories
    const char* commandNames[COMMANDS] = { "previous", "next" };
    _mkdir("English");
    _mkdir("English/wav");
    _mkdir("English/txt");

    for (int cmd = 0; cmd < COMMANDS; cmd++) {
        string wav_dir = string("English/wav/") + commandNames[cmd];
        string txt_dir = string("English/txt/") + commandNames[cmd];
        create_directory(wav_dir);
        create_directory(txt_dir);
    }

    // Step 2: Training Phase
    TrainingCommands();

    // Step 3: Testing Phase
    // Uncomment the following line to perform prerecorded sample testing
    // testCommands();

    // Step 4: Live Recording Phase
    LiveRecording();

    return 0;
}


