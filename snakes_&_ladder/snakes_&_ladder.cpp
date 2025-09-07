#include <SFML/Graphics.hpp>
#include <SFML/Audio.hpp>
#include <iostream>
#include <map>
#include <vector>
#include <cmath>
#include <string>
#include <ctime>
#include <cstdlib>
#include <windows.h>

using namespace std;

#pragma comment(lib, "winmm.lib")

#define FRAME_SIZE 300
#define NORMALIZATION_FACTOR 32768.0
#define S 5    // Number of states
#define N 32   // Number of observation symbols
#define T 85   // Length of each observation sequence

// Global variables
long double A[S][S], B[S][N], pie[S], alpha[T][S];
int obv[T];
int true_labels[30]; // Array to store true labels for observation sequences

short int waveIn[16025 * 3];
int player1Pos = 1, player2Pos = 1; // Players start at position 1
bool isPlayer1Turn = true;
int diceValue = 0;
bool gameWon = false; // Track if the game is won
bool gameStarted = false; // Track if the game has started
string winnerMessage = "";

map<int, int> snakesAndLadders = {
    {2, 38}, {7, 14}, {22, 41}, {71, 92}, {54, 65}, // Ladders
    {16, 6}, {47, 26}, {49, 11}, {99, 11}, {87, 50} // Snakes
};

sf::RenderWindow window(sf::VideoMode(600, 600), "Snake and Ladder Game");

// Draw the board and player pieces
void drawGameBoard() {
    window.clear(sf::Color::White);

    // Increase the square size by 10%
    float squareSize = 55.f * 1.1; // 10% bigger
    sf::RectangleShape rect(sf::Vector2f(squareSize, squareSize));
    int squareNumber = 1;

    for (int row = 9; row >= 0; --row) {
        for (int col = 0; col < 10; ++col) {
            int actualCol = (row % 2 == 0) ? col : 9 - col; // Zigzag logic
            rect.setPosition(actualCol * squareSize, row * squareSize);
            rect.setFillColor(sf::Color(240, 240, 240)); // Default color

            if (snakesAndLadders.count(squareNumber)) {
                if (snakesAndLadders[squareNumber] > squareNumber) {
                    rect.setFillColor(sf::Color(0, 255, 0)); // Ladder
                }
                else {
                    rect.setFillColor(sf::Color(255, 0, 0)); // Snake
                }
            }

            window.draw(rect);

            // Number each square
            sf::Font font;
            if (!font.loadFromFile("arial.ttf")) {
                cerr << "Font file not found!" << endl;
            }
            sf::Text text;
            text.setFont(font);
            text.setString(to_string(squareNumber));
            text.setCharacterSize(12);
            text.setFillColor(sf::Color::Black);
            text.setPosition(rect.getPosition().x + 10.f, rect.getPosition().y + 17.f);
            if (snakesAndLadders.count(squareNumber)) {
                text.setString(to_string(squareNumber) + " -> " + to_string(snakesAndLadders[squareNumber]));
            }
            else {
                text.setString(to_string(squareNumber)); // Show square number only
            }
            window.draw(text);

            squareNumber++;
        }
    }

    // Adjust player piece positions based on the new square size
    auto getPlayerPosition = [squareSize](int pos) {
        int row = 9 - (pos - 1) / 10;
        int col = (row % 2 == 0) ? (pos - 1) % 10 : 9 - (pos - 1) % 10;
        return sf::Vector2f(col * squareSize, row * squareSize);
        };

    sf::CircleShape player1Piece(20.f);
    player1Piece.setFillColor(sf::Color::Red);
    player1Piece.setPosition(getPlayerPosition(player1Pos));
    window.draw(player1Piece);

    sf::CircleShape player2Piece(20.f);
    player2Piece.setFillColor(sf::Color::Blue);
    player2Piece.setPosition(getPlayerPosition(player2Pos));
    window.draw(player2Piece);

    window.display();
}


// Handle player movement based on dice roll and snakes/ladders
void movePlayer(int& playerPos) {
    int nextPos = playerPos + diceValue;

    if (nextPos > 100) {
        cout << "Roll is too high. Try again!" << endl;
        return;
    }

    playerPos = nextPos;

    if (snakesAndLadders.count(playerPos)) {
        cout << "Landed on " << playerPos << "! Moving to " << snakesAndLadders[playerPos] << endl;
        playerPos = snakesAndLadders[playerPos];
    }

    if (playerPos == 100) {
        gameWon = true;
        winnerMessage = isPlayer1Turn ? "Player 1 Wins!" : "Player 2 Wins!";
        cout << winnerMessage << endl;
    }
}

// Audio functions
void RemoveDCShiftAndNormalize(short int data[], int dataSize) {
    long sum = 0;
    for (int i = 0; i < dataSize; i++) {
        sum += data[i];
    }
    short int mean = static_cast<short int>(sum / dataSize);

    for (int i = 0; i < dataSize; i++) {
        data[i] -= mean;
        data[i] = static_cast<short int>(data[i] / NORMALIZATION_FACTOR * 32767);
    }
}

void AnalyzeAudio(short int data[], int dataSize) {
    int frameCount = dataSize / FRAME_SIZE;
    vector<double> energy(frameCount);
    vector<int> zcr_score(frameCount);

    for (int i = 0; i < frameCount; i++) {
        double sum_of_energy = 0;
        int zero_crosses = 0;

        for (int j = 0; j < FRAME_SIZE; j++) {
            int pos = i * FRAME_SIZE + j;
            sum_of_energy += data[pos] * data[pos];
            if (pos > 0 && ((data[pos] > 0 && data[pos - 1] < 0) || (data[pos] < 0 && data[pos - 1] > 0))) {
                zero_crosses++;
            }
        }
        zcr_score[i] = zero_crosses;
        energy[i] = sum_of_energy;
    }

    double avg_energy = 0;
    int avg_zcr_score = 0;

    for (int i = 0; i < frameCount; i++) {
        avg_energy += energy[i];
        avg_zcr_score += zcr_score[i];
    }

    avg_energy /= frameCount;
    avg_zcr_score /= frameCount;
    //cout << avg_zcr_score << endl;
    if (avg_energy > 200000 && avg_zcr_score < 25) {
        cout << "Command not recognized. Try again!" << endl;
    }
    else {
        cout << "Recognized command: ROLL DICE" << endl;
        diceValue = rand() % 6 + 1;
        cout << "Dice rolled: " << diceValue << endl;

        if (isPlayer1Turn) {
            movePlayer(player1Pos);
        }
        else {
            movePlayer(player2Pos);
        }

        if (!gameWon) {
            isPlayer1Turn = !isPlayer1Turn;
            cout << (isPlayer1Turn ? "Player 1's Turn" : "Player 2's Turn") << endl;
        }
    }
}

// Read Observations from file
void read_observations(const char* filename) {
    FILE* fptr = nullptr;

    // Use fopen_s instead of fopen
    if (fopen_s(&fptr, filename, "r") != 0 || !fptr) {
        printf("Error opening file %s\n", filename);
        exit(1);
    }

    for (int i = 0; i < T; i++) {
        if (fscanf_s(fptr, "%d", &obv[i]) != 1) {
            printf("Error reading data at index %d from file %s\n", i, filename);
            fclose(fptr);
            exit(1);
        }
    }

    fclose(fptr);
}

// Load true labels for the sequences (to be customized based on your data)
void load_true_labels(int digit) {
    for (int i = 0; i < 30; i++) {
        true_labels[i] = digit; // Assign the correct label based on digit
    }
}

// Forward Algorithm
long double forward(int digit) {
    for (int i = 0; i < S; i++) {
        alpha[0][i] = pie[i] * B[i][obv[0] - 1]; // Adjust if necessary for 0-based indexing
    }

    for (int t = 1; t < T; t++) {
        for (int j = 0; j < S; j++) {
            alpha[t][j] = 0;
            for (int i = 0; i < S; i++) {
                alpha[t][j] += alpha[t - 1][i] * A[i][j];
            }
            alpha[t][j] *= B[j][obv[t] - 1]; // Adjust if necessary
        }
    }

    long double result = 0;
    for (int i = 0; i < S; i++) {
        result += alpha[T - 1][i];
    }

    return result;
}

void StartRecord() {
    const int NUMPTS = 16025 * 3; // 3 seconds
    HWAVEIN hWaveIn;
    MMRESULT result;
    WAVEFORMATEX pFormat = { 0 };
    pFormat.wFormatTag = WAVE_FORMAT_PCM;
    pFormat.nChannels = 1;
    pFormat.nSamplesPerSec = 16025;
    pFormat.nAvgBytesPerSec = 16025 * 2;
    pFormat.nBlockAlign = 2;
    pFormat.wBitsPerSample = 16;
    pFormat.cbSize = 0;

    result = waveInOpen(&hWaveIn, WAVE_MAPPER, &pFormat, 0L, 0L, CALLBACK_NULL);
    if (result != MMSYSERR_NOERROR) {
        cout << "Failed to open waveform input device." << endl;
        return;
    }

    WAVEHDR WaveInHdr = { 0 };
    WaveInHdr.lpData = (LPSTR)waveIn;
    WaveInHdr.dwBufferLength = NUMPTS * 2;
    WaveInHdr.dwBytesRecorded = 0;
    WaveInHdr.dwUser = 0L;
    WaveInHdr.dwFlags = 0L;
    WaveInHdr.dwLoops = 0L;

    result = waveInPrepareHeader(hWaveIn, &WaveInHdr, sizeof(WAVEHDR));
    if (result != MMSYSERR_NOERROR) {
        cout << "Failed to prepare wave input header." << endl;
        return;
    }

    result = waveInAddBuffer(hWaveIn, &WaveInHdr, sizeof(WAVEHDR));
    if (result != MMSYSERR_NOERROR) {
        cout << "Failed to add buffer." << endl;
        return;
    }

    result = waveInStart(hWaveIn);
    if (result != MMSYSERR_NOERROR) {
        cout << "Failed to start recording." << endl;
        return;
    }

    cout << "Recording... Speak now!" << endl;

    do {
        Sleep(1000); // Sleep while recording
    } while ((WaveInHdr.dwFlags & WHDR_DONE) == 0);

    result = waveInStop(hWaveIn);
    if (result != MMSYSERR_NOERROR) {
        cout << "Failed to stop recording." << endl;
    }

    waveInClose(hWaveIn);

    RemoveDCShiftAndNormalize(waveIn, NUMPTS);
    AnalyzeAudio(waveIn, NUMPTS);
}

int main() {
    cout << "Press Enter to play the game" << endl;
    cout << "Press space to start recording for your turn" << endl;
    cout << "............" << endl << endl;
    srand(static_cast<unsigned int>(time(0)));

    // Game loop
    while (window.isOpen()) {
        sf::Event event;
        while (window.pollEvent(event)) {
            if (event.type == sf::Event::Closed) {
                window.close();
            }

            if (!gameStarted && event.type == sf::Event::KeyPressed && event.key.code == sf::Keyboard::Enter) {
                gameStarted = true;
                cout << "Game Started!" << endl;
                cout << "Player 1's Turn to Roll the Dice" << endl;
            }

            if (gameStarted && event.type == sf::Event::KeyPressed && event.key.code == sf::Keyboard::Space) {
                if (!gameWon) {
                    StartRecord();
                }
            }
        }

        drawGameBoard();
    }

    return 0;
}