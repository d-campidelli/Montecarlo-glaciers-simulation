#include <iostream>
#include <vector>
#include <cmath>
#include <random>
#include <chrono>

using namespace std;

// Costanti fisiche
const double densita_ghiaccio = 917;  // kg/m^3
const double densita_acqua = 1000;    // kg/m^3
const double superficie_oceani = 3.618e14; // m^2
const double T_ref = 13.8; // Temperatura media globale di riferimento

// Struttura per rappresentare una macroregione glaciale
struct Ghiacciaio {
    string nome;
    double area;
    double altezza;
    double percentuale_mare;
};

// Funzione per calcolare l'anomalia della temperatura
double calcola_anomalia_temperatura(int anno) {
    return 9.315e-5 * pow(anno, 2) - 0.3555 * anno + 338.88;
}

// Funzione per calcolare la temperatura globale
double calcola_temperatura(int anno) {
    return T_ref + calcola_anomalia_temperatura(anno);
}

// Funzione per calcolare il bilancio di massa
double calcola_bilancio_massa(double temperatura) {
    return -0.760 * temperatura + 10.14;
}

//-5.0 * temperatura + 56.3

// Funzione per generare un valore casuale in un intervallo
double genera_casuale(double min, double max, mt19937& gen) {
    uniform_real_distribution<double> dis(min, max);
    return dis(gen);
}

// Funzione per eseguire una singola simulazione
double esegui_simulazione(std::mt19937& gen) {
    vector<Ghiacciaio> ghiacciai = {
        {"Alpi europee", genera_casuale(2500e6, 3500e6, gen), genera_casuale(80, 120, gen), 0.4},
        {"Groenlandia", genera_casuale(1.6e12, 1.8e12, gen), genera_casuale(1800, 2200, gen), 0.9},
        {"Antartide costiero", genera_casuale(1.2e12, 1.4e12, gen), genera_casuale(1600, 2000, gen), 1.0},
        {"Alaska", genera_casuale(80000e6, 90000e6, gen), genera_casuale(1400, 1600, gen), 0.7},
        {"Canada", genera_casuale(190000e6, 210000e6, gen), genera_casuale(1100, 1300, gen), 0.8},
        {"Himalaya", genera_casuale(90000e6, 110000e6, gen), genera_casuale(1400, 1600, gen), 0.6},
        {"Patagonia", genera_casuale(16000e6, 20000e6, gen), genera_casuale(1300, 1500, gen), 0.7},
        {"Scandinavia", genera_casuale(4500e6, 5500e6, gen), genera_casuale(700, 900, gen), 0.5},
        {"Islanda", genera_casuale(10000e6, 12000e6, gen), genera_casuale(800, 1000, gen), 0.6},
        {"Nuova Zelanda", genera_casuale(1000e6, 1300e6, gen), genera_casuale(700, 800, gen), 0.4},
        {"Tibet-Qinghai", genera_casuale(80000e6, 90000e6, gen), genera_casuale(1300, 1500, gen), 0.6},
        {"Antartide interno", genera_casuale(7.9e12, 8.3e12, gen), genera_casuale(2400, 2600, gen), 1.0}
    };

    double acqua_totale_mare_2100 = 0;

    // Simulazione dal 2020 al 2100
    for (int anno = 2020; anno <= 2100; anno++) {
        double temperatura = calcola_temperatura(anno); // Calcola la temperatura globale per l'anno corrente

        for (auto& ghiacciaio : ghiacciai) {
            double bilancio = calcola_bilancio_massa(temperatura) * ghiacciaio.area; // Calcola il bilancio di massa moltiplicato per l'area
            double massa_persa = bilancio * densita_ghiaccio; // Converti il volume di ghiaccio perso in massa
            double acqua_in_mare = -massa_persa * ghiacciaio.percentuale_mare / densita_acqua; // Converti la massa persa in volume d'acqua che finisce negli oceani

            //if (anno == 2100) {
                acqua_totale_mare_2100 += acqua_in_mare;
            //}
        }
    }
    return acqua_totale_mare_2100 / superficie_oceani;
}

int main() {
    //Inizializzazione del generatore di numeri casuali con un seed variabile
    unsigned seed = chrono::steady_clock::now().time_since_epoch().count();
    mt19937 gen(seed);

    int N;
    cout << "Inserire il numero di simulazioni da eseguire: ";
    cin >> N;

    double somma_innalzamenti = 0.0;
    for (int i = 0; i < N; i++) {
        double risultato = esegui_simulazione(gen);
        somma_innalzamenti += risultato;
        cout << "Simulazione " << (i+1) << " - Innalzamento: " << risultato << " metri" << std::endl;
    }

    double media_innalzamenti = somma_innalzamenti / N;
    cout << "-----------------------------------------------\n[Scenario RCP6.0]\nMedia dell'innalzamento del livello del mare dopo " << N << " simulazioni: " << media_innalzamenti << " metri" << std::endl;

    //Controllo con stime IPCC -> https://www.ipcc.ch/srocc/chapter/chapter-4-sea-level-rise-and-implications-for-low-lying-islands-coasts-and-communities/
    if(media_innalzamenti > 1.0 || media_innalzamenti < 0.30){
        cout << "Il valaore trovato non rientra nelle previsioni IPCC.";
    }
    else{
        cout << "IL valore trovato rientra nelle previsioni IPCC.";
        };

    return 0;
}
