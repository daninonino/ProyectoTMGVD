#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <algorithm>
#include <functional>
#include <chrono>
#include <map>
#include <set>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <random>

using namespace std;

//ESTRUCTURAS DE LOGGING
struct DetectionStats {
    int total_detecciones = 0;
    int confirmaciones_spriss = 0;
    int solo_cms = 0;
    int colonizaciones = 0;
    int brotes = 0;
    int extinciones = 0;
    
    void reset() {
        total_detecciones = 0;
        confirmaciones_spriss = 0;
        solo_cms = 0;
        colonizaciones = 0;
        brotes = 0;
        extinciones = 0;
    }
};

struct ExperimentConfig {
    double ventana_duracion;
    double sampling_rate;
    int cms_width;
    int cms_depth;
    string nombre;
    
    ExperimentConfig(double v, double s, int w, int d, string n)
        : ventana_duracion(v), sampling_rate(s), cms_width(w), cms_depth(d), nombre(n) {}
};

//Count-Min Sketch
class CountMinSketchStandard {
private:
    int width;
    int depth;
    vector<vector<int>> table;
    
    size_t hash_function(const string& key, int seed) const {
        hash<string> hasher;
        return (hasher(key) + seed * 2654435761U) % width;
    }

public:
    CountMinSketchStandard(int w, int d) : width(w), depth(d) {
        table.resize(depth, vector<int>(width, 0));
    }
    
    void clear() {
        for(auto& row : table) {
            fill(row.begin(), row.end(), 0);
        }
    }
    
    void insert(const string& key) {
        for (int i = 0; i < depth; i++) {
            size_t pos = hash_function(key, i);
            table[i][pos]++;
        }
    }
    
    int query(const string& key) const {
        int min_val = 2147483647;
        for (int i = 0; i < depth; i++) {
            size_t pos = hash_function(key, i);
            min_val = min(min_val, table[i][pos]);
        }
        return min_val;
    }
};

//Count-Min Sketch
class CountMinSketchDecay {
private:
    int width;
    int depth;
    double decay_factor; 
    
    vector<vector<double>> table;
    vector<vector<double>> last_update_time;
    
    size_t hash_function(const string& key, int seed) const {
        hash<string> hasher;
        return (hasher(key) + seed * 2654435761U) % width;
    }
    
    double compute_decay(double time_diff) const {
        return exp(-decay_factor * time_diff);
    }

public:
    CountMinSketchDecay(int w, int d, double lambda) 
        : width(w), depth(d), decay_factor(lambda) {
        table.resize(depth, vector<double>(width, 0.0));
        last_update_time.resize(depth, vector<double>(width, 0.0));
    }
    
    void insert(const string& kmer, double timestamp) {
        for (int i = 0; i < depth; i++) {
            size_t pos = hash_function(kmer, i);
            double time_diff = timestamp - last_update_time[i][pos];
            if (time_diff > 0) {
                double decay = compute_decay(time_diff);
                table[i][pos] = table[i][pos] * decay + 1.0;
            } else {
                table[i][pos] += 1.0;
            }
            last_update_time[i][pos] = timestamp;
        }
    }
    
    double query(const string& kmer, double current_timestamp) const {
        double min_estimate = 1e9;
        for (int i = 0; i < depth; i++) {
            size_t pos = hash_function(kmer, i);
            double time_diff = current_timestamp - last_update_time[i][pos];
            double estimate = table[i][pos] * compute_decay(time_diff);
            min_estimate = min(min_estimate, estimate);
        }
        return min_estimate;
    }
};

//SPRISS
class SprissFixed {
private:
    map<string, int> T_k;      
    map<string, int> R_k;      
    double sampling_rate;
    int m_bags;
    
    mt19937 rng;
    uniform_real_distribution<double> dist;
    
    bool current_read_selected;
    map<string, int> kmers_in_current_read; 

public:
    SprissFixed(double rate, int m = 2048) 
        : sampling_rate(rate), m_bags(m), dist(0.0, 1.0) {
        rng.seed(chrono::steady_clock::now().time_since_epoch().count());
        current_read_selected = false;
    }

    void begin_read() {
        kmers_in_current_read.clear();
        current_read_selected = (dist(rng) < sampling_rate);
    }
    
    void add_kmer(const string& kmer) {
        if (current_read_selected) {
            kmers_in_current_read[kmer]++;  
        }
    }
    
    void end_read() {
        if (current_read_selected) {
            for (const auto& [kmer, occurrences] : kmers_in_current_read) {
                T_k[kmer] += occurrences;  
                R_k[kmer] += 1;            
            }
        }
    }
    
    void clear() {
        T_k.clear();
        R_k.clear();
        current_read_selected = false;
        kmers_in_current_read.clear();
    }

    double query_unbiased_count(const string& key) const {
        auto it = T_k.find(key);
        if (it != T_k.end()) {
            return (double)it->second / sampling_rate;
        }
        return 0.0;
    }

    size_t get_total_tracked_kmers() const {
        return T_k.size();
    }
};

//Sistema de Ventanas
class SistemaVentanas {
private:
    double ventana_duracion;
    double lambda;
    
    CountMinSketchDecay cms_global;
    CountMinSketchStandard cms_local;
    SprissFixed spriss_local;
    
    map<string, int> top_k_candidates;
    const size_t MAX_TOP_K = 200; // aumentado para dataset mas grande
    vector<string> top_kmers_ventana_anterior;
    double ventana_actual_inicio;
    DetectionStats* stats_ptr;
    bool verbose_output;
    int ventana_numero;

public:
    SistemaVentanas(double duracion, int w, int d, double lam, double sampling_rate, 
                    DetectionStats* stats = nullptr, bool verbose = false)
        : ventana_duracion(duracion), 
          lambda(lam),
          cms_global(w, d, lam),
          cms_local(w, d),
          spriss_local(sampling_rate, 2048),
          ventana_actual_inicio(0.0),
          stats_ptr(stats),
          verbose_output(verbose),
          ventana_numero(0) {}

    void notificar_nuevo_read() {
        spriss_local.begin_read();
    }
    
    void procesar_muestra(const string& kmer, double timestamp) {
        if (ventana_actual_inicio == 0.0) {
            ventana_actual_inicio = timestamp;
        }
        
        cms_global.insert(kmer, timestamp);
        cms_local.insert(kmer);
        spriss_local.add_kmer(kmer);
        
        int count_est = cms_local.query(kmer);
        
        if (top_k_candidates.count(kmer)) {
            top_k_candidates[kmer] = count_est;
        } else if (top_k_candidates.size() < MAX_TOP_K) {
            top_k_candidates[kmer] = count_est;
        } else {
            auto min_el = min_element(
                top_k_candidates.begin(), 
                top_k_candidates.end(),
                [](const auto& l, const auto& r) { 
                    return l.second < r.second; 
                }
            );
            
            if (count_est > min_el->second) {
                top_k_candidates.erase(min_el);
                top_k_candidates[kmer] = count_est;
            }
        }
    }
    
    void verificar_cierre_ventana(double timestamp) {
        if (timestamp - ventana_actual_inicio >= ventana_duracion) {
            cerrar_ventana(timestamp);
        }
    }
    
    void finalizar_read() {
        spriss_local.end_read();
    }
    
    void cerrar_ventana(double timestamp) {
        ventana_numero++;
        
        if (verbose_output) {
            cout << "\n=== VENTANA #" << ventana_numero << " [" 
                 << fixed << setprecision(1)
                 << ventana_actual_inicio << " - " << timestamp << "] ===" << endl;
        }
        
        detectar_anomalias(timestamp);
        
        top_kmers_ventana_anterior.clear();
        for(auto const& [key, val] : top_k_candidates) {
            top_kmers_ventana_anterior.push_back(key);
        }
        
        cms_local.clear();
        spriss_local.clear();
        top_k_candidates.clear();
        ventana_actual_inicio = timestamp;
    }
    
    void detectar_anomalias(double timestamp) {
        if (verbose_output) {
            cout << setw(15) << "K-MER" 
                 << " | " << setw(7) << "CMS" 
                 << " | " << setw(7) << "SPRISS" 
                 << " | " << setw(8) << "BASE(Hz)"
                 << " | " << setw(6) << "Ratio"
                 << " | DIAGNÓSTICO" << endl;
            cout << string(100, '-') << endl;
        }

        for (const auto& [kmer, count_local_cms] : top_k_candidates) {
            double hz_local_cms = (double)count_local_cms / ventana_duracion;
            double hz_global = cms_global.query(kmer, timestamp) * lambda;
            double baseline_display = hz_global;
            
            if (hz_global < 0.1) hz_global = 0.1;
            
            double count_local_spriss = spriss_local.query_unbiased_count(kmer);
            double hz_local_spriss = count_local_spriss / ventana_duracion;
            double ratio = hz_local_cms / hz_global;
            
            //COLONIZACIÓN
            if (baseline_display <= 0.5 && count_local_cms > 10 && ratio > 2.0) {
                bool confirmado = (hz_local_spriss > 0);
                if (stats_ptr) {
                    stats_ptr->total_detecciones++;
                    stats_ptr->colonizaciones++;
                    if (confirmado) stats_ptr->confirmaciones_spriss++;
                    else stats_ptr->solo_cms++;
                }
                if (verbose_output) {
                    print_row(kmer, count_local_cms, (int)count_local_spriss, 
                             baseline_display, ratio, " COLONIZACIÓN", confirmado);
                }
            }
            //BROTE
            else if (ratio > 2.5 && count_local_cms > 5) {
                bool confirmado = (hz_local_spriss > (hz_global * 1.5));
                if (stats_ptr) {
                    stats_ptr->total_detecciones++;
                    stats_ptr->brotes++;
                    if (confirmado) stats_ptr->confirmaciones_spriss++;
                    else stats_ptr->solo_cms++;
                }
                if (verbose_output) {
                    print_row(kmer, count_local_cms, (int)count_local_spriss, 
                             baseline_display, ratio, " BROTE", confirmado);
                }
            }
        }

        //EXTINCIONES
        for (const string& kmer : top_kmers_ventana_anterior) {
            int count_local_cms = cms_local.query(kmer);
            double hz_local = (double)count_local_cms / ventana_duracion;
            double hz_global = cms_global.query(kmer, timestamp) * lambda;
            
            if (hz_global > 2.0) { 
                double ratio = hz_local / hz_global;
                
                if (ratio < 0.2) {
                    double count_spriss = spriss_local.query_unbiased_count(kmer);
                    bool confirmado = (count_spriss == 0);
                    
                    if (stats_ptr) {
                        stats_ptr->total_detecciones++;
                        stats_ptr->extinciones++;
                        if (confirmado) stats_ptr->confirmaciones_spriss++;
                        else stats_ptr->solo_cms++;
                    }
                    if (verbose_output) {
                        print_row(kmer, count_local_cms, (int)count_spriss, 
                                 hz_global, ratio, " EXTINCIÓN", confirmado);
                    }
                }
            }
        }
        
        if (verbose_output) {
            if (stats_ptr && stats_ptr->total_detecciones == 0) {
                cout << " Sin anomalías significativas." << endl;
            }
            cout << string(100, '-') << endl;
        }
    }
    
    void print_row(const string& kmer, int cms, int spriss, double baseline, 
                   double ratio, string tipo, bool spriss_confirma) {
        cout << kmer.substr(0, 12) << "..." 
             << " | " << setw(7) << cms 
             << " | " << setw(7) << spriss 
             << " | " << setw(8) << fixed << setprecision(2) << baseline
             << " | " << setw(5) << setprecision(1) << ratio << "x"
             << " | " << tipo;
        
        if (spriss_confirma) {
            cout << " (Confirmado)";
        } else {
            if (spriss == 0) cout << " (Solo CMS)";
            else cout << " (Dif. Magnitud)";
        }
        cout << endl;
    }
};

//File Streamer
class FileStreamer {
private:
    string filename;
    ifstream file;
    int k_size;
    
public:
    FileStreamer(string fname, int k) : filename(fname), k_size(k) {
        file.open(filename);
        if (!file.is_open()) {
            cerr << "Error: No se pudo abrir " << filename << endl;
            exit(1);
        }
    }
    
    void run(SistemaVentanas& sistema, bool show_progress = true) {
        string linea;
        double timestamp_simulado = 0.0;
        long long contador_kmers = 0;
        vector<string> current_sequence_lines;
        string current_sequence_name;
        
        if (show_progress) {
            cout << "  Procesando..." << flush;
        }
        
        while (getline(file, linea)) {
            if (linea.empty()) continue;
            if (linea[0] == '>') {
                if (!current_sequence_lines.empty()) {
                    process_complete_sequence(sistema, current_sequence_lines, 
                                             current_sequence_name, timestamp_simulado, 
                                             contador_kmers, show_progress);
                    current_sequence_lines.clear();
                }
                current_sequence_name = linea.substr(1, 50);
            } else {
                current_sequence_lines.push_back(linea);
            }
        }
        if (!current_sequence_lines.empty()) {
            process_complete_sequence(sistema, current_sequence_lines, 
                                     current_sequence_name, timestamp_simulado, 
                                     contador_kmers, show_progress);
        }
        
        sistema.cerrar_ventana(timestamp_simulado + 100.0);
        
        if (show_progress) {
            cout << "  [" << contador_kmers << " k-mers procesados]" << endl;
        }
    }
    
    ~FileStreamer() { if (file.is_open()) file.close(); }

private:
    void process_complete_sequence(SistemaVentanas& sistema, const vector<string>& lines, 
                                   const string& seq_name, double& timestamp, 
                                   long long& counter, bool show_progress) {
        string full_sequence;
        for (const auto& line : lines) full_sequence += line;
        
        sistema.notificar_nuevo_read();
        
        if (full_sequence.length() >= (size_t)k_size) {
            for (size_t i = 0; i <= full_sequence.length() - k_size; i++) {
                string kmer = full_sequence.substr(i, k_size);
                sistema.procesar_muestra(kmer, timestamp);
                timestamp += 0.001;
                counter++;
                
                if (show_progress && counter % 100000 == 0) {
                    cout << "\r  Procesando... [" << counter/1000 << "K k-mers]" << flush;
                }
            }
        }
        sistema.finalizar_read();
        sistema.verificar_cierre_ventana(timestamp);
    }
};

//EXPERIMENTACION
void run_experiment(const ExperimentConfig& config, const string& dataset_file, 
                   ofstream& results_csv) {
    cout << "\n Experimento: " << config.nombre << endl;
    cout << "  Ventana: " << config.ventana_duracion << "s | "
         << "Sampling: " << (config.sampling_rate * 100) << "% | "
         << "CMS: " << config.cms_width << "x" << config.cms_depth << endl;
    
    DetectionStats stats;
    auto start_time = chrono::high_resolution_clock::now();
    
    SistemaVentanas sistema(
        config.ventana_duracion,
        config.cms_width,
        config.cms_depth,
        0.5,
        config.sampling_rate,
        &stats,
        false 
    );
    
    FileStreamer streamer(dataset_file, 31);
    streamer.run(sistema, true);
    
    auto end_time = chrono::high_resolution_clock::now();
    auto duration = chrono::duration_cast<chrono::milliseconds>(end_time - start_time);
    
    double tasa_confirmacion = stats.total_detecciones > 0 ? 
        (double)stats.confirmaciones_spriss / stats.total_detecciones * 100.0 : 0.0;
    
    //Escribir al CSV
    results_csv << config.nombre << ","
                << config.ventana_duracion << ","
                << config.sampling_rate << ","
                << config.cms_width << ","
                << config.cms_depth << ","
                << stats.total_detecciones << ","
                << stats.confirmaciones_spriss << ","
                << stats.solo_cms << ","
                << stats.colonizaciones << ","
                << stats.brotes << ","
                << stats.extinciones << ","
                << tasa_confirmacion << ","
                << duration.count() << "\n";
    
    cout << "   Detecciones: " << stats.total_detecciones 
         << " | Confirmadas: " << stats.confirmaciones_spriss 
         << " (" << fixed << setprecision(1) << tasa_confirmacion << "%)"
         << " | Tiempo: " << duration.count() << "ms" << endl;
}




int main() {
    cout << "╔══════════════════════════════════════════════════════════════╗" << endl;
    cout << "║  SISTEMA DE EXPERIMENTACIÓN AUTOMATIZADA                    ║" << endl;
    cout << "║  Detección de Anomalías: CMS + SPRISS                       ║" << endl;
    cout << "╚══════════════════════════════════════════════════════════════╝" << endl;
    
    string dataset_file = "dataset_experimento.fa";
    // DEFINIR EXPERIMENTOS
    vector<ExperimentConfig> experimentos;
    
    cout << "\n Generando experimentos: Sampling Rate..." << endl;
    // 3 valores representativos (bajo, medio, alto)
    for (double rate : {0.10, 0.50, 0.80}) {
        experimentos.push_back(ExperimentConfig(
            50.0, rate, 5000, 10,
            "sampling_" + to_string((int)(rate*100)) + "pct"
        ));
    }
    
    cout << "\n Total de experimentos a ejecutar: " << experimentos.size() << endl;
    
    //CREAR ARCHIVO CSV DE RESULTADOS
    ofstream results_csv("resultados_experimentos.csv");
    results_csv << "experimento,ventana_duracion,sampling_rate,cms_width,cms_depth,"
                << "total_detecciones,confirmaciones_spriss,solo_cms,"
                << "colonizaciones,brotes,extinciones,"
                << "tasa_confirmacion_pct,tiempo_ms\n";
    
    //EJECUTAR TODOS LOS EXPERIMENTOS
    auto start_total = chrono::high_resolution_clock::now();
    
    for (size_t i = 0; i < experimentos.size(); i++) {
        cout << "\n[" << (i+1) << "/" << experimentos.size() << "]";
        run_experiment(experimentos[i], dataset_file, results_csv);
    }
    
    results_csv.close();
    
    auto end_total = chrono::high_resolution_clock::now();
    auto duration_total = chrono::duration_cast<chrono::seconds>(end_total - start_total);
    
    cout << "\n╔══════════════════════════════════════════════════════════════╗" << endl;
    cout << "║  EXPERIMENTACIÓN COMPLETADA                                 ║" << endl;
    cout << "╚══════════════════════════════════════════════════════════════╝" << endl;
    cout << "\n Experimentos ejecutados: " << experimentos.size() << endl;
    cout << " Tiempo total: " << duration_total.count() << " segundos" << endl;
    cout << " Resultados guardados en: resultados_experimentos.csv" << endl;
    
    return 0;
}