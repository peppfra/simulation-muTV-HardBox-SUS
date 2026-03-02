#include <iostream>
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>
#include <boost/math/distributions/chi_squared.hpp> //for chi_sq
#define YES 1

struct ResidualData {
    std::vector<double> phi;
    std::vector<double> residuo_std;
    std::vector<double> mean;
    std::vector<double> expected;
    std::vector<double> sigma;
};

ResidualData generate_residui_from_file(std::string input_filename) {
    std::ifstream infile(input_filename);
    std::ofstream outfile("residui_data.dat");
    
    if (!infile.is_open() || !outfile.is_open()) {
        std::cerr << "Errore nell'apertura dei file." << std::endl;
        return ResidualData(); // Ritorna un oggetto vuoto in caso di errore
    }

    std::vector<double> v_phi, v_residuo_std, v_mean, v_expected, v_sigma;

    // Parametri estratti dal tuo header
    #if YES
    double v_HB = 24.0;
    double v_excl_theo = 328.0;
    #endif
    std::string line;
    outfile << std::scientific << std::setprecision(8);
    outfile << "phi residuo_std mean_P expected_P std_P\n"; // Intestazione del file di output

    while (std::getline(infile, line)) {
        // Salta le linee di commento che iniziano con #
        if (line.empty() || line[0] == '#') continue;

        std::stringstream ss(line);
        double N, phi, P_mean, P_std;
        // Legge le colonne: N, phi, Beta*P_mean, Beta*P_std
        if (ss >> N >> phi >> P_mean >> P_std) {
            
            // Formula richiesta: P_teo = (phi / v_HB) * (1.0 + (phi / v_HB) * (v_excl_theo / 2.0))
            double expected = (phi / v_HB) * (1.0 + (phi / v_HB) * (v_excl_theo / 2.0));
            
            // Calcolo residuo normalizzato
            double residuo_std = (P_mean - expected) / P_std;

            // Scrittura file nel formato per Python: 
            // phi | residuo_std | mean | expected | sigma
            outfile << phi << " " << residuo_std << " " << P_mean << " " 
                    << expected << " " << P_std << "\n";

            v_phi.push_back(phi);
            v_mean.push_back(P_mean);
            v_sigma.push_back(P_std);
            v_expected.push_back(expected);
            v_residuo_std.push_back(residuo_std);
        }
    }

    infile.close();
    outfile.close();
    ResidualData data;
    data.phi = v_phi;
    data.residuo_std = v_residuo_std;
    data.mean = v_mean;
    data.expected = v_expected;
    data.sigma = v_sigma;
    return data;
    std::cout << "File 'residui_data.dat' generato con successo." << std::endl;
}


int main() {
    // Sostituisci "dati_input.txt" con il nome del tuo file di dati reale
    ResidualData data = generate_residui_from_file("pressure.dat");
    std::vector<double> residuo_std = data.residuo_std;
    double chi2=0.0;
    int n = 18;//residuo_std.size();
    for(int i=0; i<n; i++){
      chi2 += residuo_std[i] * residuo_std[i]; // (mean[i] - expected[i]) / sigma[i])^2
    }

    // Gradi di libertà (DOF). Se la curva teorica è fissa (non fittata sui dati), DOF = n
    double dof = static_cast<double>(n);
      
    // Calcolo del P-value con Boost
    boost::math::chi_squared dist(dof);
    double p_value = boost::math::cdf(boost::math::complement(dist, chi2));
      
    std::cout << "Chi2: " << chi2 << " | DOF: " << dof << std::endl;
    std::cout << "P-value: " << std::scientific << p_value << std::endl;
      
    if (p_value < 0.05) {
        std::cout << "Esito: Modello NON compatibile " << std::endl;
    } else {
        std::cout << "Esito: Modello COMPATIBILE" << std::endl;
    }


    return 0;
}