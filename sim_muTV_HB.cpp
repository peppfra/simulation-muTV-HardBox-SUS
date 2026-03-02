#include "./sim_muTV_HB.hpp"
#include "./params.hpp"
#include <iostream>
#include <iomanip>

int main(){
    
    simpars<double> pars;
    
    std::cout << "Simulation parameters:\n";
    std::cout << "  totN (max particles) = " << pars.totN << "\n";
    std::cout << "  totsteps = " << pars.totsteps << "\n";
    std::cout << "  totbin = " << pars.totbin << "\n";
    std::cout << "  V (box volume) = " << pars.V << "\n";
    std::cout << "  L (box dimensions) = " << pars.L << "\n";
    std::cout << "  axes (particle semi-axes) = " << pars.axes << "\n";
    std::cout << "  v_HB (particle volume) = " << pars.v_HB << "\n";
    std::cout << "  Nsnapshot = " << pars.Nsnapshot << "\n";
    std::cout << "\n";

    mcsim_SUS_HB<double, particleHB<double>> mc;
    
    std::cout << "Initializing RNG with seed=0...\n";
    mc.init_rng(0);
    
    std::cout << "Running simulation...\n";
    mc.run();
    
    std::cout << "\n=== W counters (raw, first 5 N, first 3 bins) ===\n";
    auto W_raw = mc.getW_raw();
    std::cout << "Size of W: " << W_raw.size() << " x " << (W_raw.size() > 0 ? W_raw[0].size() : 0) << " (N x totbin)\n";
    for(int i=0; i < (int)W_raw.size(); i++){
      std::cout << "  N=" << (i+1) << ":\n";
      for(int b=0; b < (int)W_raw[i].size() && b < 3; b++){
        std::cout << "    bin[" << b << "]: W[" << i << "](0)=" << std::setw(10) << W_raw[i][b](0) 
                  << "  W[" << i << "](1)=" << std::setw(10) << W_raw[i][b](1);
        if(W_raw[i][b](0) > 0){
          double ratio = (double)W_raw[i][b](1) / W_raw[i][b](0);
          std::cout << "  ratio=" << std::scientific << ratio;
        }
        std::cout << "\n";
      }
    }
    
    mc.calculate_W(); //calcolo W_ratio e W_prob
    
    // Calculate and plot pressure with error bars
    std::cout << "\nGenerating pressure analysis with error bars...\n";
    mc.print_compare_P("pressure.dat", "plot_pressure.py");

    #if WPROB
    //Calculate and plot W
    std::cout << "\nGenerating W analysis...\n";
    mc.print_W_prob("W_prob.dat", "plot_W_prob.py");
    #endif

    mc.save_all_W_data();

    #if FILM
    std::cout << "\nGenerating snapshot film with Pyvista...\n";
    std::string comando = "python3 visualizer_hb_film.py"; 
    int returnCode = std::system(comando.c_str());
    if (returnCode == 0) {
        std::cout << "[C++] Video generated successfully!" << std::endl;
    } else {
        std::cerr << "[C++] Error: " << returnCode << std::endl;
    }
    #endif

    return 0;
}