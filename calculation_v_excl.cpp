#include "./sim_muTV_HB.hpp"
#include "./params.hpp"
#include "pvector.hpp"
#include <iostream>
#include <iomanip>

int main(){
    simpars<double> pars;
    mcsim_SUS_HB<double, particleHB<double>> mc;
    auto v_excl=mc.calculate_v_excl(pars.axes);
    std::cout << "V_excl sperimentale:\n";
    std::cout << v_excl.mean[0] << " +- " << v_excl.std[0] << std::endl;
    double a=pars.axes(0);
    double b=pars.axes(1);
    double c=pars.axes(2);

    std::cout << "V_excl teorico:\n";
    double v_excl_theo=16*a*b*c + 8*(a*b + a*c + b*c)*(a + b + c) ;
    std::cout << v_excl_theo << std::endl;
    double Z=std::abs(v_excl.mean[0]-v_excl_theo)/v_excl.std[0];

    std::cout << "Z = " << Z << std::endl;

    return 0;
}