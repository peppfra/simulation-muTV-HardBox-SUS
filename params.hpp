#ifndef _PARAMS_
#define _PARAMS_
#include "./pvector.hpp"
#include <fstream>
#include<cmath>

template<typename ntype>
class simpars
{
public:
  long int maxadjstps, eqstps, adjstps, save_snapshot;
  long int savemeasure, outstps, totsteps; // savemeasure=steps at which save measures, totsteps = simulations steps, outstps steps print something on current simulation status
  int seed; // -1 means random
  double deltra; // parameter of MC moves
  
  pvector<double, 3> axes; //semiassi delle HB
  double v_HB; // volume of HB particle
  double v_excl_mean, v_excl_std, v_excl_theo; //excluded volume of virial expansion
  double phi_min, phi_max; //porzione di volume sul totale occupato dalle particelle HB
  int totN, N_min; // numero max di particelle
  int totbin; //numero di bin in cui dividere la dinamica
  int Nsnapshot; // N at which save snapshot for snapshot film
  int N_single_snapshot, bin_single_snapshot, t_single_snapshot; //parametri del singolo snapshot
  double V; //volume
  pvector<double, 3> L; // dimensioni del volume
  double zV, N_move_prob, Dtheta_max; //parametri delle mosse SUS e rotazionali
  simpars()
    {
      std::ifstream ri;
      
      seed=0;

      totsteps =100; //20000
      maxadjstps = totsteps; //5000
      adjstps = maxadjstps/100;
      //eqstps=200;
      
      totbin=2;
      
      totN=pow(4,3); // deve essere un cubo perfetto per inizializzare la configurazione a reticolo
      
      Nsnapshot=totN;
      save_snapshot = totsteps/5; //1000
      
      N_single_snapshot=totN; //parametri del singolo snapshot
      bin_single_snapshot=totbin;
      t_single_snapshot=totsteps;

      axes={3,1,1};
      v_HB=2*axes(0)*2*axes(1)*2*axes(2); // volume of HB particle
      phi_min=0.01;
      phi_max=0.1;
      V=totN*v_HB/phi_max; //a Nmin ho phi_min, fissato V
      N_min=V/v_HB*phi_min; //a V fissato, ho phi_min a Nmin, deve essere abbastanza grande da valere il limite termodinamico
      
      L(0)=cbrt(V*axes(0)*axes(0)/(axes(1)*axes(2))); // initial volume dimensions:
      L(1)=L(0)*axes(1)/axes(0);                      // La*Lb*Lc=V; La/Lb=a/b, La/Lc=a/c; V=La^3*(b/a)*(c/a) => La=cbrt(V*(a/b)*(a/c))
      L(2)=L(0)*axes(2)/axes(0);
      
      zV=100; //totN/2;
      
      deltra = 0.05; //percentuale della dimensione lineare esclusa efficace che posso percorrere al max in una mossa traslazionale
      Dtheta_max=M_PI/20.0; //massimo angolo di rotazione in radianti, qui 9 gradi
      N_move_prob = 0.1; //probabilità di fare move N invece di muovere una particella

      v_excl_mean=327.913;
      v_excl_std=0.0804153;
      int a=axes(0), b=axes(1), c=axes(2);
      v_excl_theo=16*a*b*c + 8*(a*b + a*c + b*c)*(a + b + c);
    }
};
#endif
