#ifndef _SIMCLASS_
#define _SIMCLASS_
#define WPROB 1 //se WPROB=1, calcolo i W_prob, altrimenti no
#define FILM 1 //se FILM=1, faccio il film, altrimenti no

#include <vector>
#include <string>
#include <fstream>
#include "./params.hpp"
#include "./particle.hpp"
#include "./randnumgen.hpp"
#include <iomanip> // for setprecision()
#include <filesystem> // Richiede C++17
#include <chrono> // for timing
#include <cmath> // for cbrt() e log()
#include <boost/math/distributions/chi_squared.hpp> //for chi_sq

template<typename ntype, typename particle_type>
class sim
{
  using simp = simpars<ntype>;
protected:
  simp pars;  // parametri per composizione
  std::vector<particle_type> parts;

  void pbc(int i) 
    {
      // Apply PBC: keep each coordinate in [0, L(j))
      for(int j = 0; j < 3; j++) {
        parts[i].r(j) = parts[i].r(j) - pars.L(j) * std::floor(parts[i].r(j) / pars.L(j));
      }
    } 
 
public:
 
  void init_rng(int n) 
    {
      if (n < 0)
        rng.rseed();
      else
        rng.seed(n);
    }

  void run(void) 
    {
      // intentionally void
    }; 
};

template<typename ntype, typename particle_type>
class mcsim_SUS_HB: public sim<ntype, particle_type> 
{
  // for calc_acceptance_and_adjust: total trial moves and accepted ones
  // for calculating acceptance rates.
  using bc=sim<ntype, particle_type>;
  using bc::init_rng;
  using bc::parts, bc::pars, bc::pbc;
  
  // counters used to calculate acceptance rates
  long int tot_tra, tra_rej, tot_rot, rot_rej, 
           tot_N_plus_add, tot_N_plus_rem, tot_N_minus_add, tot_N_minus_rem,
           N_plus_add_rej, N_plus_rem_rej, N_minus_add_rej, N_minus_rem_rej;
  int i_jump; //i_jump è l'indice della particella da saltare in caso di move N-- (togliere una particella)
  int N;
  double execution_time_seconds; // tempo di esecuzione della simulazione
  #if WPROB //se voglio calcolare e stampare i W_prob, cosa che non serve di base perché utilizzo solo i rapporti per calcolare la pressione
  std::vector<std::vector<ntype>> W_prob; // [totN+1][totbin]
  #endif
  std::vector<std::vector<ntype>> W_ratio; // matrice [totN][totbin]


  void alpha_trasl(int i){
      // displacement pars.deltra*L_access
      // move particle i by using as max displacement paramater Dtra_max
      // and apply PBC 
      pvector<ntype,3> delr;
      int N=parts.size();
      double V_access=pars.V-N*pars.v_HB; //volume accessibile efficace alle particelle
      double L_access=cbrt(V_access); //dimensione lineare del box accessibile efficace per le particelle
      double Dtra_max=pars.deltra*L_access; //siccome la uso per tutte le componenti, dovrei in realtà dividere per sqrt(3)
      
      delr ={Dtra_max*2.0*(rng.ranf()-0.5),  Dtra_max*2.0*(rng.ranf()-0.5), Dtra_max*2.0*(rng.ranf()-0.5)};
      parts[i].tra_move_trasl(delr);
      pbc(i);
  }

  void alpha_rot(int i)
    {
      //genera u random con marsaglia
      //costruisce la matrice Omega, tale che Omega*v= u x v 
      //genera Dtheta in [-pars.delrot, pars.delrot] 
      //R'=R*(Rot)^T= R*( Id-sin(Dtheta)Omega+(1-cos(Dtheta))Omega^2 )
      pvector<ntype,3> u;
      u.random_orient();
      ntype Dtheta = pars.Dtheta_max*2.0*(rng.ranf()-0.5); //in 1D la relazione è lineare
      
      pmatrixq<ntype,3> Omega={
        {0.0, -u(2), u(1)},
        {u(2), 0.0, -u(0)},
        {-u(1), u(0), 0.0}
      };

      parts[i].tra_move_rot(Dtheta, Omega);
    }
  
  void alfa_N(){
    // Generate random position
    parts[i_jump].r.random_pos(pars.L);
    
    // Generate random orthonormal rotation matrix (right-handed frame)
    // Method: generate two random unit vectors, orthogonalize, form right-handed basis
    pvector<ntype,3> u, v, w;
    
    // u: first random unit vector (using Marsaglia)
    u.random_orient();
    
    // v: second random unit vector
    v.random_orient();
    
    // Gram-Schmidt: orthogonalize v with respect to u
    ntype dot_uv = u * v;
    v = v - dot_uv * u;
    v = v / v.norm();  // normalize
    
    // w: cross product for right-handed frame
    w = u ^ v;
    
    // Construct rotation matrix: rows are the orthonormal vectors
    parts[i_jump].R = {{u(0), u(1), u(2)},
                       {v(0), v(1), v(2)},
                       {w(0), w(1), w(2)}};
  }
  
  int acc_HB(int i){
      // ACCEPT OR REJECT TRIAL MOVE FOR HARD BOX
      // Check overlap with all other particles
      // If overlap restore old position
      int end_cycle= 0;
      for(int j=0; j < static_cast<int>(parts.size()) && end_cycle==0; j++){

        if(i==j) continue;

        if( parts[i].overlap(parts[j], pars.L) ){
            end_cycle=1; //mi basta un overlap, non c'è bisogno di controllare ancora
            
            parts[i].restore();
        }
      }
      return end_cycle; //0 se non c'è stato overlap, 1 se c'è stato overlap: permette di fare tra/rot/add_N/rem_N _rej++ fuori da acc_HB
  }
  
  int acc_N_add(int N){
    int approve;
    if(rng.ranf() < pars.zV/(N+1)){ //pars.zV è in realtà tilde(z)V=z/lambda^3 V=exp(beta mu)/lambda^3 V. 
                                    //pars.zV è irrilevante in teoria, in pratica è utile regolarlo per migliorare la statistica su tutto
                                    //il dominio di N che voglio studiare. pars.zV è infatti una stima del <N> (al primo ordine nel viriale)
      approve=1;
    }else{
      approve=0;
    }
    return approve;
  }

  int acc_N_rem(int N){
    int approve;
    if(rng.ranf() < N/pars.zV){
      approve=1;
    }else{
      approve=0;
    }
    return approve;
  }

  void move_trasl(int i)
      {
        // versione compatta per hard box
        // 1) store position of particle i
        // 2) mossa traslazionale
        // 3) check di overlap per tutte le particelle in raggio minore di raggio di sicurezza
        // 4) se c'è overlap, restore la posizione
        parts[i].store();
        alpha_trasl(i);
        tra_rej+=acc_HB(i);
      }

  void move_rot(int i)
      {
        // versione compatta per hard box
        // 1) store position of particle i
        // 2) mossa traslazionale
        // 3) check di overlap per tutte le particelle in raggio minore di raggio di sicurezza
        // 4) se c'è overlap, restore la posizione
        parts[i].store();
        alpha_rot(i);
        rot_rej+=acc_HB(i);
      }

  void move_N_plus(){ //chiamata quando sono nella configurazione con N particelle nella finestra [N-1, N]
    //scegliere se aggiungere o togliere 1 particella
    //se aggiungere, non aggiungere veramente ma aumentare W(N)++
    //se togliere, scegliere particella casuale e restituire l'indice della particella da saltare nei cicli successivi,
    //   permettendomi di non usare array dinamici da fare e disfare ogni volta
    if(rng.ranf() < 0.5){
      //aggiungere
      tot_N_plus_add++;
      if(acc_N_add(N)==0){ 
        N_plus_add_rej++;
      }//se accetto l'aggiunta, non faccio niente: alla fine del ciclo, fuori, nel run, aggiorno il contatore
    }else{
      //togliere
      tot_N_plus_rem++;
      if(acc_N_rem(N)){
        i_jump = rng.ranf()*N;
      }else{
        N_plus_rem_rej++;
      }
    }

  }

  void move_N_minus(){
    //scegliere se aggiungere o togliere 1 particella
    //se aggiungere, scegliere posizione casuale e controllare overlap
    //se togliere, non togliere veramente ma aumentare W(N-1)++
    if(rng.ranf() < 0.5){
      //togliere
      tot_N_minus_rem++;
      if(acc_N_rem(N-1)==0){
        N_minus_rem_rej++;
      }
    }else{
      //aggiungere
      tot_N_minus_add++;

      //riposizionare la particella i_jump in posizione e orientazione casuali
      alfa_N(); 
      
      if(acc_HB(i_jump)){ //se c'è overlap
        N_minus_add_rej++;
      }else{
        if(acc_N_add(N-1)){ //in acc_N_add non c'è anche il controllo di overlap, perché in move_N_plus non mi serve e non lo faccio.
        i_jump = -1;
        }else{
          N_minus_add_rej++;
        }
      }
    }

  } 

  void prepare_initial_conf(void){
    //initial conditions with N particles
    i_jump= -1; //inizializzo i_jump a -1 (nessuna particella da saltare)
    parts.resize(N);
    
    reset_counters();
    
    int n=cbrt(pars.totN); //numero di particelle per lato

    for(int i=0; i<N; i++){
      int ix, iy, iz;
      ix= i%n;
      iy= (i/n)%n;
      iz= i/(n*n); 
      //particelle inizializzate su griglia con intervalli regolari, partendo dalla posizione (asse1,asse2,asse3),
      //cioè la prima particella è nell'angolo
      parts[i].r = {pars.axes(0) + ix*pars.L(0)/n, pars.axes(1) + iy*pars.L(1)/n, pars.axes(2) + iz*pars.L(2)/n};
      parts[i].R={{1,0,0},{0,1,0},{0,0,1}}; //orientazione iniziale canonica, allineata con la scatola
      parts[i].ax = pars.axes; //dimensioni dei semiassi uguali per tutte le particelle, assegnati da pars
    }
    
  }
  
  void reset_counters(){
    tot_tra = tra_rej = tot_rot = rot_rej = 0;
    tot_N_plus_add = tot_N_plus_rem = tot_N_minus_add = tot_N_minus_rem = 0;
    N_plus_add_rej = N_plus_rem_rej = N_minus_rem_rej = N_minus_add_rej = 0;

  }
  
  void initialize_run(){
    init_rng(pars.seed);

    // Inizializza W come matrice [totN][totbin]
    W.resize(pars.totN);
    for(int j=0; j<pars.totN; j++){
      W[j].resize(pars.totbin);
    }
    
    // Inizializza W_prob e W_ratio come matrici [totN+1][totbin] e [totN][totbin]
    #if WPROB
    W_prob.resize(pars.totN+1, std::vector<ntype>(pars.totbin, 0.0));
    #endif
    W_ratio.resize(pars.totN, std::vector<ntype>(pars.totbin, 0.0));
    
    #if FILM
    std::string folder = "snapshots";
    // Se la cartella esiste, la cancella con tutto il contenuto
    if (std::filesystem::exists(folder)) {
        std::filesystem::remove_all(folder); 
    }
    // La ricrea vuota
    std::filesystem::create_directory(folder);
    std::cout << "[C++] Cartella snapshots pulita e pronta." << std::endl;
    // ... resto delle inizializzazioni ...
    #endif

    //init_measures();

  }

  void calc_acceptance_and_adjust(void)
    {
      // CALC ACCEPTANCE RATES AND ADJUST pars.deltra AND pars.Dtheta_max
      ntype r_tra, r_rot;
      if (tot_tra > 0)
        {
          // estimate acceptance rate
          r_tra = ((double)(tot_tra - tra_rej))/tot_tra;
          if (r_tra > 0.5)
            {
              pars.deltra *= 1.1;
            }
          else if(r_tra <0.3)
            {
              pars.deltra /= 1.1;
            }
          tot_tra=tra_rej = 0;
        }

      if(tot_rot > 0){
        // estimate acceptance rate
        r_rot = ((double)(tot_rot - rot_rej))/tot_rot;
        if (r_rot > 0.5)
          {
            pars.Dtheta_max *= 1.1;
          }
        else
          {
            pars.Dtheta_max /= 1.1;
          }
        tot_rot=rot_rej = 0;
      }
    }
  
  void save_ovito_snapshot(int t) {
    std::ofstream f;
    std::string s = "snap_" + std::to_string(pars.N_single_snapshot) + "_" + std::to_string(pars.bin_single_snapshot) + "_" + std::to_string(t) + ".xyz";
    f.open(s, std::ios::out | std::ios::trunc);

    // Header per OVITO: definisce box di simulazione e proprietà
    f << N << "\n";
    f << "Lattice=\"" << pars.L(0) << " 0 0 0 " << pars.L(1) << " 0 0 0 " << pars.L(2) 
      << "\" Properties=species:S:1:pos:R:3:orientation:R:9:aspherical_shape:R:3\n";

    for (int i = 0; i < N; i++) {
        auto &p = parts[i];
        
        // Tipo e Posizione     
        f << "HB " << (double)p.r(0) << " " << (double)p.r(1) << " " << (double)p.r(2) << " ";
   
        // Matrice di rotazione (9 componenti)
        for(int r=0; r<3; r++) 
            for(int c=0; c<3; c++) 
                f << (double)p.R(r, c) << " ";
        
        // Dimensioni dei semiassi 
        // Saved as semi-axes, which is what the overlap test uses
        f << (double)p.ax(0) << " " << (double)p.ax(1) << " " << (double)p.ax(2) << "\n";
    }
    f.close();
}

  void save_ovito_snapshot_film(long int t, const pvector<double, 3>& L, double phi, int bin) {
    // 1. Costruiamo il nome del file con padding (es: snapshots/snap_00000500.xyz)
    // Usiamo lo zero-padding così "snap_100" viene dopo "snap_009"
    std::stringstream ss;
    ss << "snapshots/snap_" << std::setw(11) << std::setfill('0') << t << ".xyz";
    std::string filename = ss.str();

    std::ofstream f(filename, std::ios::out | std::ios::trunc);

    if (!f.is_open()) {
        // Opzionale: un avviso se non riesce a scrivere (es. cartella snapshots non esistente)
        return; 
    }

    // 2. Header per OVITO: 
    // Riga 1: Numero di particelle
    f << N << "\n";
    // Riga 2: Lattice e parametri extra (phi, bin, step) che Python leggerà
    f << "Lattice=\"" << L(0) << " 0 0 0 " << L(1) << " 0 0 0 " << L(2) 
      << "\" phi=" << std::fixed << std::setprecision(4) << phi 
      << " bin=" << bin 
      << " step=" << t 
      << " Properties=species:S:1:pos:R:3:orientation:R:9:aspherical_shape:R:3\n";

    // 3. Loop sulle particelle
    for (int i = 0; i < N; i++) {
        auto &p = parts[i];
        
        // Tipo e Posizione     
        f << "HB " << (double)p.r(0) << " " << (double)p.r(1) << " " << (double)p.r(2) << " ";
   
        // Matrice di rotazione (9 componenti)
        for(int r=0; r<3; r++) 
            for(int c=0; c<3; c++) 
                f << (double)p.R(r, c) << " ";
        
        // Dimensioni dei semiassi (fondamentali per PyVista)
        f << (double)p.ax(0) << " " << (double)p.ax(1) << " " << (double)p.ax(2) << "\n";
    }
    
    f.close();
  }
  
  struct mean_sigma {
    std::vector<ntype> mean;
    std::vector<ntype> std;
  };

  ntype calculate_mean(const std::vector<ntype>& array){
    int len=array.size();
    ntype mean=0.0;
    for(int i=0; i<len; i++){
      mean += array[i];
    }
    mean /= len;
    return mean;
  }

  ntype calculate_std(const std::vector<ntype>& array){
    int len=array.size();
    ntype mean=calculate_mean(array);
    ntype var=0.0;
    for(int i=0; i<len; i++){
      var += (array[i] - mean) * (array[i] - mean);
    }
    var /= len;
    return std::sqrt(var);
  }

  double chi_sq(std::vector<ntype>& mean, std::vector<ntype>& sigma, std::vector<ntype> expected){
    double chi2=0.0;
    for(int i=0; i<mean.size(); i++){
      chi2 += ((mean[i] - expected[i])/sigma[i])*((mean[i] - expected[i])/sigma[i]);
    }
    return chi2;
  }

  void print_comparison_virial(std::vector<ntype>& mean, std::vector<ntype>& sigma, std::vector<ntype> expected){
    //calcolo del chi_2
    double chi2=chi_sq(mean, sigma, expected);

    int n=mean.size();
    // Gradi di libertà (DOF). Se la curva teorica è fissa (non fittata sui dati), DOF = n
    double dof = static_cast<double>(n);
      
    // Calcolo del P-value con Boost
    boost::math::chi_squared dist(dof);
    double p_value = boost::math::cdf(boost::math::complement(dist, chi2));
      
    std::cout << "Chi2: " << chi2 << " | DOF: " << dof << std::endl;
    std::cout << "P-value: " << p_value << std::endl;
      
    if (p_value < 0.05) {
        std::cout << "Esito: Modello NON compatibile" << std::endl;
    } else {
        std::cout << "Esito: Modello COMPATIBILE" << std::endl;
    }

  }

  mean_sigma calculate_BetaPV_mean_sigma(){
    int N_max=pars.totN;
    int N_min=pars.N_min;
    
    auto P_bins = calculate_BetaPV();
    
    mean_sigma stats;
    stats.mean.resize(N_max-N_min, 0.0);
    stats.std.resize(N_max-N_min, 0.0);
    
    // Calcola media
    for(int i=0; i<N_max-N_min; i++){
      //for(int bin=0; bin<pars.totbin; bin++){
      //  stats.mean[i] += P_bins[i][bin];
      //}
      //stats.mean[i] /= pars.totbin;
      stats.mean[i] = calculate_mean(P_bins[i]);
    }
    
    // Calcola deviazione standard
    for(int i=0; i<N_max-N_min; i++){
      //double var = 0.0;
      //for(int bin=0; bin<pars.totbin; bin++){
      //  var += (P_bins[i][bin] - stats.mean[i]) * (P_bins[i][bin] - stats.mean[i]);
      //}
      //var /= pars.totbin;
      //stats.std[i] = std::sqrt(var);
      stats.std[i] = calculate_std(P_bins[i]);
      stats.std[i]/=sqrt(pars.totbin); //divido per rad(# misure indipendenti) per avere la sigma della media di P
    }
    
    return stats;
  }
  
  std::vector<std::vector<ntype>> calculate_BetaPV(){
    int N_max=pars.totN;
    int N_min=pars.N_min;
    std::vector<std::vector<ntype>> P(N_max-N_min, std::vector<ntype>(pars.totbin, 0.0)); // ho esattamente N_max-N_min posti perché a N_max non posso calcolare la pressione perché mi servirebbe W(N_max+1) che non ho
    // Matrice di pressioni [totN-N_min][totbin]      
    if(W_ratio[0][0] == 0.0){ //se W_ratio non è stata ancora calcolata, vuol dire che non abbiamo ancora chiamato calculate_W()
      calculate_W(); 
      std::cout << "\n\nW_ratio calculated\n";
    }      
    
    // Calcola pressione per ogni bin
    for(int bin=0; bin<pars.totbin; bin++){
      double sum=0.0;
      
      for(int i=0; i<N_min-1; i++){
        if(W_ratio[i][bin] == 0.0){
          std::cerr << "Warning: W[" << i+1 << "][" << bin << "](0) is zero, cannot calculate ratio beyond this index\n";
          break;
        }
        sum += log(W_ratio[i][bin]); //serve per scrivere log(W(N)/W(0))= log(W(N)/W(N-1)) + ... + log(W(1)/W(0))
        //anziché calcolare W(N)/W(0) ogni volta, aggiungo un pezzo alla volta dopo essere arrivati a N_min-1
        //W_ratio[i] corrisponde a W(i+1)/W(i) nella finestra [i,i+1] fisica; ricorda che W_ratio parte da 0
        //quindi parto da W(1)/W(0) in [1,0] e finisco con W(N_min-1)/W(N_min) nella finestra [N_min-2, N_min-1]
        //perché i nel ciclo for arriva fino a N_min-2 e non N_min-1
      }
      
      for(int i=N_min; i<N_max; i++){
        //P[i-N_min] = i*log(W_prob[i]/W_prob[i+1])+log(W_prob[i]/W_prob[0]); //W_prob[i]/W_prob[i+1] potrei anche calcolarlo come W[i+1](0)/W[i+1](1) fisici
        //ma siccome mi servono comunque i W_prob per il secondo termine uso
        //direttamente i W_prob
        sum+=log(W_ratio[i-1][bin]); //W_ratio[i-1] corrisponde a W_ratio[i] fisico, cioè W[i](1)/W[i](0) fisico
        P[i-N_min][bin]=i*log(1/W_ratio[i][bin])+sum;     //W_ratio[i] corrisponde a W(i+1)/W(i) in [i,i+1] fisico; mi serve W(N+1)/W(N)                                                   
        
      }
    }
    return P;
  }
  
  public:

  //pvector<long int, pars.totN> W;
  std::vector<std::vector<pvector<long int, 2>>> W; // [totN][totbin]
  
  void run(void){
    // loop over MC steps
    auto start_time = std::chrono::high_resolution_clock::now();
    
    int i, t, ip, bin;  
    
    initialize_run();

      for (N=1; N<= pars.totN; N++){

        if(N==1){
          prepare_initial_conf();
          
          for(bin=0; bin<pars.totbin; bin++){

            reset_counters();

            for (t = 0; t < pars.totsteps; t++){
            
              if(rng.ranf()>pars.N_move_prob){ //N_move_prob=0.1
                //non faccio mosse traslazionali o rotazionali perché verrebbero certamente accettate essendoci una sola particella
              }else{
                if(i_jump==-1){ //se non c'è nessuna particella da saltare (cioè non ci sono particelle)
                  move_N_plus();
                }else{
                  move_N_minus();
                }
              }
              //aggiornamento W[N](0) e W[N](1)
              if(i_jump==-1){
                W[0][bin](1)++; 
              }else{
                W[0][bin](0)++; 
              } 
              //nessun aggiornamento dei parametri
            }
          }
        }else{  

        prepare_initial_conf();
        
        for(bin=0; bin<pars.totbin; bin++){
          reset_counters();
        for (t = 0; t < pars.totsteps; t++){ //pars.totsteps è il # di passi MC per bin
          if (N== pars.Nsnapshot) pars.totsteps=5000;
          #if FILM
          if ((N == pars.Nsnapshot && bin==0 && t<100 && t % 5 == 0) || (N == pars.Nsnapshot  && t % pars.save_snapshot == 0)){
                save_ovito_snapshot_film(pars.totsteps*bin+t, pars.L, N*pars.v_HB/pars.V, bin);
                //std::cout << "Saved snapshot for N=" << N << " at step " << t << "\n";
          }
          #endif

          // ATTEMPT TO MOVE ALL PARTICLES:
          // N move attempts = 1 MC step
        
          for(i=0; i<N; i++){
            
            if(rng.ranf()>pars.N_move_prob){ //N_move_prob=0.1
              do{
                ip = rng.ranf()*N;
              }while(ip==i_jump); //scelgo un particella da muovere che non sia quella da saltare perché esclusa (sono con N-1 particelle)
              if (rng.ranf() < .5){
                move_trasl(ip);
                tot_tra++;
              }else{
                move_rot(ip);
                tot_rot++;
              }
            }else{
              if(i_jump==-1){ //se non c'è nessuna particella da saltare
                move_N_plus();
              }else{
                move_N_minus();
              }
            }
            //aggiornamento W[N](0) e W[N](1)
            if(i_jump==-1){
              W[N-1][bin](1)++; //N-1 perchè gli indici C++ di W partono da 0,
                                //ma corrisponde a W[N] fisicamente, cioè alla N-esima coppia partendo dalla 1a coppia [0,1]
            }else{
              W[N-1][bin](0)++; //il posto 0 corrisponde al bordo sx di [N-1,N], cioè N-1; il posto 1 al bordo dx, cioè N.
                                //In questo modo copro tutti i valori da 0 a totN
            }   
            
          }
            
              
          if (bin==0 && pars.adjstps > 0 && t % pars.adjstps == 0 && t < pars.maxadjstps){
                calc_acceptance_and_adjust();
            }
            
          if(N==pars.N_single_snapshot && bin==(pars.bin_single_snapshot-1) && t==(pars.t_single_snapshot-1)){
            save_ovito_snapshot(t); //salvo snapshot  
          }     
        }
        }
        }
      } 
        
      auto end_time = std::chrono::high_resolution_clock::now();
      std::chrono::duration<double> elapsed = end_time - start_time;
      execution_time_seconds = elapsed.count();
      
      std::cout << std::string(60, '=') << "\n";
      std::cout << "Execution time: " << std::fixed << std::setprecision(3) << execution_time_seconds << " seconds\n";
      std::cout << std::string(60, '=') << "\n";
      
  }
    
  const std::vector<std::vector<pvector<long int, 2>>>& getW_raw() const {
      return W;
  }

  void calculate_W(){
    // compute ratios for each bin; stop if denominator zero
    for(int bin=0; bin<pars.totbin; bin++){
      //int max_index = pars.totN; 
      for(int i=0; i<pars.totN; i++){
        //if(W[i][bin](0) > 0){
          if(W[i][bin](0)==0){
            W[i][bin](0)=1; //per non generare ratio nulli o infiniti
          }
          if(W[i][bin](1)==0){
            W[i][bin](1)=1; //per non generare ratio nulli o infiniti
          }
          W_ratio[i][bin] = static_cast<ntype>(W[i][bin](1)) / static_cast<ntype>(W[i][bin](0));
        //}else{
        //  std::cerr << "Warning: W[" << i+1 << "][" << bin << "](0) is zero, cannot calculate ratio beyond this index\n";
        //  max_index = i;
        //  break;
        //}
      }

    #if WPROB
      // build unnormalized W_prob via cumulative product
      W_prob[0][bin] = 1.0;//corrisponde a W(0) fisico effettivamente
      double sum = W_prob[0][bin];
      for(int i=1; i<=pars.totN/*max_index*/; i++){// if there are remaining indices beyond max_index, leave them zero
        W_prob[i][bin] = W_prob[i-1][bin] * W_ratio[i-1][bin]; //W_prob[i] corrisponde a W[i] fisico, perché W_prob ha Ntot+1 posti
        sum += W_prob[i][bin];
      }
      // normalize
      for(int i=0; i<=pars.totN/*max_index*/; i++){
        W_prob[i][bin] /= sum;
      }
    #endif
    }
  }
  
  #if WPROB
  const std::vector<std::vector<ntype>>& getW_prob_bins() const {
    return W_prob;
  }
  #endif    
  
  const std::vector<std::vector<ntype>>& getW_ratio_bins() const {
    return W_ratio;
  }
    
  void print_compare_P(const std::string& outputfile = "pressure.dat", const std::string& pythonscript = "plot_pressure.py") {
    // Calculate pressure statistics
    mean_sigma stats = calculate_BetaPV_mean_sigma();
    
    int N_min = pars.N_min;
    int N_max = pars.totN;
    
    // for printing v_excl parameters
    double v_excl_mean, v_excl_std;
    auto stats_v_excl=calculate_v_excl(pars.axes); // if axes are the usual ones, it does not actually do the computation
    v_excl_mean=stats_v_excl.mean[0];
    v_excl_std=stats_v_excl.std[0];
    
    // Save to file: N, phi, mean_P, std_P
    std::ofstream f(outputfile, std::ios::out | std::ios::trunc);
    if (!f.is_open()) {
      std::cerr << "Error: Cannot open file " << outputfile << " for writing\n";
      return;
    }
    
    // Write header
    f << "# Pressure data from muTV_HB simulation with bins\n";
    f << "# Formula calculates beta*P*V, we divide by V to get beta*P\n";
    f << "# Total bins: " << pars.totbin << "\n";
    f << "# Parameters:\n";
    f << "# v_HB = " << std::scientific << std::setprecision(10) << pars.v_HB << "\n";
    f << "# V = " << std::scientific << std::setprecision(10) << pars.V << "\n";
    f << "# a = " << std::scientific << std::setprecision(10) << pars.axes(0) << "\n";
    f << "# b = " << std::scientific << std::setprecision(10) << pars.axes(1) << "\n";
    f << "# c = " << std::scientific << std::setprecision(10) << pars.axes(2) << "\n";
    f << "# N_min = " << N_min << "\n";
    f << "# N_max = " << N_max << "\n";
    f << "# v_excl_mean = " << std::scientific << std::setprecision(10) << v_excl_mean << "\n";
    f << "# v_excl_std = " << std::scientific << std::setprecision(10) << v_excl_std << "\n";
    f << "# Columns: N\tphi\tBeta*P_mean\tBeta*P_std\n";
    f << std::fixed;
    
    for(int i = N_min; i < N_max; i++) {
      double phi = static_cast<double>(i) * pars.v_HB / pars.V;
      double P_mean = stats.mean[i - N_min] / pars.V;
      double P_std = stats.std[i - N_min] / pars.V;
      f << i << "\t" << std::setprecision(10) << phi 
        << "\t" << std::setprecision(10) << P_mean 
        << "\t" << std::setprecision(10) << P_std << "\n";
    }
    f.close();
    std::cout << "Pressure data saved to: " << outputfile << "\n";
    
    // Call Python script for plotting
    std::string command = "python3 " + pythonscript + " " + outputfile;
    std::cout << "Executing: " << command << "\n";
    int ret = system(command.c_str());
    
    if (ret == 0) {
      std::cout << "Python script executed successfully.\n";
    } else {
      std::cerr << "Warning: Python script execution failed with return code " << ret << "\n";
      std::cerr << "You can still plot the data manually from file: " << outputfile << "\n";
    }

    //COMPARE AND PRINT COMPARISON
    std::vector<ntype> expected(stats.mean.size(), 0.0);
    std::vector<ntype> phi(stats.mean.size(), 0.0);
    //want to save the residuals on appropriate file so that is possible to plot out of simulation
    std::string name_file_residui = "residui_data.dat"; 
    std::ofstream out(name_file_residui);
    if (!out.is_open()) {
        std::cerr << "Errore: impossibile creare residui_data.dat" << std::endl;
        return;
    } 
    out << std::scientific << std::setprecision(8);
    out << "phi residuo_std mean_P expected_P std_P\n";
    for(int i=0; i<expected.size(); i++){
      int N = N_min + i;
      phi[i]= static_cast<double>(N) * pars.v_HB / pars.V;
      expected[i] = phi[i]/pars.v_HB * (1.0 + phi[i] / pars.v_HB * pars.v_excl_theo / 2.0);
      stats.mean[i]/=pars.V;
      stats.std[i]/=pars.V;
      double residuo_std = (stats.mean[i] - expected[i]) / stats.std[i];
      out << phi[i] << " " << residuo_std << " " << stats.mean[i] << " " << expected[i] << " " << stats.std[i] << "\n";
    }
    out.close();
    std::cout << "Generazione grafico residui..." << std::endl;
    command = "python3 plot_residuals.py "+name_file_residui;
    int result = system(command.c_str());
    if (result != 0) {
        std::cerr << "Nota: Assicurati che 'plot_residuals.py' sia nella cartella e che python3 sia installato." << std::endl;
    }
    
    print_comparison_virial(stats.mean, stats.std, expected);
  }

  #if WPROB    
  mean_sigma calculate_W_prob_mean_sigma(){

    mean_sigma stats;
    stats.mean.resize(pars.totN, 0.0);
    stats.std.resize(pars.totN, 0.0);
    
    // Calcola media
    for(int i=0; i<pars.totN; i++){
      //for(int bin=0; bin<pars.totbin; bin++){
      //  stats.mean[i] += P_bins[i][bin];
      //}
      //stats.mean[i] /= pars.totbin;
      stats.mean[i] = calculate_mean(W_prob[i]);
    }
    
    // Calcola deviazione standard
    for(int i=0; i<pars.totN; i++){
      //double var = 0.0;
      //for(int bin=0; bin<pars.totbin; bin++){
      //  var += (P_bins[i][bin] - stats.mean[i]) * (P_bins[i][bin] - stats.mean[i]);
      //}
      //var /= pars.totbin;
      //stats.std[i] = std::sqrt(var);
      stats.std[i] = calculate_std(W_prob[i]);
      stats.std[i]/=sqrt(pars.totbin); //divido per rad(# misure indipendenti) per avere la sigma della media di P
    }
    
    return stats;
  }

   void print_W_prob(const std::string& outputfile = "W_prob.dat", const std::string& pythonscript = "plot_W_prob.py") {
    
    // Supponendo che W_prob_mean_sigma sia un membro della classe o accessibile
    // Se è il risultato di una funzione, chiamala qui: 
    // auto stats = calculate_W_mean_sigma(); 
    // Altrimenti usiamo direttamente la struct esistente:
    const mean_sigma stats = calculate_W_prob_mean_sigma();

    std::ofstream f(outputfile, std::ios::out | std::ios::trunc);
    if (!f.is_open()) {
        std::cerr << "Error: Cannot open file " << outputfile << " for writing\n";
        return;
    }

    // --- Header con metadati ---
    f << "# Distribuzione di probabilità per tilde(z)V = " << std::scientific << std::setprecision(10) << pars.zV << "\n";
    f << "# Parameters:\n";
    f << "# V = " << pars.V << "\n";
    f << "# N_min = " << pars.N_min << "\n";
    f << "# N_max = " << pars.totN << "\n";
    f << "# Columns: N\tMean_W\tStd_W\n";

    // --- Scrittura Dati ---
    // Assumiamo che la dimensione di mean e std sia (pars.totN - pars.N_min)
    f << std::fixed;
    for (size_t i = 0; i < stats.mean.size(); ++i) {
        int N = pars.N_min + static_cast<int>(i);
        f << N << "\t" 
          << std::scientific << std::setprecision(10) << stats.mean[i] << "\t" 
          << std::scientific << std::setprecision(10) << stats.std[i] << "\n";
    }
    f.close();
    std::cout << "W_prob data saved to: " << outputfile << "\n";

    // --- Chiamata a Python ---
    std::string command = "python3 " + pythonscript + " " + outputfile;
    std::cout << "Executing: " << command << "\n";
    int ret = system(command.c_str());

    if (ret == 0) {
        std::cout << "Python plotting script executed successfully.\n";
    } else {
        std::cerr << "Warning: Python script failed. Data is safe in " << outputfile << "\n";
    }
  }
 
  #endif

  void save_all_W_data(std::string prefix = "") {
    // Assicuriamoci che i calcoli siano aggiornati
    calculate_W();

    // 1. SALVATAGGIO W (Contatori Raw)
    // Salviamo W(N, bin, 0) e W(N, bin, 1) in due file o accoppiati
    std::ofstream fW(prefix + "W_counters_raw.dat");
    fW << "# N\tbin\tW(N)_left\tW(N)_right\n";
    for(int i = 0; i < pars.totN; i++) {
        for(int bin = 0; bin < pars.totbin; bin++) {
            fW << i << "\t" << bin << "\t" << W[i][bin](0) << "\t" << W[i][bin](1) << "\n";
        }
        fW << "\n"; // Riga vuota per separare i blocchi N (utile per gnuplot)
    }
    fW.close();

    // 2. SALVATAGGIO W_ratio [totN][totbin]
    std::ofstream fr(prefix + "W_ratio_raw.dat");
    fr << "# N_window\t";
    for(int b=0; b<pars.totbin; b++) fr << "Bin_" << b << "\t";
    fr << "\n";
    for(int i = 0; i < pars.totN; i++) {
        fr << i << "\t"; 
        for(int bin = 0; bin < pars.totbin; bin++) {
            fr << std::scientific << std::setprecision(8) << W_ratio[i][bin] << "\t";
        }
        fr << "\n";
    }
    fr.close();

    // 3. SALVATAGGIO W_prob [totN+1][totbin]
    #if WPROB
    std::ofstream fp(prefix + "W_prob_raw.dat");
    fp << "# N\t";
    for(int b=0; b<pars.totbin; b++) fp << "Bin_" << b << "\t";
    fp << "\n";
    for(int i = 0; i <= pars.totN; i++) {
        fp << i << "\t";
        for(int bin = 0; bin < pars.totbin; bin++) {
            fp << std::scientific << std::setprecision(8) << W_prob[i][bin] << "\t";
        }
        fp << "\n";
    }
    fp.close();
    #endif

    std::cout << "[C++] File W_counters_raw.dat, W_ratio_raw.dat e W_prob_raw.dat salvati con successo.\n";
  }

  mean_sigma calculate_v_excl(pvector<ntype, 3> test_axes, long int n_samples = 1e8) { //è public perché voglio poterlo chiamare in generale
                                                                                       //per testare l'affidabilità della formula teorica
    mean_sigma v_excl_stats;
    v_excl_stats.mean.resize(1, 0); 
    v_excl_stats.std.resize(1, 0);
    
    pvector<double, 3> axes={3,1,1};
    if(pars.axes==test_axes){ // se i semiassi sono quelli soliti, per praticità, uso i risultati già calcolati a parte
      v_excl_stats.mean[0] = pars.v_excl_mean;
      v_excl_stats.std[0] = pars.v_excl_std;
    }else{
      // fisso una particella al centro del box cubico con semi-lato pari all'asse maggiore
      double max_axis = test_axes.max(); //max() implementato in pvector
      max_axis*=1.1;
      pvector<ntype, 3> box_size = {4*max_axis, 4*max_axis, 4*max_axis}; // box di campionamento 4x4x4 volte l'asse maggiore
      
      particle_type p_fixed;
      p_fixed.r = box_size/2;
      p_fixed.R = {{1,0,0},{0,1,0},{0,0,1}}; // Orientazione standard
      p_fixed.ax = test_axes;

      // creo una seconda particella mobile
      particle_type p_mobile;
      p_mobile.ax = test_axes;
      
      long int overlaps = 0;

      // Definizione del volume di campionamento (il box L). Il box deve essere abbastanza grande da contenere tutto il volume escluso
      double V_box = box_size(0)*box_size(1)*box_size(2);

      for (long int i = 0; i < n_samples; i++) {
          // Posizione casuale nel box
          p_mobile.r.random_pos(box_size);

          // Orientazione casuale (Marsaglia + Gram-Schmidt come in alfa_N)
          pvector<ntype,3> u, v, w;
          u.random_orient();
          v.random_orient();
          v = v - (u * v) * u;
          v = v / v.norm();
          w = u ^ v;
          p_mobile.R = {{u(0), u(1), u(2)}, {v(0), v(1), v(2)}, {w(0), w(1), w(2)}};

          // Check overlap 
          if (p_fixed.overlap(p_mobile, box_size*10)) {
              overlaps++;
          }
      }

      double ratio = static_cast<double>(overlaps) / n_samples;
      double sigma_ratio=sqrt(ratio*(1-ratio)/n_samples);
      double v_excl = V_box * ratio;
      double sigma_v_excl=V_box*sigma_ratio;

      std::cout << "\n--- Calcolo Volume Escluso (Hit-or-Miss) ---" << std::endl;
      std::cout << "Semiassi: " << test_axes(0) << ", " << test_axes(1) << ", " << test_axes(2) << std::endl;
      std::cout << "Samples: " << n_samples << " | Overlaps: " << overlaps << std::endl;
      std::cout << "Rapporto: " << ratio << std::endl;
      std::cout << "Volume Escluso: " << v_excl << std::endl;
      std::cout << "Sigma Volume Escluso: " << sigma_v_excl << std::endl;
      std::cout << "--------------------------------------------\n" << std::endl;

      v_excl_stats.mean[0]= v_excl; 
      v_excl_stats.std[0] = sigma_v_excl;
    }
    return v_excl_stats;
  }
 
};
#endif
