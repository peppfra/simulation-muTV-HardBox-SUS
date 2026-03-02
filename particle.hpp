#ifndef _PARTICLE_
#define _PARTICLE_

#include "./pvector.hpp"
#include "pmatrix.hpp"

#ifdef __cplusplus
extern "C" {
#endif
  // Deve essere identica alla riga nel file .c
  double check_overlap_boxes(double saxi[3], double rA[3], double RA[3][3], 
                             double saxj[3], double rB[3], double RB[3][3]);
#ifdef __cplusplus
}
#endif

template<typename ntype>
class particle
{
  // ADD later forces and velocities
  pvector<ntype,3> rold; // to store particle's position 
protected:
  ntype vcut;
public:
  ntype sigma, epsilon, rc, m;
  pvector<ntype,3> r; 

  // vcut = vLJ(rc), i.e. the value of LJ potential at r=rc
  // this method should be called when initializing particles
  void set_vcut(void);
 
  void tra_move(pvector<ntype,3> delr)
    {
      r+=delr; 
    }

  void store()
    {
     rold = r;
    }

  void restore()
    {
      r = rold;
    }
  void set_sigma(ntype sig)
    {
      sigma = sig;
    }

  void set_epsilon(ntype eps)
    {
      epsilon = eps;
    }

  void set_rcut(ntype rcut)
    {
      rc = rcut;
    }

  particle()
    {
      sigma=1.0;
      epsilon=1.0;
      rc=2.5;
      vcut = 0.0;
    }
};

template <typename ntype>
class particleLJ: public particle<ntype>
{
  using pt=particle<ntype>;
protected:
  using pt::vcut;
public:
  using pt::r, pt::epsilon, pt::rc, pt::sigma;
  ntype vij(const particleLJ& P, const pvector<ntype,3>& L)
    {
      ntype ene;
      pvector<ntype,3> Dr;
     
      Dr = r - P.r;
      // MINIMUM IMAGE CONVENTION 
      for(int k = 0; k < 3; k++) {
        Dr(k) = Dr(k) - L(k) * std::round(Dr(k) / L(k));
      }
      ntype rsq, rn = Dr.norm();
      rsq = rn*rn; 
      if (rsq < rc*rc) // interaction potential cut-off
        ene = 4.0*epsilon*(pow(sigma/rn,12.0)-pow(sigma/rn,6));
      else
        ene = 0.0;
      return ene;

    }
  pvector<ntype,3> fij(const particleLJ& P, const pvector<ntype,3>& L, ntype &vij, ntype& vijs, ntype &wij)
    {
      // L is a vector with box dimensions
      // vij will be the interaction potential between i and j
      // vijs will be the shifted interaction potential
      // wij is the virial (i.e. rij*fij) for calculating the pressure
      ntype fij, srij2, srij6, srij12;
      ntype rijsq, epsilon24 = epsilon*24.0;
      ntype epsilon4 = epsilon*4.0;
      pvector<ntype,3> Dr, fijv;
      Dr = r - P.r;
      
      // minimum image convention
      for(int k = 0; k < 3; k++) {
        Dr(k) = Dr(k) - L(k) * std::round(Dr(k) / L(k));
      }
      ntype rn = Dr.norm();
      if (rn >= rc)
        {
          wij=vij=vijs=0;
          fijv = {0,0,0};
          return fijv;
        }
      rijsq = rn*rn; 
      srij2  = sigma*sigma / rijsq;
      srij6  = srij2 * srij2 * srij2;
      srij12 = srij6 * srij6;
      vij = srij12 - srij6;

      // virial (for calculating pressure)
      wij = vij + srij12;
      wij *= epsilon24;

      // modulus of the force divided by modulus of rij
      // fij = 24*epsilon*(2*(sigma/r)^12 - (sigma/r)^6)
      fij =  wij / rijsq;

      /* force between two atoms */
      fijv  = fij * Dr;          
      vij = epsilon4 * vij;
      vijs = vij - vcut;
      return fijv;
    }
  // vcut = vLJ(rc), i.e. the value of LJ potential at r=rc
  // this method should be called when initializing particles
  void set_vcut(void)
    {
      ntype rijsq, srij2, srij6, srij12;
      ntype epsilon4=epsilon*4.0;
      rijsq = rc*rc;
      srij2 = sigma*sigma / rijsq;
      srij6  = srij2 * srij2 * srij2;
      srij12 = srij6*srij6;
      vcut = epsilon4*(srij12 - srij6);
    }
};

template <typename ntype>
class particleSS: public particle<ntype>
{
  using pt=particle<ntype>;
protected:
  using pt::vcut;
public:
  using pt::r, pt::epsilon, pt::rc, pt::sigma;
 
  ntype vij(const particleSS& P, const pvector<ntype,3>& L)
    {
      ntype ene;
      pvector<ntype,3> Dr;
      Dr = r - P.r;
      // MINIMUM IMAGE CONVENTION 
      for(int k = 0; k < 3; k++) {
        Dr(k) = Dr(k) - L(k) * std::round(Dr(k) / L(k));
      }
      ntype rsq, rn = Dr.norm();
      rsq = rn*rn; 
      if (rsq < rc*rc) // interaction potential cut-off
        ene = 4.0*epsilon*(pow(sigma/rn,12.0));
      else
        ene = 0.0;
      return ene;
    }

  // vcut = vLJ(rc), i.e. the value of LJ potential at r=rc
  // this method should be called when initializing particles
  void set_vcut(void)
    {
      // write your own code here
      vcut  =  4.0*epsilon*(pow(sigma/rc,12.0));
    }
};


template <typename ntype>
class particleHB: public particle<ntype>{
  using pt=particle<ntype>;
  private:
  pmatrixq<ntype,3> Rold; // matrice di rotazione precedente
  public:
    using pt::r;
    pmatrixq<ntype,3> R; // matrice di rotazione (orientazione) del parallelepipedo: le righe sono i versori assi principali del parallelepipedo
    pvector<ntype,3> ax; // semiassi dei parallelepipedi

    
    int overlap(const particleHB& B, const pvector<ntype,3>& L){
      //se la distanza maggiore di , non fare overlap check
      pvector<ntype,3> Dr = r - B.r;
      // MINIMUM IMAGE CONVENTION 
      for(int j = 0; j < 3; j++) {
        Dr(j) = Dr(j) - L(j) * std::round(Dr(j) / L(j));
      }
      ntype rij = Dr.norm();
      ntype max_dist = ax.norm() + B.ax.norm();
      if(rij > max_dist){
        return 0; // no overlap
      }else{
        //altrimenti overlap con metodo separazione degli assi
        return overlap_SAT(B, L);
      }
    }
    
    int overlap_SAT(const particleHB& B, const pvector<ntype,3>& L){
      // implementare metodo di separazione degli assi
      pvector<ntype,3> Dr = r - B.r;
      // MINIMUM IMAGE CONVENTION 
      for(int k = 0; k < 3; k++) {
        Dr(k) = Dr(k) - L(k) * std::round(Dr(k) / L(k));
      }

      // prepare data for C routine (box_overlap.c) which works with doubles
      double saxi[3], saxj[3], rA[3], rB[3];
      double RA[3][3], RB[3][3];
      for (int k=0; k<3; k++){
        saxi[k] = static_cast<double>(ax(k));
        saxj[k] = static_cast<double>(B.ax(k));
        rA[k] = static_cast<double>(Dr(k));
        rB[k] = 0.0;
      }
      for (int i=0; i<3; i++){
        for (int j=0; j<3; j++){
          RA[i][j] = static_cast<double>(R(i,j));
          RB[i][j] = static_cast<double>(B.R(i,j));
        }
      }

      double res = check_overlap_boxes(saxi, rA, RA, saxj, rB, RB);
      // box_overlap returns negative value when there IS overlap
      if (res < 0.0)
        return 1; // overlap
      else
        return 0; // no overlap
      
    }

    void store(){
      pt::store();
      Rold=R;
    }

    void restore(){
      pt::restore();
      R=Rold;
    }

    void tra_move_trasl(const pvector<ntype, 3>& delr){
      pt::tra_move(delr);
    }

    void tra_move_rot(ntype Dtheta, const pmatrixq<ntype,3>& Omega){
      // R'=R*(Rot)^T= R*( Id-sin(Dtheta)Omega+(1-cos(Dtheta))Omega^2 )
      pmatrixq<ntype,3> Id={
        {1.0, 0.0, 0.0},
        {0.0, 1.0, 0.0},
        {0.0, 0.0, 1.0}
      };
      R = R*(Id - sin(Dtheta)*Omega + (1-cos(Dtheta))*Omega*Omega);
    }
  
};

#endif 