/* 
 * \author S. Gliske, Aug 2012
 *
 * Selector for making M vs other variable plots, with spin sorting.  Used in
 * computing the final cross section and spin asymmetry results.
 *
 */

#ifndef _Pi0spinSelector_H_
#define _Pi0spinSelector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TH3.h>
#include <TSelector.h>
#include <TVector3.h>

#include <vector>
#include <string>
#include <list>

class StSpinInfo_t;

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include "TriggerUser.h"
#include "Pi0user.h"

class Pi0spinSelector : public TSelector, public TriggerUser, public Pi0user {

 public :
   Pi0spinSelector( TTree *tree = 0 );
   virtual ~Pi0spinSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setRootS( Double_t rootS ){ mRootS = rootS; };

 protected:

   enum { TOT, S5, S6, S9, S10 };

   Double_t mRootS;  // sqrt of mandelstam s in GeV

   TH2F *hMpTA, *hMpTB, *hMxF;
   TH3F *hMpTeta[5], *hMpTphiS[2][5], *hMxFphiS[2][5];
   TH2F *hMetaInPT[nBinsPT];
   TH2F *hMetaInXF[nBinsXF];
   TH1F *hIM_pi0_tot,*hIM_pi0_s5,*hIM_pi0_s6,*hIM_pi0_s9,*hIM_pi0_s10,*hIM_pi0_s5_pT3,*hIM_pi0_s5_pT4,*hIM_pi0_s5_pT5,*hIM_pi0_s5_pT6,*hIM_pi0_s5_pT7,*hIM_pi0_s5_pT8,*hIM_pi0_s5_pT9,*hIM_pi0_s5_pT10,*hIM_pi0_s5_pT11,*hIM_pi0_s5_pT12,*hIM_pi0_s5_pT13,*hIM_pi0_s5_pT14,*hIM_pi0_s5_pT15,*hIM_pi0_s6_pT3,*hIM_pi0_s6_pT4,*hIM_pi0_s6_pT5,*hIM_pi0_s6_pT6,*hIM_pi0_s6_pT7,*hIM_pi0_s6_pT8,*hIM_pi0_s6_pT9,*hIM_pi0_s6_pT10,*hIM_pi0_s6_pT11,*hIM_pi0_s6_pT12,*hIM_pi0_s6_pT13,*hIM_pi0_s6_pT14,*hIM_pi0_s6_pT15,*hIM_pi0_s9_pT3,*hIM_pi0_s9_pT4,*hIM_pi0_s9_pT5,*hIM_pi0_s9_pT6,*hIM_pi0_s9_pT7,*hIM_pi0_s9_pT8,*hIM_pi0_s9_pT9,*hIM_pi0_s9_pT10,*hIM_pi0_s9_pT11,*hIM_pi0_s9_pT12,*hIM_pi0_s9_pT13,*hIM_pi0_s9_pT14,*hIM_pi0_s9_pT15,*hIM_pi0_s10_pT3,*hIM_pi0_s10_pT4,*hIM_pi0_s10_pT5,*hIM_pi0_s10_pT6,*hIM_pi0_s10_pT7,*hIM_pi0_s10_pT8,*hIM_pi0_s10_pT9,*hIM_pi0_s10_pT10,*hIM_pi0_s10_pT11,*hIM_pi0_s10_pT12,*hIM_pi0_s10_pT13,*hIM_pi0_s10_pT14,*hIM_pi0_s10_pT15,*hIM_pi0_s1_pT3, *hIM_pi0_s2_pT3, *hIM_pi0_pT3,*hIM_pi0_s1_pT4, *hIM_pi0_s2_pT4, *hIM_pi0_pT4,*hIM_pi0_s1_pT5, *hIM_pi0_s2_pT5, *hIM_pi0_pT5,*hIM_pi0_s1_pT6, *hIM_pi0_s2_pT6, *hIM_pi0_pT6,*hIM_pi0_s1_pT7, *hIM_pi0_s2_pT7, *hIM_pi0_pT7,*hIM_pi0_s1_pT8, *hIM_pi0_s2_pT8, *hIM_pi0_pT8,*hIM_pi0_s1_pT9, *hIM_pi0_s2_pT9, *hIM_pi0_pT9,*hIM_pi0_s1_pT10, *hIM_pi0_s2_pT10, *hIM_pi0_pT10,*hIM_pi0_s1_pT11, *hIM_pi0_s2_pT11, *hIM_pi0_pT11,*hIM_pi0_s1_pT12, *hIM_pi0_s2_pT12, *hIM_pi0_pT12,*hIM_pi0_s1_pT13, *hIM_pi0_s2_pT13, *hIM_pi0_pT13,*hIM_pi0_s1_pT14, *hIM_pi0_s2_pT14, *hIM_pi0_pT14,*hIM_pi0_s1_pT15, *hIM_pi0_s2_pT15, *hIM_pi0_pT15, *hspin,*hEgam_pT3,*hEgam_pT4,*hEgam_pT5,*hEgam_pT6,*hEgam_pT7,*hEgam_pT8,*hEgam_pT9,*hEgam_pT10,*hEgam_pT11,*hEgam_pT12,*hEgam_pT13,*hEgam_pT14,*hEgam_pT15, *hbunches , *hbunches5 ,*hbunches6 ,*hbunches9 ,*hbunches10,*hIM_eta,*hIM_eta_pT7 ,*hIM_eta_pT5 ,*hIM_eta_pT9 ,*hIM_eta_pT11,*hIM_eta_pT13,*hIM_eta_pT15,*hIM_eta_pT17 ;
 private:
   ClassDef(Pi0spinSelector,1);
};

#endif

/*
 * $Id: Pi0spinSelector.h,v 1.1 2012/11/26 22:04:53 sgliske Exp $
 * $Log: Pi0spinSelector.h,v $
 * Revision 1.1  2012/11/26 22:04:53  sgliske
 * Main starting selector for data to compute cross section and spin asymetries
 *
 *
 */
