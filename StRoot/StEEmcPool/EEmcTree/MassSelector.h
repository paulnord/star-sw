/* 
 * Created by S. Gliske, June 2012
 *
 * Basic mass plots per PT
 *
 * Should call this selector on the part 3 tree, assuming one has
 * added friends.  E.g., if the TTree pointers are part1, part2, and part3, one should do
 *
 * part3->AddFriend( part1, "part1" );
 * part3->AddFriend( part2, "part2" );
 *
 */

#ifndef _MassSelector_H_
#define _MassSelector_H_

#include "TSelector.h"
#include "TTree.h"
#include "TBranch.h"
#include "TClonesArray.h"
#include "TH1.h"
#include "TH2.h"//added

#define NUMHISTS 8

class EEmcEnergy_t;
class EEmcElement_t;
class StSpinInfo_t;

class MassSelector : public TSelector {

public :
   MassSelector( TTree *tree = 0 );
   virtual ~MassSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

private:
   TTree *mPart1, *mPart2, *mPart3;                // pointers to TTrees of the various parts
//   TBranch *mPi0Branch, *mHitBranch, *mClusBranch, *mEnergyBranch ; // Used branches
   TBranch *mPi0Branch, *mHitBranch, *mClusBranch, *mEnergyBranch , *mSpinBranch, *VertexBranch; // Used branches
   TClonesArray *mPi0Arr, *mHitArr, *mClusArr;     // Clones Arrays
   EEmcEnergy_t *mEnergy;
	TVector3 *Vertex;
//TVector3 *fX;
	TH1F *hMass[NUMHISTS];
// krueger histos
	TH1F *hallmass;
	TH1F *h5Gevblowup;
	TH1F *hEtower;
	TH1F *hEsmdtower;
	TH1F *hEsmd;
	TH2F *hzvhighmass;
	TH2F *hPreshwr;
	TH2F *hxypi0;
	TH2F *hE1vE2;
	TH2F *hDvmass;
	TH2F *hxyhighmass;
	TH2F *hDataEnergyCorr;
	TH1F *hDataEnergyAsym;
	TH1F *hDataMeanEnergy;
	TH1F *hUShowerShape;
	TH1F *hVShowerShape;
	TH1F *hChiSquared1;
	TH1F *hChiSquared1A;
	TH1F *hChiSquared1B;
	TH1F *hChiSquared1C;
	TH1F *hChiSquared1D;
	TH1F *hChiSquared1E;
	TH1F *hChiSquared1F;
	TH1F *hChiSquared2;
	
// TDSS histos
	TH1F *hIM_Pi0clean;
	TH1F *hIM_Etaclean;
	TH1F *hIM_Allclean;
	TH1F *hIM_all;
	TH1F *hIM_bgd;
	TH1F *hIM_EG1cut;
	TH1F *hIM_EG2cut;
	TH1F *hIM_zcut;
	TH1F *hIM_OAcut;
	TH1F *hOpen_Angle;
	TH1F *hEta_OA_clean;
	TH1F *hPi0_OA_clean;
	TH1F *hRatio;
	TH1F *hRatio_clean;
	TH1F *hRatio_bgd;
	TH1F *hGamma1;
	TH1F *hGamma2;
	TH1F *hEGamma1;
	TH1F *hEGamma2;
	TH1F *hEGamma1_cl;
	TH1F *hEGamma2_cl;
	TH1F *hZvertex;
	TH1F *hZvertex_cl;
	TH1F *hIM1_clean;
	TH1F *hIM2_clean;
	TH1F *hIM3_clean;
	TH1F *hIM4_clean;
	TH1F *hIM5_clean;
	TH1F *hIM6_clean;
	TH1F *hIM7_clean;
	TH1F *hIM8_clean;
	TH1F *hIM9_clean;
	TH1F *hIM10_clean;
	TH1F *hIM11_clean;
	TH1F *hIM12_clean;
	TH1F *hIM1_all;
	TH1F *hIM2_all;
	TH1F *hIM3_all;
	TH1F *hIM4_all;
	TH1F *hIM5_all;
	TH1F *hIM6_all;
	TH1F *hIM7_all;
	TH1F *hIM8_all;
	TH1F *hIM9_all;
	TH1F *hIM10_all;
	TH1F *hIM11_all;
	TH1F *hIM12_all;
	TH2F *h2_M_OA;
	TH2F *h2_M_OA_clean;
	TH2F *h2_M_EG1;
	TH2F *h2_M_EG2;
	TH2F *h2_M_zv;
//
   Bool_t mDidInit, mDidBegin;                // internal flags
   StSpinInfo_t *mSpinInfo;                   // spin4 variable 5 and 10 are parallel; 6 and 9 are antiparallel new KK
   Float_t computeEsmdEnergy( Int_t seedIdx, Int_t width, EEmcElement_t* strips );
   Float_t computeChisq( Int_t seedIdx, EEmcElement_t* strips );

   ClassDef(MassSelector,1);
};

#endif

/*
 * $Id: $
 * $Log:$
 *
 *
 */
