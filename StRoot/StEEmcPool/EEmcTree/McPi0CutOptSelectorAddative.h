/* 
 * \author S. Gliske, July 2012
 *
 * Class for plotting eff and bkg frac vs various cuts.  The cuts are:
 * 
 * 0. Merge the pi0s if delta R < 0.05 (only applied to rec, not gen)
 * 1. Epre1 < 40 MeV
 * 2. Esmd / Etow < 0.006
 * 3. pi0 eta in [1.086, 2]
 * 4. Vertex Z in +/- 150 cm
 * 5. at least 1 tower in event with ET0 > 1.5 GeV
 * 6. photons' E_T0 > 1.5 GeV
 * 7. Number of hits in the 6-18 used towers < 5
 * 8. both photons in the same sector
 *
 * Note, the cuts are addative, so cut #1 also includes cut #0, and
 * cut #2 also includes cuts #0 and #1.  Only cuts #1, #2, #3, and #6
 * are applied to the generated photons.
 *
 * All the above cuts also include cuts on the pi0 pT range (inherited
 * from the parent) and the photon energy.  The photon energy cut is
 * 1.5 GeV (IU), 2.0 GeV (TSIU) and 2.5 GeV (TSP).
 *
 * Note, cuts 0-2 are new cuts proposed to be used in the analysis,
 * cuts 3-4 are cuts previously used and may or may not be retained,
 * and cuts 5-8 are cuts which are expected to not be used any longer.  (As of July, 2012).
 *
 */

#ifndef _McPi0CutOptSelectorAddative_H_
#define _McPi0CutOptSelectorAddative_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>

#include <vector>

#include "Pi0TypeSolver.h"
#include "McPi0CutOptSelector.h"

class EEmcEnergy;

class McPi0CutOptSelectorAddative : public McPi0CutOptSelector {

 public :
   McPi0CutOptSelectorAddative();
   virtual ~McPi0CutOptSelectorAddative();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);

 protected:
   Float_t mEthres;

   TBranch *mVertexBranch, *mEnergyBranch;
   TVector3 *mVertex;
   EEmcEnergy_t *mEnergy;

   Pi0TypeSolver *mTypeSolver2;

   void addRec( Int_t cutIdx, Int_t thisPairType, Float_t M );
   Float_t getSechForTower( Int_t towIdx );

   std::vector< TH1F* > hMassSigA, hMassSigB, hMassBkgA, hMassBkgB, hMassRec;

 private:
   ClassDef(McPi0CutOptSelectorAddative,1);
};


inline void McPi0CutOptSelectorAddative::addRec( Int_t cutIdx, Int_t thisPairType, Float_t M ){

   hMassRec[cutIdx]->Fill( M );

   if( thisPairType == PI0_GOOD_PT )
      hMassSigA[cutIdx]->Fill( M );
   else
      hMassBkgA[cutIdx]->Fill( M );

   if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
      hMassSigB[cutIdx]->Fill( M );
   else
      hMassBkgB[cutIdx]->Fill( M );

   if( M > 0.1 && M < 0.2 ){
      ++mNumRec[cutIdx];

      if( thisPairType == PI0_GOOD_PT )
         ++mNumRecSigA[cutIdx];
      if( thisPairType != PHOTON_CONV && thisPairType != OTHER_PAIR )
         ++mNumRecSigB[cutIdx];
   };
};


#endif

/*
 * $Id: McPi0CutOptSelectorAddative.h,v 1.2 2012/07/21 04:44:39 sgliske Exp $
 * $Log: McPi0CutOptSelectorAddative.h,v $
 * Revision 1.2  2012/07/21 04:44:39  sgliske
 * update
 *
 * Revision 1.1  2012/07/20 21:29:51  sgliske
 * creation
 *
 *
 * 
 */
