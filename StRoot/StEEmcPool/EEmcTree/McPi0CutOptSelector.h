/* 
 * \author S. Gliske, June 2012
 *
 * Parent class for plotting eff and bkg frac vs cut values.  Child
 * class needs to set mCutVal array and then call
 * McPi0CutOptSelector::Init(...) in its init function and also set
 * mXtitle.
 *
 */

#ifndef _McPi0CutOptSelector_H_
#define _McPi0CutOptSelector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>

#include <vector>
#include <string>
#include <list>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0TypeSolver.h"

class McPi0CutOptSelector : public TSelector {

 public :
   McPi0CutOptSelector( TTree *tree = 0 );
   virtual ~McPi0CutOptSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setGenPTrange( Float_t low, Float_t high ){ mPTlow = low; mPThigh = high; };
   void setPTresolution( Float_t val ){ mPTres = val; };

 protected:
   TBranch *mMcPBranch, *mMcIBranch, *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch;
   TClonesArray *mMcPArr, *mMcIArr, *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;

   std::vector< Float_t > mNumGen, mNumRec, mNumRecSigA, mNumRecSigB, mCutVal;

   Float_t mPTlow, mPThigh, mPTres, mRthresT, mRthresM;

   Int_t mNumCuts;
   std::string mXtitle;

   std::list< McParticle_t* > mGenPi0s;
   std::list< EEmc2ParticleCandidate_t > mRecPairs;
   Pi0TypeSolver *mTypeSolver;

   void updateDaughterMap();
   std::map< McParticle_t*, std::pair< McParticle_t*, McParticle_t* > > mPi0daughterMap;
   Bool_t mUseDaughterMap, mSkipMassCut;

 private:
   ClassDef(McPi0CutOptSelector,1);
};

#endif

/*
 * $Id: McPi0CutOptSelector.h,v 1.3 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0CutOptSelector.h,v $
 * Revision 1.3  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/07/21 05:11:19  sgliske
 * updates and bug fixes
 *
 * Revision 1.1  2012/07/17 20:01:33  sgliske
 * updates
 *
 *
 * 
 */
