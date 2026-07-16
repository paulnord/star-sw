/* 
 * \author S. Gliske, June 2012
 *
 *  Assign "types" for each pair (pi0 candidate)
 *
 */

#ifndef _McPairTypeSelector_H_
#define _McPairTypeSelector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>

#include "McHitTypeSelector.h"

class McPairTypeSelector : public McHitTypeSelector {

public :
   McPairTypeSelector( TTree *tree = 0 );
   virtual ~McPairTypeSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   enum pairType_t {
      PI0_1TO1,         // both hits 1-1, both hits are photons from the decay of a common pi0 (best signal)
      PI0_1MISMATCHED,  // one hit 1-1, one MISMATCHED_HIT, both hits are photons from the decay of a common pi0
      PI0_1SPLIT,       // one hit 1-1, one SPLIT_HIT, both hits are photons from the decay of a common pi0
      PI0_1MERGE,       // one hit 1-1, one MERGE_HIT, both hits are photons from the decay of a common pi0
      PI0_1OTHER,       // one hit 1-1, one OTHER_HIT, both hits are photons from the decay of a common pi0
      PI0_1CONV,        // one hit PID=1 with type ONE_TO_ONE_HIT or MERGE_HIT, other hit PID=2 or 3, any type, parent of lepton and the photon from common pi0
      PI0_MISMATCHED,   // At least one of the hits is MISMATCHED_HIT, and at least 3 of the 4 clusters are from common pi0, at least one cluster from each photon.
      PHOTON_CONV,      // one hit PID=2, other hit PID=3, common photon parent, any hit types
      GAMMA_GAMMA_COMB, // both hits identified as photons, but not from a common pi0
      PURE_SPLIT,       // both hits have PID, and the 1-1 cluster of each hit is associated with same parent.
      FAIL,             // decayed photon and the e+e- pair all present
      OTHER,            // all else
      NUM_PAIR_TYPES
   };

   void setPTrange( Float_t low, Float_t high ){ mPTlow = low; mPThigh = high; };
   void setEthres( Float_t val ){ mElow = val; };

protected:
   // containers to hold the types
   std::vector< Int_t > mPairType;

   TBranch *mPairBranch;
   TClonesArray *mPairArr;

   TH1F *hPairTypeFewCuts, *hPairTypeAllCuts;
   TH1F *hMass[ NUM_PAIR_TYPES+1 ];
   TH1F *hZ[ NUM_PAIR_TYPES+1 ];
   TH2F *hMvsD[ NUM_PAIR_TYPES+1 ];
   Float_t mPTlow, mPThigh, mElow;
   
private:
   ClassDef(McPairTypeSelector,1);
};

#endif

/*
 * $Id: McPairTypeSelector.h,v 1.2 2012/07/17 20:01:33 sgliske Exp $
 * $Log: McPairTypeSelector.h,v $
 * Revision 1.2  2012/07/17 20:01:33  sgliske
 * updates
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.5  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
