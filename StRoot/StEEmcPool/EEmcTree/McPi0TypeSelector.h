/* 
 * \author S. Gliske, June 2012
 *
 * Makes plots for assigned "types" for each pair (pi0 candidate)
 *
 */

#ifndef _McPi0TypeSelector_H_
#define _McPi0TypeSelector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>

#include "Pi0TypeSolver.h"

class McPi0TypeSelector : public TSelector {

public :
   McPi0TypeSelector( TTree *tree = 0 );
   virtual ~McPi0TypeSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setPTrange( Float_t low, Float_t high ){ mPTlow = low; mPThigh = high; };
   void setPTresolution( Float_t val ){ mPTthres = val; };
   void setEthres( Float_t val ){ mElow = val; };
   void skipSomeCuts( Bool_t doIt ){ mSkipSomeCuts = doIt; };

protected:
   TBranch *mMcPBranch, *mClusBranch, *mHitBranch, *mPi0Branch, *mPhotonBranch;
   TClonesArray *mMcPArr, *mClusArr, *mHitArr, *mPi0Arr, *mPhotonArr;

   TH1F *hPi0TypeFewCuts, *hPi0TypeAllCuts;
   TH1F *hMass[ NUM_PAIR_TYPES+1 ];
   TH1F *hZ[ NUM_PAIR_TYPES+1 ];
   TH2F *hMvsD[ NUM_PAIR_TYPES+1 ];
   TH1F *hEsmdRatio1[ NUM_PAIR_TYPES+1 ];
   TH1F *hEsmdRatio2[ NUM_PAIR_TYPES+1 ];

   Float_t mPTlow, mPThigh, mElow, mPTthres, mRthresM, mRthresT;
   Bool_t mSkipSomeCuts;   

   Bool_t mInitialized, mBegan;

private:
   ClassDef(McPi0TypeSelector,2);
};

#endif

/*
 * $Id: McPi0TypeSelector.h,v 1.4 2012/07/17 20:01:34 sgliske Exp $
 * $Log: McPi0TypeSelector.h,v $
 * Revision 1.4  2012/07/17 20:01:34  sgliske
 * updates
 *
 * Revision 1.3  2012/07/13 21:56:11  sgliske
 * cleaned up so all compiles nice
 *
 * Revision 1.2  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
