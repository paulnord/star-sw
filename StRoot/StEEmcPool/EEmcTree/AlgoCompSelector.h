/* 
 * Selector to compare two algorithms on an event by event level.
 *
 * Note: assumes it will be only used once per instance, otherwise
 * need clean things up in the terminate function.
 *
 * Call this selector on part1.  Expects parts 2 and 3 for each
 * algorithm to be fiends of part 1, with names "part2a", "part3a",
 * "part2b", "part3b".  The 'a' and 'b' specify the two algorithms.
 * See runAlgoCompSelector.C for an example.
 *
 * Note: only cuts on PT and hit energy implemented so far.
 *
 */

#ifndef _AlgoCompSelector_H_
#define _AlgoCompSelector_H_

#include "TTree.h"
#include "TSelector.h"
#include "TH1.h"
#include "TH2.h"
#include "TClonesArray.h"

class AlgoCompSelector : public TSelector {

public :
   AlgoCompSelector( TTree *tree = 0 );
   virtual ~AlgoCompSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

   void setPTthres( Float_t val );
   void setEthres( Float_t val );

private:
   TTree *mPart1, *mPart2[2], *mPart3[2];     // pointers to TTrees of the various parts
   TBranch *mPhotonBranch[2];                 // Used branches
   TClonesArray *mPhotonArray[2];             // To point to the array in the tree

   Float_t mEthres, mPTthres;                 // for cuts

   TH2F *hNumPhotons2D;                       // the histogram to create

   Bool_t mDidInit, mDidBegin;                // internal flags

   ClassDef(AlgoCompSelector,1);
};

#endif

/*
 * $Id: AlgoCompSelector.h,v 1.1 2012/06/26 21:52:00 sgliske Exp $
 * $Log: AlgoCompSelector.h,v $
 * Revision 1.1  2012/06/26 21:52:00  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/21 16:17:40  sgliske
 * creation
 *
 * 
 */
