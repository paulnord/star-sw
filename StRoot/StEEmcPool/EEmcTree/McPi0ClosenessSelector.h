/* 
 * \author S. Gliske, July 2012
 *
 * Plots distribution of distance in (phi,etaR) between multiple pi0s (using the list of MC parent particles) in the same event.
 *
 */

#ifndef _McPi0ClosenessSelector_H_
#define _McPi0ClosenessSelector_H_

#include <TSelector.h>
#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1F.h>

class McPi0ClosenessSelector : public TSelector {

public :
   McPi0ClosenessSelector( TTree *tree = 0 );
   virtual ~McPi0ClosenessSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

protected:
   TBranch *mMcPBranch, *mPi0Branch;
   TClonesArray *mMcPArr, *mPi0Arr;

   TH1F *hDist, *hDistZoom, *hGenClose, *hRecClose;

   // flags
   Bool_t mInitialized, mBegan;

   // counts
   Int_t nPi0s, nPairsBelow;

private:
   ClassDef(McPi0ClosenessSelector,1);
};

#endif


/*
 * $Id: McPi0ClosenessSelector.h,v 1.1 2012/07/13 21:21:41 sgliske Exp $
 * $Log: McPi0ClosenessSelector.h,v $
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 *
 * 
 */
