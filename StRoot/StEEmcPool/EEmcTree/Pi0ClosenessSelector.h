/* 
 * \author S. Gliske, July 2012
 *
 * Plots distribution of distance in (phi,etaR) between multiple pi0s (using the list of MC parent particles) in the same event.
 *
 */

#ifndef _Pi0ClosenessSelector_H_
#define _Pi0ClosenessSelector_H_

#include <TSelector.h>
#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1F.h>

class Pi0ClosenessSelector : public TSelector {

public :
   Pi0ClosenessSelector( TTree *tree = 0 );
   virtual ~Pi0ClosenessSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

protected:
   TBranch *mPi0Branch;
   TClonesArray *mPi0Arr;

   TH1F *hDist, *hDistZoom;

   // flags
   Bool_t mInitialized, mBegan;

   // counts
   Int_t nPi0s, nPairsBelow;

private:
   ClassDef(Pi0ClosenessSelector,1);
};

#endif


/*
 * $Id: Pi0ClosenessSelector.h,v 1.1 2012/07/13 21:21:41 sgliske Exp $
 * $Log: Pi0ClosenessSelector.h,v $
 * Revision 1.1  2012/07/13 21:21:41  sgliske
 * many updates and new things
 *
 *
 * 
 */
