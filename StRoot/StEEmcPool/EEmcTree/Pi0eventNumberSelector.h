/* 
 * \author S. Gliske, Aug 2012
 *
 * Selector for making M vs other variable plots, with spin sorting.  Used in
 * computing the final cross section and spin asymmetry results.
 *
 */

#ifndef _Pi0eventNumberSelector_H_
#define _Pi0eventNumberSelector_H_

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

class Pi0eventNumberSelector : public TSelector, public TriggerUser, public Pi0user {

 public:
   Pi0eventNumberSelector( TTree *tree = 0 );
   virtual ~Pi0eventNumberSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setMassRange( Double_t lower, Double_t upper ){ mLowerMass = lower; mUpperMass = upper; };

 protected:
   Int_t mFileNumber;
   Double_t mLowerMass, mUpperMass;

 private:
   ClassDef(Pi0eventNumberSelector,1);
};


#endif

/*
 * $Id: Pi0eventNumberSelector.h,v 1.1 2013/01/02 19:36:46 sgliske Exp $
 * $Log: Pi0eventNumberSelector.h,v $
 * Revision 1.1  2013/01/02 19:36:46  sgliske
 * creation
 *
 *
 */
