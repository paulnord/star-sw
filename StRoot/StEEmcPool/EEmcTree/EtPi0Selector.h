/* 
 * \author S. Gliske, Oct 2012
 *
 * ET spectrum vs. pi0 pT
 *
 */

#ifndef _EtPi0Selector_H_
#define _EtPi0Selector_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>
#include <TVector3.h>

#include <vector>
#include <string>
#include <list>

#include "Pi0user.h"
#include "TriggerUser.h"

class EEmcEnergy_t;

class EtPi0Selector : public TSelector, public TriggerUser, public Pi0user {

 public :
   EtPi0Selector( TTree *tree = 0 );
   virtual ~EtPi0Selector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

 protected:
   TBranch* mEnergyBranch;
   EEmcEnergy_t* mEnergy;

   // will redefine 0th bin as the sum of other bins
   TH1D *hMaxET[nBinsPT], *hMaxETratio[nBinsPT], *hPT;
   TH2D *hMaxETvsRatio[nBinsPT];

   static const Float_t mEta[];

 private:
   ClassDef(EtPi0Selector,1);
};

#endif

/*
 * $Id: EtPi0Selector.h,v 1.1 2012/10/12 15:07:28 sgliske Exp $
 * $Log: EtPi0Selector.h,v $
 * Revision 1.1  2012/10/12 15:07:28  sgliske
 * creation
 *
 * 
 */
