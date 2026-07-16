/* 
 * \author S. Gliske, Oct 2012
 *
 * Compare simu-L2 with mock up L2
 *
 */

#ifndef _L2TrigCompSelector_H_
#define _L2TrigCompSelector_H_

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

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include "TriggerUser.h"
#include "L2MockUp.h"

class L2TrigCompSelector : public TSelector, public TriggerUser, public L2MockUp {

 public :
   L2TrigCompSelector( TTree *tree = 0 );
   virtual ~L2TrigCompSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

 protected:
   TH1D *hHTpass, *hTPpass, *hHTfail, *hTPfail;
   TH2D *h2Dpass, *h2Dfail;
   Int_t nMock, nSimu, nBoth, nNeither;

 private:
   ClassDef(L2TrigCompSelector,1);
};

#endif

/*
 * $Id: L2TrigCompSelector.h,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: L2TrigCompSelector.h,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/10/02 22:23:32  sgliske
 * update
 *
 * 
 */
