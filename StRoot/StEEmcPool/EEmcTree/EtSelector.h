/* 
 * \author S. Gliske, Oct 2012
 *
 * Compare simu-L2 with mock up L2
 *
 */

#ifndef _EtSelector_H_
#define _EtSelector_H_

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

class EEmcEnergy_t;

class EtSelector : public TSelector, public TriggerUser, public L2MockUp {

 public :
   EtSelector( TTree *tree = 0 );
   virtual ~EtSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setVertZrange( Double_t vertZlow, Double_t vertZhigh ){ mVertZlow = vertZlow; mVertZhigh = vertZhigh; };

 protected:
   TBranch* mEnergyBranch, *mVertexBranch;
   EEmcEnergy_t* mEnergy;
   TVector3 *mVertex;

   Double_t mVertZlow, mVertZhigh;

   TH1D *hEThrd, *hETsimu, *hETmock, *hETboth, *hTowIdxSimuNOTmock, *hTowIdxMockNOTsimu, *hMaxEThrd, *hMaxETsimu, *hMaxETratio;
   TH2D *hMaxETvsRatio;
   Int_t nMock, nSimu, nBoth, nNeither;

   static const Float_t mEta[];

 private:
   ClassDef(EtSelector,1);
};

#endif

/*
 * $Id: EtSelector.h,v 1.3 2012/11/26 20:21:35 sgliske Exp $
 * $Log: EtSelector.h,v $
 * Revision 1.3  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.1  2012/10/09 19:33:16  sgliske
 * first commited
 *
 * 
 */
