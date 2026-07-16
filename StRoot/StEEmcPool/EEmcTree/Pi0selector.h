#ifndef _Pi0selector_H_
#define _Pi0selector_H_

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

class Pi0selector : public TSelector, public TriggerUser, public Pi0user {

 public :
   Pi0selector( TTree *tree = 0 );
   virtual ~Pi0selector();

   void disableTriggerCut() { mUseTriggerCut = false; }
   void enableGetNTowers() { mGetNTowers = true; } // this boolean defaults to false. enabling it slows down the process quite a bit.
   
   virtual void Init(TTree *tree);
   virtual Bool_t Process(Long64_t entry);
   virtual void Terminate();
   virtual Int_t Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

 protected:
   // for disabling the trigger cut & nTowers
   Bool_t mUseTriggerCut, mGetNTowers;
   // histograms, pi0 IM
   TH1F *hIM_pi0_all, *hIM_pi0_cut, *hIM_pi0_cut_wide, *hIM_pi0_cut_mid;
   // pi0 PT
   TH1F *hPT_pi0_all, *hPT_pi0_cut;
   // nTowers
   TH1F *hNTowers_all, *hNTowers_mass_cut;
 private:
   ClassDef(Pi0selector,1);
};

#endif
