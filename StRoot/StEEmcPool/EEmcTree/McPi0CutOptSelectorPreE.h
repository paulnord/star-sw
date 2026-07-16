/* 
 * \author S. Gliske, June 2012
 *
 * Class for plotting eff and bkg frac vs cut on preshower or post
 * shower energy.  Uses cut on photon energy, and incrementally cuts
 * from pre and post showers:
 *
 * preshower1: cut on towers
 * preshower2: cut on towers, preshower1
 * postshower: cut on towers, preshower1 and 2
 * smd / tow: cut on towers, preshower1 and 2, and postshower
 *
 */

#ifndef _McPi0CutOptSelectorPreE_H_
#define _McPi0CutOptSelectorPreE_H_

#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>

#include <vector>
#include <string>
#include <list>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0TypeSolver.h"
#include "McPi0CutOptSelector.h"

class McPi0CutOptSelectorPreE : public McPi0CutOptSelector {

 public :
   enum cutType_t { PRE1_MAX, PRE2_MAX, POST_MAX, PRE1_RATIO, PRE2_RATIO, POST_RATIO, SMD_RATIO };

   McPi0CutOptSelectorPreE( cutType_t cutType = PRE1_MAX );
   virtual ~McPi0CutOptSelectorPreE();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);

 protected:
   cutType_t mCutType;
   Float_t mEthres, mEpre1max;

   TBranch *mMcEEmcEnergyBranch;
   TClonesArray *mMcEEmcEnergyArr;

   void cutFuncPre1max( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncPre2max( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncPostMax( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncPre1ratio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncPre2ratio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncPostRatio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void cutFuncSmdRatio( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );
   void (McPi0CutOptSelectorPreE::*mCutFunc)( Int_t thisPairType, EEmcHit_t *hit1, EEmcHit_t *hit2 );

   Bool_t checkMcPhoton( Int_t photonIdx, Int_t cutIdx );

   std::map< Int_t, Double_t > mSmdEmap;

 private:
   ClassDef(McPi0CutOptSelectorPreE,1);
};

#endif

/*
 * $Id: McPi0CutOptSelectorPreE.h,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: McPi0CutOptSelectorPreE.h,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/20 20:41:01  sgliske
 * creation
 *
 *
 * 
 */
