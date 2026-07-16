/* 
 * \author S. Gliske, June 2012
 *
 * Class for plotting eff and bkg frac vs cut on photon energy.
 *
 */

#ifndef _McPi0CutOptSelectorGammaE_H_
#define _McPi0CutOptSelectorGammaE_H_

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

class McPi0CutOptSelectorGammaE : public McPi0CutOptSelector {

 public :
   McPi0CutOptSelectorGammaE( TTree *tree = 0 );
   virtual ~McPi0CutOptSelectorGammaE();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);

 protected:

 private:
   ClassDef(McPi0CutOptSelectorGammaE,1);
};

#endif

/*
 * $Id: McPi0CutOptSelectorGammaE.h,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: McPi0CutOptSelectorGammaE.h,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/07/17 20:01:33  sgliske
 * updates
 *
 *
 * 
 */
