/* 
 * \author S. Gliske, December 2012
 *
 * Computes the trigger efficiency, conditioned upon the relevant Pythia and BFC filter efficiencies.
 *
 * This selector uses the McEEmcTree and the triggers from part 1 of the EEmcTree.
 *
 */

#ifndef _TrigEffSelector_H_
#define _TrigEffSelector_H_

#include <TChain.h>
#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1.h>
#include <TH2.h>
#include <TSelector.h>

#include <vector>
#include <string>
#include <list>
#include <map>
#include <set>
#include <string>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"

#include "TriggerUser.h"

class TrigEffSelector : public TSelector, public TriggerUser {

 public :
   TrigEffSelector( TTree *tree = 0 );
   virtual ~TrigEffSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void Add( const std::string& name, Int_t trials, Double_t sigma ){ mFileLumiMap[ name ] = std::make_pair( trials, sigma ); };

 protected:
   TChain *mChain;
   TBranch *mMcPBranch;
   TClonesArray *mMcPArr;

   Int_t mPartonicPTbin;
   Int_t mTrials[5];
   Double_t mTrialSigma[5];

   std::map< std::string, std::pair< Int_t, Double_t > > mFileLumiMap;

   TH2D *hTrigY[2][5], *hTrigYrelErr[2][5];
   TH1D *hLumi, *hSigma, *hTrials;

   static const Int_t nBinsPT;
   static const Double_t mPTbins[];

   static const Int_t nBinsEta;
   static const Double_t mEtaBins[];

 private:
   ClassDef(TrigEffSelector,1);
};

#endif

/*
 * $Id: TrigEffSelector.h,v 1.1 2012/12/10 17:40:56 sgliske Exp $
 * $Log: TrigEffSelector.h,v $
 * Revision 1.1  2012/12/10 17:40:56  sgliske
 * Replaced McPi0YSelector with TrigEffSelector
 *
 * 
 */
