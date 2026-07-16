/* 
 * \author S. Gliske, March 2013
 *
 * Makes base x1 and x2 histograms
 *
 */

#ifndef _McPi0xBjSelector_H_
#define _McPi0xBjSelector_H_

#include <TChain.h>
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
#include <map>
#include <set>
#include <string>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"  // for linking with cons

#include "Pi0user.h"
#include "Pi0TypeSolver.h"
#include "TriggerUser.h"

class McPi0xBjSelector : public TSelector, public TriggerUser, public Pi0user {

 public :
   McPi0xBjSelector( TTree *tree = 0 );
   virtual ~McPi0xBjSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setPTresolution( Double_t val ){ mPTres = val; };
   void setRthresTyping( Double_t val ){ mRthresT = val; };
   void Add( const std::string& name, Int_t tried, Double_t sigma ){ mFileTriedSigmaMap[ name ] = std::make_pair( tried, sigma ); };

 protected:
   TChain *mChain;
   TBranch *mMcPBranch, *mX1Branch, *mX2Branch;
   TClonesArray *mMcPArr;
   Double_t mX1, mX2;

   Double_t mPTres, mRthresT;
   Double_t mTried[4], mTriedSigma[4];
   Int_t mPartonicPTbin;

   std::string mLastFileName;

   Pi0TypeSolver *mTypeSolver;

   std::map< std::string, std::pair< Int_t, Double_t > > mFileTriedSigmaMap;

   TH3D *hX1pTeta, *hX2pTeta, *hX1pTetaLog, *hX2pTetaLog;
   TH3D *hX1pTetaPer[4], *hX2pTetaPer[4], *hX1pTetaLogPer[4], *hX2pTetaLogPer[4];

 private:
   ClassDef(McPi0xBjSelector,1);
};

#endif

/*
 * $Id: McPi0xBjSelector.h,v 1.3 2013/03/28 19:09:03 sgliske Exp $
 * $Log: McPi0xBjSelector.h,v $
 * Revision 1.3  2013/03/28 19:09:03  sgliske
 * added log plot for x1
 *
 * Revision 1.2  2013/03/22 21:11:07  sgliske
 * creation
 *
 * Revision 1.1  2013/03/19 19:38:09  sgliske
 * creation
 *
 * 
 */
