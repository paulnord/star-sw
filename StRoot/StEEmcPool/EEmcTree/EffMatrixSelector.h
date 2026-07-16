/* 
 * \author S. Gliske, June 2012
 *
 * Parent class for plotting eff and bkg frac vs cut values.  Child
 * class needs to set mCutVal array and then call
 * EffMatrixSelector::Init(...) in its init function and also set
 * mXtitle.
 *
 */

#ifndef _EffMatrixSelector_H_
#define _EffMatrixSelector_H_

#include <TChain.h>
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
#include <map>
#include <string>
#include <set>

#include "StRoot/StEEmcPool/EEmcTreeContainers/McParticle.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include "Pi0user.h"
#include "Pi0TypeSolver.h"
#include "TriggerUser.h"

class TrigSet;

class EffMatrixSelector : public TSelector, public TriggerUser, public Pi0user {

 public :
   EffMatrixSelector( TTree *tree = 0 );
   virtual ~EffMatrixSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setRthresAssoc( Double_t val ){ mAssocThres = val; };  // threshold for associating gen w/ rec
   void Add( const std::string& name, Int_t tried, Double_t sigma ){ mFileTriedSigmaMap[ name ] = std::make_pair( tried, sigma ); };

   void setEscale( Double_t val ){ mEscale = val; };
   void setPeakWindow( Double_t low, Double_t high ){ mMassPeakLower = low; mMassPeakUpper = high; };

 protected:
   TChain *mChain;
   TBranch *mMcPBranch;
   TClonesArray *mMcPArr;

   Double_t mAssocThres, mMassPeakLower, mMassPeakUpper, mEscale;
   Double_t mTried[4], mTriedSigma[4];
   Int_t mPartonicPTbin;

   std::string mLastFileName;

   std::map< std::string, std::pair< Int_t, Double_t > > mFileTriedSigmaMap;

   TH2D *hEffMatrix, *hEffMatrixPer[4];

   static const Char_t mPTbinLabels[11][50];

   Int_t getPTbin( Double_t pT ) const;

 private:
   ClassDef(EffMatrixSelector,1);
};

#endif

/*
 * $Id: EffMatrixSelector.h,v 1.10 2012/11/26 20:21:35 sgliske Exp $
 * $Log: EffMatrixSelector.h,v $
 * Revision 1.10  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.9  2012/10/17 18:06:44  sgliske
 * now using Pi0user class
 *
 * Revision 1.8  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.7  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.6  2012/09/06 15:36:55  sgliske
 * Major update:
 * - new lumi/cross section weighting across pT bins
 * - includes trigger cuts
 * - updated other cuts
 * - includes BBC time bin cuts
 * - scale factor from fitting routine
 * - option to set peak range
 *
 * Revision 1.5  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.4  2012/08/09 19:06:38  sgliske
 * added uncertainty calculation
 *
 * Revision 1.3  2012/08/02 20:32:34  sgliske
 * upates
 *
 * Revision 1.2  2012/08/01 22:14:24  sgliske
 * update
 *
 * Revision 1.1  2012/08/01 21:34:13  sgliske
 * creation
 *
 * 
 */
