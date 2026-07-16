/* 
 * \author S. Gliske, June 2012
 *
 * Makes MC templates and kin distributions.
 *
 */

#ifndef _McPi0TemplateSelector_H_
#define _McPi0TemplateSelector_H_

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

class McPi0TemplateSelector : public TSelector, public TriggerUser, public Pi0user {

 public :
   McPi0TemplateSelector( TTree *tree = 0 );
   virtual ~McPi0TemplateSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   void setPTresolution( Double_t val ){ mPTres = val; };
   void setRthresTyping( Double_t val ){ mRthresT = val; };
   void Add( const std::string& name, Int_t tried, Double_t sigma ){ mFileTriedSigmaMap[ name ] = std::make_pair( tried, sigma ); };

 protected:
   TChain *mChain;
   TBranch *mMcPBranch;
   TClonesArray *mMcPArr;

   Double_t mPTres, mRthresT;
   Double_t mTried[4], mTriedSigma[4];
   Int_t mPartonicPTbin;

   std::string mLastFileName;

   Pi0TypeSolver *mTypeSolver;

   std::map< std::string, std::pair< Int_t, Double_t > > mFileTriedSigmaMap;

   TH2D *hM[NUM_PAIR_TYPES], *hE[NUM_PAIR_TYPES], *hZ[NUM_PAIR_TYPES], *hEta[NUM_PAIR_TYPES], *hVertZ[NUM_PAIR_TYPES];
   TH3D *hMpTeta[NUM_PAIR_TYPES], *hMpTphiS[2][NUM_PAIR_TYPES], *hMxFphiS[2][NUM_PAIR_TYPES];

   TH2D *hMper[4][NUM_PAIR_TYPES], *hEper[4][NUM_PAIR_TYPES], *hZper[4][NUM_PAIR_TYPES], *hEtaPer[4][NUM_PAIR_TYPES], *hVertZper[4][NUM_PAIR_TYPES];  // results per partonic pT
   TH3D *hMpTetaPer[4][NUM_PAIR_TYPES], *hMpTphiSper[4][2][NUM_PAIR_TYPES], *hMxFphiSper[4][2][NUM_PAIR_TYPES];

 private:
   ClassDef(McPi0TemplateSelector,2);
};

#endif

/*
 * $Id: McPi0TemplateSelector.h,v 1.15 2012/12/04 22:34:23 sgliske Exp $
 * $Log: McPi0TemplateSelector.h,v $
 * Revision 1.15  2012/12/04 22:34:23  sgliske
 * updates
 *
 * Revision 1.14  2012/11/29 18:20:04  sgliske
 * update
 *
 * Revision 1.13  2012/11/26 22:20:51  sgliske
 * Updated to have 3D histos, so can be used for A_N and A_LL and cross section
 *
 * Revision 1.12  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.11  2012/10/17 16:43:37  sgliske
 * now using Pi0user class
 *
 * Revision 1.10  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.9  2012/09/19 19:58:46  sgliske
 * added parents: TriggerUser and L2MockUp
 *
 * Revision 1.8  2012/09/19 14:49:29  sgliske
 * update CVS before major revision
 *
 * Revision 1.7  2012/09/05 19:26:42  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.6  2012/08/28 15:55:25  sgliske
 * finished implementing new method of combining runs
 *
 * Revision 1.5  2012/08/27 22:21:48  sgliske
 * working on implementing new method of combining runs
 *
 * Revision 1.4  2012/08/22 18:14:12  sgliske
 * Includes TrigTree and user set z-position cuts
 *
 * Revision 1.3  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.2  2012/08/01 21:34:22  sgliske
 * update
 *
 * Revision 1.1  2012/07/24 19:18:53  sgliske
 * update
 *
 * 
 */
