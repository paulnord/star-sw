/* 
 * \author S. Gliske, Aug 2012
 *
 * Selector for making M vs PT plots, with spin sorting.  Used in
 * computing the final cross section and A_LL results.
 *
 */

#ifndef _Pi0spinMpTSelector_H_
#define _Pi0spinMpTSelector_H_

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

class StSpinInfo_t;

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"
#include "TriggerUser.h"
#include "Pi0user.h"

class Pi0spinMpTSelector : public TSelector, public TriggerUser, public Pi0user {

 public :
   Pi0spinMpTSelector( TTree *tree = 0 );
   virtual ~Pi0spinMpTSelector();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

 protected:

   TH2F *hM_tot, *hM_s5, *hM_s6, *hM_s9, *hM_s10, *hMpTA, *hMpTB;
   TH2F *hMeta[nBinsPT];

 private:
   ClassDef(Pi0spinMpTSelector,1);
};

#endif

/*
 * $Id: Pi0spinMpTSelector.h,v 1.9 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0spinMpTSelector.h,v $
 * Revision 1.9  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.8  2012/10/17 18:45:02  sgliske
 * now using Pi0user class
 *
 * Revision 1.7  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.6  2012/10/09 03:52:52  sgliske
 * updates
 *
 * Revision 1.5  2012/09/21 22:32:14  sgliske
 * update
 *
 * Revision 1.4  2012/09/05 19:26:43  sgliske
 * added bXing cut for data and BBC time bin for MC
 *
 * Revision 1.3  2012/08/10 22:23:56  sgliske
 * updates
 *
 * Revision 1.2  2012/08/07 04:31:43  sgliske
 * update
 *
 * Revision 1.1  2012/08/06 18:14:25  sgliske
 * creation
 *
 * 
 */
