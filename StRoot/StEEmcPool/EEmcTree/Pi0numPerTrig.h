/* 
 * \author S. Gliske, Oct 2012
 *
 * Selector to count number of pi0 candidates, passing cuts, and
 * number of events with triggers.
 *
 */

#ifndef _Pi0numPerTrig_H_
#define _Pi0numPerTrig_H_

#include <TSelector.h>

#include "TriggerUser.h"
#include "Pi0user.h"

class Pi0numPerTrig : public TSelector, public TriggerUser, public Pi0user {

 public :
   Pi0numPerTrig( TTree *tree = 0 );
   virtual ~Pi0numPerTrig();

   virtual void    Init(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 2; }  // 0 - won't run, 1 - won't use init, 2 - works like expected (begin, slave begin, init)

   Int_t getNumPi0s(){ return nPi0s; };
   Int_t getNumTrig(){ return nTrig; };

 protected:

   Int_t nPi0s, nTrig;

 private:
   ClassDef(Pi0numPerTrig,1);
};

#endif

/*
 * $Id: Pi0numPerTrig.h,v 1.1 2012/11/20 16:53:32 sgliske Exp $
 * $Log: Pi0numPerTrig.h,v $
 * Revision 1.1  2012/11/20 16:53:32  sgliske
 * creation
 *
 * 
 */
