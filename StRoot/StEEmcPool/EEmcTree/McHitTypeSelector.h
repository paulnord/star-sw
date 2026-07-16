/* 
 * \author S. Gliske, June 2012
 *
 * Assign "type" and PID to each reconstructed hit (u/v cluster
 * pairing + energy from towers).
 *
 */

#ifndef _McHitTypeSelector_H_
#define _McHitTypeSelector_H_

#include <TSelector.h>
#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1F.h>

#include "McSmdClusTypeSelector.h"

class McHitTypeSelector : public McSmdClusTypeSelector {

public :
   McHitTypeSelector( TTree *tree = 0 );
   virtual ~McHitTypeSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);

   // identification of the hit
   // Note, if multipe types
   enum clusType_t {
      MISMATCHED_HIT,    // u and v clusters, neither cluster is NO_MATCH but they not share a common McTrack
      ONE_TO_ONE_HIT,    // Common McTrack, and both clusters have type ONE_TO_ONE
      SPLIT_HIT,         // Common McTrack, and cluster types are SPLIT and ONE_TO_ONE
      DOUBLE_SPLIT_HIT,  // Common McTrack, and cluster types are SPLIT and SPLIT
      MERGE_HIT,         // Common McTrack, and cluster types are MERGE and ONE_TO_ONE
      OTHER_HIT,         // Common McTrack, but other cluster type combination
      UNMATCHED_HIT,     // at least one of hits were not matched
      NUM_HIT_TYPES };   // total number of types--used for indexing

protected:
   // container to hold the types
   std::vector< Int_t > mHitType, mPID;

   TBranch *mHitBranch;
   TClonesArray *mHitArr;

   TH1F *hHitType, *hHitPID;

private:
   ClassDef(McHitTypeSelector,1);
};

#endif

/*
 * $Id: McHitTypeSelector.h,v 1.1 2012/06/26 21:52:01 sgliske Exp $
 * $Log: McHitTypeSelector.h,v $
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.4  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
