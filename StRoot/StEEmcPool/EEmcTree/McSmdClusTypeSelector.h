/* 
 * \author S. Gliske, June 2012
 *
 * Assign "type" to each reconstructed SMD cluster and make
 * associations between reconstructed clusters and McParticles
 * incident on the end cap.
 *
 */

#ifndef _McSmdClusTypeSelector_H_
#define _McSmdClusTypeSelector_H_

#include <TSelector.h>
#include <TTree.h>
#include <TBranch.h>
#include <TClonesArray.h>
#include <TH1F.h>

class McSmdClusTypeSelector : public TSelector {

public :
   McSmdClusTypeSelector( TTree *tree = 0 );
   virtual ~McSmdClusTypeSelector(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

   // Set maximum distance (in strip numbers) between MC and cluster
   // to allow association.
   void setDist( Float_t val ){ mDist = val; };

   // identification of the cluster
   enum clusType_t {
      ONE_TO_ONE,    // one to one match, gen to rec
      SPLIT,         // split cluster
      MERGE,         // merged clusters
      NO_MATCH,      // no match
      NUM_CLUS_TYPES };   // total number of types--used for indexing

protected:
   // containers to hold the associations and types
   std::vector< std::vector< Int_t > > mGenPerRec, mRecUperGen, mRecVperGen;
   std::vector< Int_t > mClusType;

   TBranch *mClusBranch, *mMcIBranch, *mMcPBranch;  // clusters, MC incident, MC parents 
   TClonesArray *mClusArr, *mMcIArr, *mMcPArr;

   TH1F *hClusType;

   // parameters
   Float_t mDist; // maximum distance between MC and cluster to allow association.

   // flags
   Bool_t mInitialized, mBegan;

private:
   ClassDef(McSmdClusTypeSelector,1);
};

#endif

/*
 * $Id: McSmdClusTypeSelector.h,v 1.1 2012/06/26 21:52:01 sgliske Exp $
 * $Log: McSmdClusTypeSelector.h,v $
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.6  2012/06/26 21:42:52  sgliske
 * updated from ANL copy
 *
 * 
 */
