/* 
 * Created by S. Gliske, June 2012
 *
 * Basic mass plots per PT, using the IU set of cuts.
 *
 * Should call this selector on the part 3 tree, assuming one has
 * added friends.  E.g., if the TTree pointers are part1, part2, and part3, one should do
 *
 * part3->AddFriend( part1, "part1" );
 * part3->AddFriend( part2, "part2" );
 *
 */

#ifndef _MassSelectorIU_H_
#define _MassSelectorIU_H_

#include "TSelector.h"
#include "TTree.h"
#include "TBranch.h"
#include "TClonesArray.h"
#include "TH1.h"
#include "TVector3.h"

#define NUMHISTS 8
#define NUMBRANCHES 5

class EEmcEnergy_t;
class EEmcHit_t;

class MassSelectorIU : public TSelector {

 public :
   MassSelectorIU( TTree *tree = 0 );
   virtual ~MassSelectorIU(){ /* */ };

   virtual void    Init(TTree *tree);
   virtual void    SlaveBegin(TTree *tree);
   virtual Bool_t  Process(Long64_t entry);
   virtual void    Terminate();
   virtual Int_t   Version() const { return 1; }

 private:
   TTree *mPart1, *mPart2, *mPart3;                               // pointers to TTrees of the various parts
   TBranch *mUsedBranch[NUMBRANCHES];                             // Used branches
   TClonesArray *mPi0Arr, *mHitArr, *mClusArr;                    // Clones Arrays
   TVector3* mVertex;
   EEmcEnergy_t *mEEmcEnergy;

   TH1F *hMass[NUMHISTS];

   Bool_t mDidInit, mDidBegin;                // internal flags

   Bool_t passesMinTowETGaus( EEmcHit_t* hit );

   static const Float_t mMidEtaPerEtaBin[12];


   ClassDef(MassSelectorIU,1);
};

#endif

/*
 * $Id: MassSelectorIU.h,v 1.1 2012/06/26 21:52:01 sgliske Exp $
 * $Log: MassSelectorIU.h,v $
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/22 19:29:46  sgliske
 * creation
 *
 *
 */
