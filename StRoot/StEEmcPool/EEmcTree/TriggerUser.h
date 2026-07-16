/* 
 * \author S. Gliske, Sept 2012
 *
 * Parent class for selectors using the software and hardware triggers
 * in Part 1 of the EEmcTree.
 *
 */

#ifndef _TriggerUser_H_
#define _TriggerUser_H_

#include <TTree.h>
#include <TBranch.h>
#include <set>
class TrigSet;

class TriggerUser  {

 public :
   TriggerUser();
   virtual ~TriggerUser();

   void addHardwareTrigger( UInt_t id );
   void addSoftwareTrigger( UInt_t id );

   void addHardwareTriggerVeto( UInt_t id );   // note: both hardware and software vetos are always applied
   void addSoftwareTriggerVeto( UInt_t id );

   void requireEitherTrigger();   // either hardware or software trigger will do
   void requireBothTriggers();    // must statistfy both hardware and software trigger

   void skipTriggers( Bool_t doIt = 1 ){ mSkipTriggers = doIt; };

 protected:
   void initTriggers( TTree* treePart1 );
   Bool_t eventPassesTrigger( Long64_t entry );

   enum trigType_t { kHrd = 0, kSft = 1 };
   Bool_t passesTrigger( trigType_t type, Long64_t entry );

 private:
   TBranch* mTrigSetBranch[2];
   TrigSet* mTrigSet[2];

   Bool_t mRequireBoth, mSkipTriggers;
   std::set< UInt_t > mRequestedTrigSet[2], mVetoTrigSet[2];


   ClassDef( TriggerUser, 0 )
};

// inline functions

inline void TriggerUser::addHardwareTrigger( UInt_t id ){ mRequestedTrigSet[kHrd].insert(id); };
inline void TriggerUser::addSoftwareTrigger( UInt_t id ){ mRequestedTrigSet[kSft].insert(id); };

inline void TriggerUser::addHardwareTriggerVeto( UInt_t id ){ mVetoTrigSet[kHrd].insert(id); };
inline void TriggerUser::addSoftwareTriggerVeto( UInt_t id ){ mVetoTrigSet[kSft].insert(id); };

inline void TriggerUser::requireEitherTrigger(){ mRequireBoth = 0; };   // either hardware or software trigger will do
inline void TriggerUser::requireBothTriggers(){ mRequireBoth = 1; };     // must statistfy both hardware and software trigger

inline Bool_t TriggerUser::eventPassesTrigger( Long64_t entry ){
   return ( mRequireBoth ? ( passesTrigger(kHrd,entry) && passesTrigger(kSft,entry) ) : ( passesTrigger(kHrd,entry) || passesTrigger(kSft,entry) ) );
};

#endif
