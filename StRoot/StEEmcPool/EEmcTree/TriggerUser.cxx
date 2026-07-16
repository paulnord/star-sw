/* 
 * \author S. Gliske, Sept 2012
 *
 * See header for description.
 *
 */

#include "TriggerUser.h"

#include <assert.h>
#include <iostream>
#include "StRoot/StEEmcPool/EEmcTreeContainers/TrigSet.h"

TriggerUser::TriggerUser() : mRequireBoth(1), mSkipTriggers(0) {
   mTrigSetBranch[0] = mTrigSetBranch[1] = 0;
   mTrigSet[0] = mTrigSet[1] = 0;

   //   std::cout << "TriggerUser called" << std::endl;

};

TriggerUser::~TriggerUser(){
   for( Int_t i=0; i<2; ++i ){
      if( mTrigSetBranch[i] )
         delete mTrigSetBranch[i];
      if( mTrigSet[i] )
         delete mTrigSet[i];
   };
};


void TriggerUser::initTriggers( TTree* treePart1 ){
   if( !mSkipTriggers ){ 
      assert( treePart1 );
      //   std::cout << "initTriggers OK" << std::endl;

      TTree* trigTree = treePart1->GetFriend("trigTree");
      if( trigTree ){
   std::cout << "trigTriggers OK" << std::endl;
         treePart1->SetBranchAddress("hardwareTriggers", &mTrigSet[kHrd],  &mTrigSetBranch[kHrd] );
         trigTree->SetBranchAddress("trigSet", &mTrigSet[kSft],  &mTrigSetBranch[kSft] );

         std::cout << "TriggerUser -----> Using trigger tree rather than simulated triggers in part 1 <-----" << std::endl;
      } else {
         treePart1->SetBranchAddress("hardwareTriggers", &mTrigSet[kHrd],  &mTrigSetBranch[kHrd] );
         treePart1->SetBranchAddress("softwareTriggers", &mTrigSet[kSft],  &mTrigSetBranch[kSft] );

	 //   std::cout << "Hard & soft triggers" << std::endl;
      };

      assert( mTrigSetBranch[kHrd] );
      assert( mTrigSetBranch[kSft] );

      // If either is empty, then require "both" triggers to be
      // satisfied--otherwise the empty set will always make the event
      // pass the trigger.
      if( mRequestedTrigSet[kHrd].empty() || mRequestedTrigSet[kSft].empty() )
         mRequireBoth = 1;
      //   std::cout << "Require both " << mRequireBoth << std::endl;

      if( mRequestedTrigSet[kHrd].empty() && mRequestedTrigSet[kSft].empty() ){
         std::cout << "WARNING: no triggers requested!!!" << std::endl;
         std::cerr << "WARNING: no triggers requested!!!" << std::endl;

         // if both empty, no need to check both later, since both will
         // always pass
         mRequireBoth = 0;
      };
   };
   //   std::cout << "Require both " << mRequireBoth << std::endl;
};

Bool_t TriggerUser::passesTrigger( trigType_t type, Long64_t entry ){

   Bool_t passesTrigger = 1;

   //   std::cout << "passesTrigger " << passesTrigger << std::endl;

   if( !mSkipTriggers ){
      if( !mRequestedTrigSet[type].empty() || !mVetoTrigSet[type].empty() ){
         assert( mTrigSetBranch[type] );
         mTrigSetBranch[type]->GetEntry( entry );
         mTrigSet[type]->resync();

         Bool_t veto = 0;
         std::set< UInt_t >::const_iterator trigIter;

         if( !mVetoTrigSet[type].empty() )
            for( trigIter = mVetoTrigSet[type].begin(); trigIter != mVetoTrigSet[type].end() && !veto; ++trigIter )
               veto = mTrigSet[type]->isTrig( *trigIter );

         passesTrigger = 0;
         if( !veto ){
            passesTrigger = 1;

	    //	    std::cout << "passes trigger  " << passesTrigger<< std::endl;

            if( !mRequestedTrigSet[type].empty() ){
               passesTrigger = 0;

	       //	       std::cout << "does not pass trigger  " << passesTrigger<< std::endl;

               for( trigIter = mRequestedTrigSet[type].begin(); trigIter != mRequestedTrigSet[type].end() && !passesTrigger; ++trigIter )
                  passesTrigger = mTrigSet[type]->isTrig( *trigIter );

	       //	       std::cout << "passes trigger?  " << passesTrigger << std::endl;
            };
         };
      };
   };

   //   std::cout << "passes trigger- return  " << passesTrigger<< std::endl;

   return passesTrigger;
};

ClassImp( TriggerUser );
