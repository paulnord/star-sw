/* 
 * \author S. Gliske, Sept 2012
 *
 * See header for description.
 *
 */

#include "L2MockUp.h"
#include <TMath.h>
#include <vector>
#include <assert.h>
#include <iostream>


L2MockUp::L2MockUp() : mET0ht(0), mET0tp(0), mET0htBranch(0), mET0tpBranch(0), mHTthres(3.7), mTPthres(5.2) { /* */ };

L2MockUp::~L2MockUp(){
   if( mET0htBranch ) 
      delete mET0htBranch;

   if( mET0tpBranch ) 
      delete mET0tpBranch;

   if( mET0ht ) 
      delete mET0ht;

   if( mET0tp ) 
      delete mET0tp;
};

void L2MockUp::initL2MockUp( TTree* tree1 ){
   assert( tree1 );

   TTree* tree4 = tree1->GetFriend("part4");
   assert( tree4 );

   tree4->SetBranchAddress("htET0", &mET0ht,  &mET0htBranch );
   tree4->SetBranchAddress("tpET0", &mET0tp,  &mET0tpBranch );

   // correct for mispelling in the branch name
   if( !mET0tpBranch )
      tree4->SetBranchAddress("ptET0", &mET0tp,  &mET0tpBranch );

   assert( mET0htBranch );
   assert( mET0tpBranch );
};

Bool_t L2MockUp::eventPassesL2MockUp( Long64_t entry ) {
   assert( mET0htBranch );
   assert( mET0tpBranch );

   mET0htBranch->GetEntry( entry );
   mET0tpBranch->GetEntry( entry );

   assert( mET0ht );
   assert( mET0tp );

   Int_t n = mET0ht->GetSize();
   assert( n == mET0tp->GetSize() );

   Bool_t passed = 0;
   for( Int_t i=0; i<n && !passed; ++i )
      passed = ( mET0ht->At(i) > mHTthres && mET0tp->At(i) > mTPthres );

   return passed;
};

ClassImp( L2MockUp );
