/* 
 * \author S. Gliske, Oct 2012
 *
 * For description, see header.
 *
 */

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <iostream>
using std::cout;
using std::endl;

#include "Pi0numPerTrig.h"

// constants

// Constructor: initialize all the pointers to zero.
Pi0numPerTrig::Pi0numPerTrig( TTree *) :
   TriggerUser(), Pi0user(), nPi0s(0), nTrig(0) {

   requireBxingCut(1);

   // nothing else to do
};

Pi0numPerTrig::~Pi0numPerTrig(){
   // nothing to do
};

// Initialize
void Pi0numPerTrig::Init( TTree* tree1 ){
   //cout << "Pi0numPerTrig::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );

   nPi0s = nTrig = 0;

   //cout << "-----> COMPLETED Pi0numPerTrig::Init( TTree* tree1 )" << endl;
};

// process each entry
Bool_t Pi0numPerTrig::Process(Long64_t entry) {

   // check trigger and jump out now (with no error) if it fails
   if( !eventPassesTrigger( entry ) )
      return kTRUE;

   ++nTrig;

   // get pi0s
   assert( getPi0s(entry) == 0 );

   // jump out now if no pi0s this event
   if( mPairVec.empty() )
      return kTRUE;

   // iterate over rec pairs and fill histograms
   std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::iterator pairIter;

   for( pairIter = mPairVec.begin(); pairIter != mPairVec.end(); ++pairIter ){
      const EEmc2ParticleCandidate_t* recPair = pairIter->first;
      Double_t pT = recPair->PT;

      if( recPair->M > 0.1 && recPair->M < 0.2 && pT > 5 && pT < 16 )
         ++nPi0s;
   };

   // no errors
   return kTRUE;
};

void Pi0numPerTrig::Terminate(){
   //cout << "Numbers: " << nPi0s << ' ' << nTrig << endl;
};

ClassImp(Pi0numPerTrig);

/*
 * $Id: Pi0numPerTrig.cxx,v 1.2 2012/11/26 20:21:36 sgliske Exp $
 * $Log: Pi0numPerTrig.cxx,v $
 * Revision 1.2  2012/11/26 20:21:36  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/11/20 16:53:32  sgliske
 * creation
 *
 *
 * 
 */
