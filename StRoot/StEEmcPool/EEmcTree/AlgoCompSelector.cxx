/* 
 * See header.
 *
 */

#include "AlgoCompSelector.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcParticleCandidate.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <string>
#include <iostream>
using std::cout;
using std::endl;

// Constructor: initialize all the pointers to zero and set the default values
AlgoCompSelector::AlgoCompSelector(TTree*) :
   mEthres(3), mPTthres(4), hNumPhotons2D(0), mDidInit(0), mDidBegin(0) {

   mPart1 = mPart2[0] = mPart2[1] = mPart3[0] = mPart3[1] = 0;
   mPhotonBranch[0] = mPhotonBranch[1] = 0;
   mPhotonArray[0] = mPhotonArray[1] = 0;
};

// initialization function
void AlgoCompSelector::Init( TTree* part1 ){
   if( !mDidInit ){
      mDidInit = 1;

      // get pointers to all the friend trees
      mPart1 = part1;
      mPart2[0] = part1->GetFriend("part2a");
      mPart2[1] = part1->GetFriend("part2b");
      mPart3[0] = part1->GetFriend("part3a");
      mPart3[1] = part1->GetFriend("part3b");

      // Set the branches and addresses
      for( Int_t i=0; i<2; ++i ){
         mPart3[i]->SetBranchAddress("photon",  &mPhotonArray[i], &mPhotonBranch[i] );
      };
   };

   // call slave begin, if not yet done
   if( !mDidBegin )
      SlaveBegin(0);
}

// begin function--create histograms
void AlgoCompSelector::SlaveBegin(TTree* part1 ){
   if( !mDidBegin ){
      mDidBegin = 1;

      // create the histograms and add to fOutput

      hNumPhotons2D = new TH2F("hNumPhotons", "Number of Photons Per Algo", 10, -0.5, 9.5, 10, -0.5, 9.5 );
      hNumPhotons2D->GetXaxis()->SetTitle( "Algorithm A" );
      hNumPhotons2D->GetYaxis()->SetTitle( "Algorithm B" );

      // add to output list
      fOutput->AddLast( hNumPhotons2D );
   };

   // Initialize if not yet done
   if( !mDidInit )
      Init( part1 );
};

// process function--called on every entry in the trees
Bool_t AlgoCompSelector::Process(Long64_t entry) {

   // get the entries for both algos
   for( Int_t i=0; i<2; ++i ){
      mPhotonBranch[i]->GetEntry( entry );
   };

   // loop over the photons to apply cuts and count the number
   Int_t num[2] = { 0, 0 };

   for( Int_t i=0; i<2; ++i ){
      TIter photonIter( mPhotonArray[i] );
      EEmcParticleCandidate_t *photon = 0;
      while( (photon = (EEmcParticleCandidate_t*)photonIter.Next() ) )
         if( photon->E > mEthres )
            ++num[i];
   };

   // fill the histogram
   hNumPhotons2D->Fill( num[0], num[1] );

   return kTRUE;
};

// terminate function
void AlgoCompSelector::Terminate() {
   // nothing to do here.  Resulting histograms are available to the
   // calling macro via TSelector::GetOutputList.
};

void AlgoCompSelector::setPTthres( Float_t val ){ mPTthres = val; };
void AlgoCompSelector::setEthres( Float_t val ){ mEthres = val; };

ClassImp( AlgoCompSelector );

/*
 * $Id: AlgoCompSelector.cxx,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: AlgoCompSelector.cxx,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/06/26 21:52:00  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/21 16:17:39  sgliske
 * creation
 *
 * 
 */
