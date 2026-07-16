/* 
 * \author S. Gliske, Oct 2012
 *
 * For description, see header.
 *
 */

//#define DEBUG

#include <TROOT.h>
#include <TTree.h>
#include <TFile.h>
#include <TSelector.h>
#include <TGraph.h>
#include <TClonesArray.h>
#include <TList.h>
#include <assert.h>
#include <TMath.h>

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "EtPi0Selector.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"

// constants

// copied from http://www.star.bnl.gov/cgi-bin/protected/cvsweb.cgi/StRoot/StEEmcUtil/EEmcGeom/EEmcGeomSimple.cxx?rev=1.26
const Float_t EtPi0Selector::mEta[] = {
   2.0    , 
   1.9008 , 1.8065 , 1.7168 , 1.6317 , 1.5507 , 1.4738 ,
   1.4007 , 1.3312 , 1.2651 , 1.2023 , 1.1427 , 1.086  ,
   0.0
};

// Constructor: initialize all the pointers to zero.
EtPi0Selector::EtPi0Selector( TTree *) :
   TriggerUser(), Pi0user(), mEnergyBranch(0), mEnergy(0) {

   // nothing else to do
};

EtPi0Selector::~EtPi0Selector(){
   // nothing to do
};

// Initialize
void EtPi0Selector::Init( TTree* tree1 ){
   //cout << "EtPi0Selector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the pi0 portion
   initPi0s( tree1, fOption );

   tree1->SetBranchAddress( "eemcEnergy", &mEnergy, &mEnergyBranch );
   assert( mEnergyBranch );

   std::stringstream ss;

   hPT = new TH1D( "hPT", ";p_{T} GeV;Counts per Bin", 60, 4, 16 );
   fOutput->Add( hPT );

   for( Int_t pTBin=0; pTBin<nBinsPT; ++pTBin ){
      ss.str("");
      ss.clear();
      ss << pTBin;

      hMaxET[pTBin] = new TH1D( (std::string("hMaxET_pTBin") + ss.str()).data(),
                            (std::string("max E_{T}, p_{T} bin ") + ss.str().data() + ";max E_{T} [GeV];Counts").data(),
                            100, 0, 10 );
      hMaxETratio[pTBin] = new TH1D( (std::string("hMaxETratio_pTBin") + ss.str()).data(),
                                (std::string("max E_{T} / E_{T,3x3}, p_{T} bin ") + ss.str().data() + ";max E_{T} [GeV];Ratio").data(),
                                100, 0, 1 );
      hMaxETvsRatio[pTBin] = new TH2D( (std::string("hMaxETvsRatio_pTBin") + ss.str()).data(),
                                   (std::string("p_{T} bin ") + ss.str().data() + ";max E_{T};max E_{T} / E_{T,3x3}").data(),
                                   50, 0, 10, 50, 0, 1 );

      fOutput->Add( hMaxET[pTBin] );
      fOutput->Add( hMaxETratio[pTBin] );
      fOutput->Add( hMaxETvsRatio[pTBin] );
   };
};

// process each entry
Bool_t EtPi0Selector::Process(Long64_t entry) {

   if( eventPassesTrigger( entry ) ){ 

      // load the pi0 information
      getPi0s( entry );

      // prep
      std::vector< std::pair< const EEmc2ParticleCandidate_t*, Int_t > >::iterator pairIter;
      std::vector< Int_t > pTBinVec;
      pTBinVec.reserve( mPairVec.size() );

      // count candidates
      Int_t idx = 0;
      for( pairIter = mPairVec.begin(); pairIter != mPairVec.end(); ++pairIter, ++idx )
         if( pairIter->first->M > 0.1 && pairIter->first->M < 0.2 && pairIter->second > 0 ){
            hPT->Fill( pairIter->first->PT );
            pTBinVec.push_back( pairIter->second );
         };

      Int_t nPi0 = pTBinVec.size();
      if( nPi0 ){

         // load energy information
         assert( mEnergyBranch );
         mEnergyBranch->GetEntry( entry );

         assert( mEnergy );
         const ETowEnergy_t &eTow = mEnergy->eTow;

         // compute maxET (HT) and maxETsum (TP)
         Double_t maxET = 0, sumET = 0;
         Int_t maxETphiBin = 0, maxETetaBin = 0;

         for( Int_t etabin=0; etabin<12; ++etabin ){
            Double_t factor = 1./TMath::CosH( 0.5*( mEta[etabin]+mEta[etabin+1] ) );

            for( Int_t phibin=0; phibin<60; ++phibin ){
               const EEmcElement_t& tower = eTow.getByBin( phibin, etabin );

               if( !tower.fail && tower.energy ){
                  Double_t Et = tower.energy*factor;

                  if( Et > maxET ){
                     maxET = Et;

                     maxETphiBin = phibin;
                     maxETetaBin = etabin;
                  };
               };
            };
         };

         if( maxET ){
            // compute surrounding ET sum
            Int_t minEta = ( maxETetaBin < 1 ? 0 : maxETetaBin - 1 );
            Int_t maxEta = ( maxETetaBin > 10 ? 11 : maxETetaBin + 1 );

            Int_t phiBins[3] = { maxETphiBin - 1, maxETphiBin, maxETphiBin + 1 };
            if( phiBins[0] < 0 )
               phiBins[0] += 60;
            if( phiBins[0] > 59 )
               phiBins[0] -= 60;

            //cout << maxETetaBin << ' ' << minEta << ' ' << maxEta << endl;
            for( Int_t etaBin = minEta; etaBin <= maxEta; ++etaBin ){
               Double_t factor = 1./TMath::CosH( 0.5*( mEta[etaBin]+mEta[etaBin+1] ) );

               for( Int_t phiIdx = 0; phiIdx < 3; ++phiIdx ){
                  const EEmcElement_t& tower = eTow.getByBin( phiBins[phiIdx], etaBin );
                  if( !tower.fail && tower.energy )
                     sumET += tower.energy*factor;
               };
            };

            assert( sumET );

            for( Int_t i = 0; i<nPi0; ++i ){
               Int_t pTBin = pTBinVec[i];

               hMaxET[ pTBin  ]->Fill( maxET );
               hMaxETvsRatio[ pTBin ]->Fill( maxET, maxET / sumET );

               if( maxET > 4 && maxET < 6 )
                  hMaxETratio[ pTBin ]->Fill( maxET / sumET );
            };
         };
      };
   };

   // no errors
   return kTRUE;
};

void EtPi0Selector::Terminate(){

   // make sums

   hMaxET[0]->Sumw2();
   hMaxETratio[0]->Sumw2();
   hMaxETvsRatio[0]->Sumw2();

   for( Int_t pTBin=1; pTBin<nBinsPT; ++pTBin ){
      hMaxET[ pTBin ]->Sumw2();
      hMaxETratio[ pTBin ]->Sumw2();
      hMaxETvsRatio[ pTBin ]->Sumw2();

      hMaxET[0]->Add( hMaxET[pTBin] );
      hMaxETratio[0]->Add( hMaxETratio[pTBin] );
      hMaxETvsRatio[0]->Add( hMaxETvsRatio[pTBin] );
   };
};

ClassImp(EtPi0Selector);

/*
 * $Id: EtPi0Selector.cxx,v 1.3 2012/11/26 20:21:35 sgliske Exp $
 * $Log: EtPi0Selector.cxx,v $
 * Revision 1.3  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.1  2012/10/12 15:07:28  sgliske
 * creation
 *
 * 
 */
