/* 
 * See header.
 *
 */

#include "TROOT.h"
#include "TChain.h"
#include "TFile.h"
#include "TSelector.h"
#include "TH1.h"
#include "TH2.h"
#include "TClonesArray.h"
#include "TList.h"
#include "TVector3.h"
#include "TMath.h"

#include "MassSelectorIU.h"

#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcSmdCluster.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcHit.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmc2ParticleCandidate.h"

#include <string>
#include <sstream>
#include <iostream>
#include <set>
using std::cout;
using std::endl;


// Constructor: initialize all the pointers to zero and set the default values
MassSelectorIU::MassSelectorIU(TTree*) :
   mPart1(0), mPart2(0), mPart3(0),
   mPi0Arr(0), mHitArr(0), mClusArr(0), mVertex(0),
   mDidInit(0), mDidBegin(0) {

   for( Int_t i=0; i<NUMHISTS; ++i )
      hMass[i] = 0;

   for( Int_t i=0; i<NUMBRANCHES; ++i )
      mUsedBranch[i] = 0;

};

// initialization function
void MassSelectorIU::Init( TTree* part3 ){
   if( !mDidInit ){
      mDidInit = 1;

      mPart3 = part3;

      mPart1 = mPart3->GetFriend("part1");
      mPart2 = mPart3->GetFriend("part2");

      mPart3->SetBranchAddress("pi0",         &mPi0Arr,     &mUsedBranch[0] );
      mPart2->SetBranchAddress("eemcClusArr", &mClusArr,    &mUsedBranch[1] );
      mPart2->SetBranchAddress("eemcHitArr",  &mHitArr,     &mUsedBranch[2] );
      mPart1->SetBranchAddress("vertex",      &mVertex,     &mUsedBranch[3] );
      mPart1->SetBranchAddress("eemcEnergy",  &mEEmcEnergy, &mUsedBranch[4] );
   };

   // call slave begin, if not yet done
   if( !mDidBegin )
      SlaveBegin(0);
}

// begin function--create histograms
void MassSelectorIU::SlaveBegin(TTree* part3 ){
   if( !mDidBegin ){
      mDidBegin = 1;

      std::stringstream ss;

      static const Char_t title[NUMHISTS][100] = { "P_{T} > 4 GeV",
                                                   "P_{T} #in 4-5 GeV",
                                                   "P_{T} #in 5-6 GeV",
                                                   "P_{T} #in 6-7 GeV",
                                                   "P_{T} #in 7-8 GeV",
                                                   "P_{T} #in 8-10 GeV",
                                                   "P_{T} #in 10-12 GeV",
                                                   "P_{T} #in 12-25 GeV" };

      // create the histograms and add to fOutput
      for( Int_t i=0; i<NUMHISTS; ++i ){
         ss.str("");
         ss.clear();
         ss << "hMass_" << i;

         hMass[i] = new TH1F( ss.str().data(), "", 100, 0, 0.6 );

         ss.str("");
         ss.clear();
         ss << title[i] << "; M_{#gamma#gamma} [GeV]; Count per 6 MeV";
         hMass[i]->SetTitle( ss.str().data() );

         // add to output list
         fOutput->AddLast( hMass[i] );
      };
   };

   // Initialize if not yet done
   if( !mDidInit )
      Init( part3 );
};

const Float_t MassSelectorIU::mMidEtaPerEtaBin[12] = { 1.950400, 1.853650, 1.761650, 1.674250, 1.591200, 1.512250, 1.437250, 1.365950, 1.298150, 1.233700, 1.172500, 1.114350 };

// process function--called on every entry in the trees
Bool_t MassSelectorIU::Process(Long64_t entry) {

   if( !(entry % 100) )
      cout << entry << endl;

   for( Int_t i=0; i<NUMBRANCHES; ++i )
      mUsedBranch[i]->GetEntry(entry);

   TIter pi0Iter( mPi0Arr );
   EEmc2ParticleCandidate_t *pi0 = 0;
   while( (pi0 = (EEmc2ParticleCandidate_t*)pi0Iter.Next() ) ){
      EEmcHit_t *hit1 = (EEmcHit_t*)mHitArr->At( pi0->hitIdx1 );
      EEmcHit_t *hit2 = (EEmcHit_t*)mHitArr->At( pi0->hitIdx2 );

      // apply cuts
      Bool_t passes = 1;

      // general energy/pT/range cuts
      if( passes )
         passes = hit1->eTow > 1.5 && hit2->eTow > 1.5 && pi0->PT > 4 && pi0->M < 0.6;

      // vertex cuts
      if( passes )
         passes = ( mVertex->Z() > -150 && mVertex->Z() < 150 );

      //cout << "\tA" << endl;


      // MinMaxTowET Cut: at least one tower, anywhere in the EEMC, must have ET > 1.5
      // ET = E / cosh(eta) = E sech(eta)
      if( passes ){
         passes = 0;

         // before looping over all of the towers, let's first check the two central towers.
         EEmcElement_t &tower1 = mEEmcEnergy->eTow.getByIdx( hit1->centralTowerIdx );
         Float_t sechEta1 = 1./TMath::CosH( mMidEtaPerEtaBin[ hit1->centralTowerIdx % 12 ] );
         passes = ( tower1.energy * sechEta1 > 1.5 && !tower1.fail );

         if( !passes ){
            EEmcElement_t &tower2 = mEEmcEnergy->eTow.getByIdx( hit2->centralTowerIdx );
            Float_t sechEta2 = 1./TMath::CosH( mMidEtaPerEtaBin[ hit2->centralTowerIdx % 12 ] );
            passes = ( tower2.energy * sechEta2 > 1.5 && !tower2.fail );
         };

         // now try looping over everything, if not found a passing tower yet
         for( Int_t etaBin = 0; etaBin < 12 && !passes; ++etaBin ){
            Float_t sechEta = 1./TMath::CosH( mMidEtaPerEtaBin[etaBin] );
            for( Int_t phiBin=0; phiBin<60 && !passes; ++phiBin ){
               EEmcElement_t &tower = mEEmcEnergy->eTow.getByBin( phiBin, etaBin );
               passes = ( tower.energy * sechEta > 1.5 && !tower.fail );
            };
         };
      };

      //cout << "\tB" << endl;

      // MinTowETGaus
      if( passes )
         passes = passesMinTowETGaus( hit1 );
      if( passes )
         passes = passesMinTowETGaus( hit2 );

      //cout << "\tC" << endl;

      // First part of 'two-body' cut:
      // Count the number of hits with central tower indices amount the 6-18 towers used by the two hits.
      if( passes ){
         Int_t count = 0;

         // make a std::set of the used indices.
         std::set< Int_t > usedTowers;

         // add towers used in hit 1
         for( Int_t i=0; i<hit1->numUsedTowers; ++i )
            if( hit1->usedTowerWeight[i] > 0 )
               usedTowers.insert( hit1->usedTowerIdx[i] );

         // add towers used in hit 2
         for( Int_t i=0; i<hit2->numUsedTowers; ++i )
            if( hit2->usedTowerWeight[i] > 0 )
               usedTowers.insert( hit1->usedTowerIdx[i] );

         TIter hitIter( mHitArr );
         EEmcHit_t *hit = 0;
         while( ( hit = (EEmcHit_t*)hitIter.Next() ) )
            count += usedTowers.count( hit->centralTowerIdx );

         passes = ( count <= 4 );
      };

      //cout << "\tD" << endl;

      // Restrict eta range
      if( passes ){

         // formulas transcribed from "StRoot/StEEmcPool/StEEmcIUPi0/StEEmcIUPi0Analysis.cxx"
         Float_t hHeight = pi0->PT*(270.0-mVertex->Z())/pi0->momentum.Z() + mVertex->Perp();
         Float_t etaTheta = TMath::ATan( hHeight/270);
         Float_t midEta = tan(etaTheta/2.0);
         Float_t eta = -TMath::Log( midEta );

         passes = ( eta > 1.086 && eta < 2.0 );
      };

      // min Hit ET0
      if( passes ){
         // need to use the eta based on the origin, not the vertex.
         // Using 270 (near preshower1) as guess at what IU used.
         TVector3 temp( hit1->x, hit1->y, 270 );
         passes = ( hit1->eTow / TMath::CosH( temp.Eta() ) > 1.5 );

         if( passes ){
            temp.SetXYZ( hit2->x, hit2->y, 270 );
            passes = ( hit2->eTow / TMath::CosH( temp.Eta() ) > 1.5 );
         };
      };

      //cout << "\tE" << endl;

      if( passes ){
         hMass[0]->Fill( pi0->M );

         if( pi0->PT > 4 && pi0->PT < 5 )
            hMass[1]->Fill( pi0->M );
         else if( pi0->PT > 5 && pi0->PT < 6 )
            hMass[2]->Fill( pi0->M );
         else if( pi0->PT > 6 && pi0->PT < 7 )
            hMass[3]->Fill( pi0->M );
         else if( pi0->PT > 7 && pi0->PT < 8 )
            hMass[4]->Fill( pi0->M );
         else if( pi0->PT > 8 && pi0->PT < 10 )
            hMass[5]->Fill( pi0->M );
         else if( pi0->PT > 10 && pi0->PT < 12 )
            hMass[6]->Fill( pi0->M );
         else if( pi0->PT > 12 && pi0->PT < 25 )
            hMass[7]->Fill( pi0->M );
      };
   };

   return kTRUE;
};

// terminate function
void MassSelectorIU::Terminate() {
   // nothing to do here.  Resulting histograms are available to the
   // calling macro via TSelector::GetOutputList.
};

Bool_t MassSelectorIU::passesMinTowETGaus( EEmcHit_t* hit ){
   Double_t hitPhi = hit->phi;
   Int_t modPhi = static_cast< Int_t >( hitPhi*180./3.14159265 + 180.0 ) % 6;

   Double_t hitEta = hit->eta;
   Double_t meanEta = -1;
   if( hitEta <= 2 ){
      if( hitEta >= 1.901)
         meanEta=1.932;
      else if( hitEta >= 1.807)
         meanEta=1.845;
      else if( hitEta >= 1.718)
         meanEta=1.761;
      else if( hitEta >= 1.633)
         meanEta=1.664;
      else if( hitEta >= 1.552)
         meanEta=1.585;
      else if( hitEta >= 1.476)
         meanEta=1.507;
      else if( hitEta >= 1.403)
         meanEta=1.4374;
      else if( hitEta >= 1.334)
         meanEta=1.36;
      else if( hitEta >= 1.268)
         meanEta=1.294;
      else if( hitEta >= 1.205)
         meanEta=1.2315;
      else if( hitEta >= 1.146)
         meanEta=1.174;
      else if( hitEta >= 1.089)
         meanEta=1.1265;
   };

   EEmcElement_t &tower = mEEmcEnergy->eTow.getByIdx( hit->centralTowerIdx );
   Double_t towET = ( tower.fail ? -1 : tower.energy / TMath::CosH( mMidEtaPerEtaBin[ hit->centralTowerIdx % 12 ] ) );

   return towET > 3.0*TMath::Exp( -0.5*( hitEta*hitEta/0.035/0.035 + modPhi*modPhi/2.3/2.3) );
};


ClassImp( MassSelectorIU );

/*
 * $Id: MassSelectorIU.cxx,v 1.2 2012/11/26 20:21:35 sgliske Exp $
 * $Log: MassSelectorIU.cxx,v $
 * Revision 1.2  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.1  2012/06/26 21:52:01  sgliske
 * moved .cxx .h from macros to here
 *
 * Revision 1.1  2012/06/22 19:29:46  sgliske
 * creation
 *
 *
 */
