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

#include "EtSelector.h"
#include "StRoot/StEEmcPool/EEmcTreeContainers/EEmcEnergy.h"

// constants

// copied from http://www.star.bnl.gov/cgi-bin/protected/cvsweb.cgi/StRoot/StEEmcUtil/EEmcGeom/EEmcGeomSimple.cxx?rev=1.26
const Float_t EtSelector::mEta[] = {
   2.0    , 
   1.9008 , 1.8065 , 1.7168 , 1.6317 , 1.5507 , 1.4738 ,
   1.4007 , 1.3312 , 1.2651 , 1.2023 , 1.1427 , 1.086  ,
   0.0
};

// Constructor: initialize all the pointers to zero.
EtSelector::EtSelector( TTree *) :
   TriggerUser(), L2MockUp(), mEnergyBranch(0), mVertexBranch(0), mEnergy(0), mVertex( new TVector3(0,0,0) ),
   mVertZlow(-120), mVertZhigh(120)  {

   // nothing else to do
};

EtSelector::~EtSelector(){
   // nothing to do
};

// Initialize
void EtSelector::Init( TTree* tree1 ){
   //cout << "EtSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the L2 mockup
   //initL2MockUp( tree1 );

   tree1->SetBranchAddress( "eemcEnergy", &mEnergy, &mEnergyBranch );
   assert( mEnergyBranch );

   tree1->SetBranchAddress( "vertex", &mVertex, &mVertexBranch );
   assert( mVertexBranch );

   hEThrd  = new TH1D( "hEThrd",  "E_{T}, hardware trigger;E_{T} [GeV];Counts", 30, 0, 10 );
   hETsimu = new TH1D( "hETsimu", "E_{T}, hrd+simu trigger;E_{T} [GeV];Counts", 30, 0, 10 );
   hETmock = new TH1D( "hETmock", "E_{T}, hrd+mock trigger;E_{T} [GeV];Counts", 30, 0, 10 );
   hETboth = new TH1D( "hETboth", "E_{T}, hrd+simu+mock trigger;E_{T} [GeV];Counts", 30, 0, 10 );

   hMaxEThrd = new TH1D( "hMaxEThrd", "max E_{T}, hrd;E_{T} [GeV];Counts", 100, 0, 10 );
   hMaxETsimu = new TH1D( "hMaxETsimu", "max E_{T}, hrd+simu;E_{T} [GeV];Counts", 100, 0, 10 );

   // ratio of the maxET to the summed ET of the surrounding towers, within hardware and simu cuts
   hMaxETratio = new TH1D( "hMaxETratio", "max E_{T} / E_{T,3x3};Ratio;Counts", 100, 0, 1 );
   hMaxETvsRatio = new TH2D( "hMaxETvsRatio", ";max E_{T};max E_{T} / E_{T,3x3}", 50, 0, 10, 50, 0, 1 );

   hTowIdxSimuNOTmock = new TH1D( "hTowIdxSimuNOTmock", "Simu, NOT mock trigger;Tow. Idx.;Counts", 720, 0, 720 );
   hTowIdxMockNOTsimu = new TH1D( "hTowIdxMockNOTsimu", "Simu, NOT mock trigger;Tow. Idx.;Counts", 720, 0, 720 );

   fOutput->Add( hEThrd );
   fOutput->Add( hETsimu );
   fOutput->Add( hETmock );
   fOutput->Add( hETboth );
   fOutput->Add( hMaxEThrd );
   fOutput->Add( hMaxETsimu );
   fOutput->Add( hMaxETratio );
   fOutput->Add( hMaxETvsRatio );
   fOutput->Add( hTowIdxSimuNOTmock );
   fOutput->Add( hTowIdxMockNOTsimu );

   nBoth = nMock = nSimu = nNeither = 0;
};

// process each entry
Bool_t EtSelector::Process(Long64_t entry) {

   assert( mVertexBranch );
   mVertexBranch->GetEntry( entry );
   if( mVertex->Z() > mVertZlow && mVertex->Z() < mVertZhigh ){

      Bool_t passesHrd  = passesTrigger( kHrd, entry );

      if( passesHrd ){
         Bool_t passesSimu = passesTrigger( kSft, entry );
         Bool_t passesMock = 1; //eventPassesL2MockUp( entry );

         Double_t maxEThrd = 0;
         Double_t maxETsimu = 0;
         Double_t maxETsimuPhiBin = 0;
         Double_t maxETsimuEtaBin = 0;

         if( passesSimu && passesMock )
            ++nBoth;
         else if( passesMock )
            ++nMock;
         else if( passesSimu )
            ++nSimu;
         else
            ++nNeither;

         assert( mEnergyBranch );
         mEnergyBranch->GetEntry( entry );

         assert( mEnergy );
         const ETowEnergy_t &eTow = mEnergy->eTow;

         for( Int_t etabin=0; etabin<12; ++etabin ){
            Double_t factor = 1./TMath::CosH( 0.5*( mEta[etabin]+mEta[etabin+1] ) );

            for( Int_t phibin=0; phibin<60; ++phibin ){
               const EEmcElement_t& tower = eTow.getByBin( phibin, etabin );

               if( !tower.fail && tower.energy ){
                  Double_t Et = tower.energy*factor;

                  if( Et > maxEThrd )
                     maxEThrd = Et;

                  // passes hardware trigger
                  hEThrd->Fill( Et );

                  // passes simu trigger
                  if( passesSimu ){

                     if( Et > maxETsimu ){
                        maxETsimu = Et;

                        maxETsimuPhiBin = phibin;
                        maxETsimuEtaBin = etabin;
                     };

                     hETsimu->Fill( Et );

                     if( !passesMock )
                        hTowIdxSimuNOTmock->Fill( 12*phibin+etabin, Et );
                  };

                  // passes mock trigger
                  if( passesMock ){
                     hETmock->Fill( Et );

                     if( !passesSimu )
                        hTowIdxMockNOTsimu->Fill( 12*phibin+etabin, Et );
                  };

                  // passes both software triggers
                  if( passesSimu && passesMock )
                     hETboth->Fill( Et );
               };
            };
         };

         if( maxEThrd )
            hMaxEThrd->Fill( maxEThrd );

         if( maxETsimu ){
            hMaxETsimu->Fill( maxETsimu );

            Double_t sumET = 0;

            // compute surrounding ET sum
            Int_t minEta = ( maxETsimuEtaBin < 1 ? 0 : maxETsimuEtaBin - 1 );
            Int_t maxEta = ( maxETsimuEtaBin > 10 ? 11 : maxETsimuEtaBin + 1 );

            Int_t phiBins[3] = { maxETsimuPhiBin - 1, maxETsimuPhiBin, maxETsimuPhiBin + 1 };
            if( phiBins[0] < 0 )
               phiBins[0] += 60;
            if( phiBins[0] > 59 )
               phiBins[0] -= 60;

            //cout << maxETsimuEtaBin << ' ' << minEta << ' ' << maxEta << endl;
            for( Int_t etaBin = minEta; etaBin <= maxEta; ++etaBin ){
               Double_t factor = 1./TMath::CosH( 0.5*( mEta[etaBin]+mEta[etaBin+1] ) );

               for( Int_t phiIdx = 0; phiIdx < 3; ++phiIdx ){
                  const EEmcElement_t& tower = eTow.getByBin( phiBins[phiIdx], etaBin );
                  if( !tower.fail && tower.energy )
                     sumET += tower.energy*factor;
               };
            };

            assert( sumET );

            if( maxETsimu > 3 && maxETsimu < 5 )
               hMaxETratio->Fill( maxETsimu / sumET );

            hMaxETvsRatio->Fill( maxETsimu, maxETsimu / sumET );
         };
      };
   };

   // no errors
   return kTRUE;
};

void EtSelector::Terminate(){
   cout << "Counts: " << endl;
   cout << "Pass mock, not simu: " << nMock << endl;
   cout << "Pass simu, not mock: " << nSimu << endl;
   cout << "Pass both: " << nBoth << endl;
   cout << "Pass neither: " << nNeither << endl;
};

ClassImp(EtSelector);

/*
 * $Id: EtSelector.cxx,v 1.3 2012/11/26 20:21:35 sgliske Exp $
 * $Log: EtSelector.cxx,v $
 * Revision 1.3  2012/11/26 20:21:35  sgliske
 * fine tuning directory structure
 *
 * Revision 1.2  2012/10/15 22:20:33  sgliske
 * update
 *
 * Revision 1.1  2012/10/09 19:33:16  sgliske
 * first commited
 *
 * 
 */
