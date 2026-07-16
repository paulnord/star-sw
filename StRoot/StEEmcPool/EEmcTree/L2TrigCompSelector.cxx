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

#include "Pi0Merger.h"

#include <cmath>
#include <string>
#include <iostream>
#include <sstream>
using std::cout;
using std::endl;

#include "L2TrigCompSelector.h"

// constants

// Constructor: initialize all the pointers to zero.
L2TrigCompSelector::L2TrigCompSelector( TTree *) :
   TriggerUser(), L2MockUp(), hHTpass(0), hTPpass(0), hHTfail(0), hTPfail(0) {

   // nothing else to do
};

L2TrigCompSelector::~L2TrigCompSelector(){
   // nothing to do
};

// Initialize
void L2TrigCompSelector::Init( TTree* tree1 ){
   //cout << "L2TrigCompSelector::Init( TTree* tree1 )" << endl;

   // make sure the tree is loaded, to avoid problems
   tree1->LoadTree(0);

   // initilize the trigger portion
   initTriggers( tree1 );

   // initialize the L2 mockup
   initL2MockUp( tree1 );

   hHTpass = new TH1D( "hHTpass", "HT, pass", 48, 0, 16 );
   hHTfail = (TH1D*)hHTpass->Clone( "hHTfail" );
   hTPpass = (TH1D*)hHTpass->Clone( "hTPpass" );
   hTPfail = (TH1D*)hHTpass->Clone( "hTPfail" );

   h2Dpass = new TH2D( "h2Dpass", "HT vs TP pass", 30, 0, 10, 30, 0, 10 );
   h2Dfail = new TH2D( "h2Dfail", "HT vs TP fail", 30, 0, 10, 30, 0, 10 );

   fOutput->Add( hHTpass );
   fOutput->Add( hHTfail );
   fOutput->Add( hTPpass );
   fOutput->Add( hTPfail );
   fOutput->Add( h2Dpass );
   fOutput->Add( h2Dfail );

   nBoth = nMock = nSimu = nNeither = 0;
};

// process each entry
Bool_t L2TrigCompSelector::Process(Long64_t entry) {

   Bool_t passesSimu = eventPassesTrigger( entry );
   Bool_t passesMock = eventPassesL2MockUp( entry );

   if( passesSimu && passesMock )
      ++nBoth;
   else if( passesMock )
      ++nMock;
   else if( passesSimu )
      ++nSimu;
   else
      ++nNeither;

   TH1* hHT = ( passesSimu ? hHTpass : hHTfail );
   TH1* hTP = ( passesSimu ? hTPpass : hTPfail );
   TH2* h2D = ( passesSimu ? h2Dpass : h2Dfail );

   Int_t n = mET0ht->GetSize();
   assert( n == mET0tp->GetSize() );

   for( Int_t i=0; i<n; ++i ){
      hHT->Fill( mET0ht->At(i) );
      hTP->Fill( mET0tp->At(i) );
      h2D->Fill( mET0ht->At(i), mET0tp->At(i) );
   };

   // no errors
   return kTRUE;
};

void L2TrigCompSelector::Terminate(){
   cout << "Counts: " << endl;
   cout << "Pass mock, not simu: " << nMock << endl;
   cout << "Pass simu, not mock: " << nSimu << endl;
   cout << "Pass both: " << nBoth << endl;
   cout << "Pass neither: " << nNeither << endl;
};

ClassImp(L2TrigCompSelector);

/*
 * $Id: L2TrigCompSelector.cxx,v 1.1 2012/10/02 22:23:32 sgliske Exp $
 * $Log: L2TrigCompSelector.cxx,v $
 * Revision 1.1  2012/10/02 22:23:32  sgliske
 * update
 *
 * 
 */
