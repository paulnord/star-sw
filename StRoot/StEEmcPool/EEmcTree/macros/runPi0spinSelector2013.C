
 /* 
 * Written by S. Gliske, Nov 2012
 *
 * Pi0selector macro used to run the Pi0spinSelector.
 * 
 * Modified from runPi0selector.C (by TDSS 16 Dec 2018)
 *
 */

void runPi0spinSelector2013(
		    const Char_t *algoKey = "TSIU",  
		    const Char_t *algoSMD = "TSIU",
		    //uncomment for batch operation
		    const int mRunNumber = -1,
		    const Char_t *fileList = "Fill16732_pass2.txt",             // Define the file with the list of runs for analysis
		    const Char_t *outputFileName = "Fill16732_pass2.root",     // Name of the output root file with histograms 
		    const Char_t *dir = ".",
		    const Bool_t keepOnlyHighestPT = 1, 
		    Float_t lowerZ = -120,
		    Float_t higherZ = 120,
		    Int_t lowerBBC = 6,         // inclusive, i.e. keep this value, cut below
		    Int_t upperBBC = 10,        // inclusive, i.e. keep this value, cut above
		    Float_t lowerEta = 0.8,
		    Float_t higherEta = 2.0,
		    Float_t lowerDetEta = 1.11,
		    Float_t higherDetEta = 1.96,
		    Float_t maxPre1 = 0.04, // Steve's value was at 0.04 -  TDSS
		    Double_t numClusPerSec = 0,       // set to 0 to skip cut was at 2 -- TDSS
		    Double_t clusSeedEthres = 0.004,  // is at Steves value of 0.004; -- TDSS 
		    Double_t smdRelEthres = 0.004,    // set to 0 to skip cut; was at 0; set to Steve's value of 0.004 by TDSS
                                    UInt_t softTrigID = 430312 ) //2013 EHT0
{
   Int_t itLoaded = gSystem->Load("StEEmcPoolEEmcTreeContainers.so");
   if( itLoaded < 0 ){
      cerr << "Error finding 'StEEmcPoolEEmcTreeContainers.so'" << endl;
      return;
   };

   cout << "Keys are " << algoKey << ' ' << algoSMD << endl;
   cout << "File list is " << fileList << endl;

   gSystem->Load("StEEmcPoolEEmcTree.so");

   // set the chains
   TChain *chain[3] = {0,0,0};
   for( Int_t i=0; i<3; ++i )
      chain[i] = new TChain("tree");

   // loop over all files in the input
   std::ifstream fin( fileList );
   if( !fin.is_open() ){
      cerr << "Error opening file '" << fileList << "'" << endl;
      return;
   };

   // make sure there are keys
   assert( outputFileName && outputFileName[0] );

   // prep before loop
   TString algo_root = ".";
   algo_root += algoKey;
   algo_root += ".root";

   TString fileName, lastFileName;
   char filecheck[100];
   // loop over the input files
   while( !fin.eof() ){
      fin >> fileName;
      //===============================================
      //      cout << fileName << endl;
      //cout << lastFileName << endl;
      //cout << (!fin.eof()) << endl;
      // check if reached eof since last checked
      //      if( !fin.eof() && fileName != lastFileName ){
      if( fileName != lastFileName ){

         TString filename1 = ;
         TString filename2;
         TString filename3;

         filename1 += "/";
         filename1 += fileName;

         filename2 = filename1;
         filename2.ReplaceAll("Part1", "Part2");
         filename2.ReplaceAll(".root", algo_root);

         filename3 = filename2;
         filename3.ReplaceAll("Part2", "Part3");

         // add to the chain
         cout << "Adding " << filename3 << endl;
         chain[0]->Add( filename1 );
         chain[1]->Add( filename2 );
         chain[2]->Add( filename3 );

      };

      // check if at the end of the file
      fin.peek();
   };

   cout << "Getting entries..." << endl;

   Int_t num[3] = {0,0,0};
   for( Int_t i=0; i<3; ++i )
      num[i] = chain[i]->GetEntries();;

   cout << "Entries in the chains: " << num[0] << ' ' << num[1] << ' ' << num[2] << endl;

   if( num[0] != num[1] || num[1] != num[2] ){
      cerr << "Chains do not have the same number of entries" << endl;
      return;
   };
 
   
   /*
    * This is likely something that I will need
    */
   cout << "Constructing selector" << endl;
   Pi0spinSelector* selector = new Pi0spinSelector();
   selector->setMergeThres( 0.05 );
   selector->setVertexZrange( lowerZ, higherZ );
   selector->setEtaRange( lowerEta, higherEta );
   selector->setDetEtaRange( lowerDetEta, higherDetEta );
   selector->setBBcTimeBinRange( lowerBBC, upperBBC );
   
   if( softTrigID < 0 ){
      selector->skipTriggers();
      selector->requireBxingCut( 0 );
   } else {
          selector->addHardwareTrigger( 430312 );   //EHT0
      selector->addSoftwareTrigger( softTrigID );
   };
   selector->requireBothTriggers();
   selector->setPre1thres( maxPre1 );
   selector->setMaxClusPerLayerPerSector( numClusPerSec );
   selector->setClusSeedEthres( clusSeedEthres );
   selector->setIsolationThres( 0 );
   selector->setIsolationRange( 5, 20 );
   selector->setSMDrelEthes( smdRelEthres );
   selector->keepOnlyHighestPT( keepOnlyHighestPT );


   cout << "Process" << endl;
   chain[0]->AddFriend( chain[1], "part2" );
   chain[0]->AddFriend( chain[2], "part3" );
   chain[0]->Process(selector, algoSMD );

   cout << "Done procesing" << endl;

   cout << "saving results" << endl;
   const TList *listPtr = selector->GetOutputList();

   // open a root file
   TFile *outfile = TFile::Open( outputFileName, "RECREATE" );
   assert( outfile && outfile->IsOpen() );

   // loop through all output and write the objects
   const TList *listPtr = selector->GetOutputList();
   TIter iter( listPtr );
   TObject *obj = 0;
   while( (obj = iter.Next() ) )
      obj->Write();

   // close file
   outfile->Close();

};

/*
 * $Id: runPi0selector.C,v 1.2 2013/02/21 22:00:16 sgliske Exp $
 * $Log: runPi0selector.C,v $
 * Revision 1.2  2013/02/21 22:00:16  sgliske
 * general update
 *
 * Revision 1.1  2012/11/29 18:14:42  sgliske
 * creation
 *
 * 
 */
