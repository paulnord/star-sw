/*
* 
* Modified by Chris Noga, Jul 2024
* 
* Originally Written by S. Gliske, Nov 2012
*
* Macro used to generate Run QA output and histograms for a given run.
*
*/

// prototypes for functions
void combinedSetPars(Int_t loRange, Int_t hiRange, Double_t* loMultiplier, Double_t* hiMultiplier, TF1* gaussAndCheby) { };
void pnord_analysis(string run, TH1F* massHisto, TH1F* pTHisto, TH1F* nTowersHisto, string outputDir) { };
void cheby_analysis(string run, TH1F* massHisto, string outputDir) { };
void poly_analysis (string run, TH1F* massHisto, string outputDir) { };

/*
* Example Call
root4star -b -q 'macros/runModifiedPi0Selector2015.C("/gpfs01/star/pwg/cnoga/testTrees/16106008/","/star/u/cnoga/statistics/")'
*/
void runModifiedPi0Selector2015(
        // Stuff for passing into the selector
        const string& inputDirectory,
        const string& outputDirectory,

        const Char_t *algoKey = "TSIU",         // This one is used for the file names
        const Char_t *algoSMD = "TSIU",         // This one is used for the selector
        Char_t *outputFileName,                 // Output root file with histograms

        const Bool_t keepOnlyHighestPT = 0,     //set to 0 was 1 -cnoga

        Int_t higherBBC =  2147483647,          // was 10        // inclusive, i.e. keep this value, cut above
        Int_t lowerBBC = -2147483647,           // was 6         // inclusive, i.e. keep this value, cut below

        Float_t higherZ = 1.0E38,               // was  120
        Float_t lowerZ = -1.0E38,               // was -120
        Float_t higherEta = 1.0E38,             // was 2.0 cnoga
        Float_t lowerEta = -1.0E38,             // was 0.8 cnoga
        Float_t higherDetEta = 1.0E38,          // set to 100.0 was 1.96 cnoga
        Float_t lowerDetEta = -1.0E38,          // set to -1 was 1.11 cnoga
        Float_t maxPre1 = 1.0E38,               // was 0.04, set high    // Set to Steve's value of 0.04 -  TDSS

        Double_t numClusPerSec = 0,             // set to 0 to skip cut was at 2 -- TDSS
        Double_t clusSeedEthres = -1.0E308,     // set to Steves value of 0.004; -- TDSS // changed to -999999 was 0.004 cnoga
        Double_t smdRelEthres = -1.0E308,       // set to 0 to skip cut; was at 0,set to -999999 cnoga; set to Steve's value of 0.004 by TDSS

        // experimental stuff, just added it cnoga
        Double_t higherPi0Mass = 1.0E308,
        Double_t lowerPi0Mass = -1.0E308,
        Double_t higherPhi = 1.0E308,
        Double_t lowerPhi = -1.0E308,
        Double_t higherPT = 1.0E308,
        Double_t lowerPT = -1.0E308
)
{
Int_t itLoaded = gSystem->Load("StEEmcPoolEEmcTreeContainers.so");
if( itLoaded < 0 ){
    cerr << "Error finding 'StEEmcPoolEEmcTreeContainers.so'" << endl;
    return;
};
/*
*
* Chain Building
*
*/
cout << "Keys are " << algoKey << ' ' << algoSMD << endl;
cout << "Input directory is: " << inputDirectory << endl;
cout << "Output directory is: " << outputDirectory << endl;

gSystem->Load("StEEmcPoolEEmcTreeContainers");
gSystem->Load("StEEmcPoolEEmcTree.so");

cout << "-- Chain Creation --" << endl;
// the first chain array is used for this analysis, which contains all entries
TChain *chainAll[3] = {0,0,0};
for( UInt_t i=0; i<3; ++i ) chainAll[i] = new TChain("tree");

// this chain array and the following one are used for summaryStatistics
TChain *chainAdc[3] = {0,0,0};
for( UInt_t i=0; i<3; ++i ) chainAdc[i] = new TChain("tree");

TChain *chainNotAdc[3] = {0,0,0};
for( UInt_t i=0; i<3; ++i ) chainNotAdc[i] = new TChain("tree");

// Parse run number from folder name string
string tmp = inputDirectory.substr(0,inputDirectory.length()-1);
string runNumber = tmp.substr(tmp.rfind("/")+1);
cout << "run number " << runNumber ;

string p1All = inputDirectory + "*.EEmcTree_Part1.root";
string p2All = inputDirectory + "*.EEmcTree_Part2." + algoKey + ".root";
string p3All = inputDirectory + "*.EEmcTree_Part3." + algoKey + ".root";

string p1NotAdc = inputDirectory + "st_physics_1*Part1*";
string p2NotAdc = inputDirectory + "st_physics_1*Part2*";
string p3NotAdc = inputDirectory + "st_physics_1*Part3*";

string p1Adc = inputDirectory + "st_physics_adc_*Part1*";
string p2Adc = inputDirectory + "st_physics_adc_*Part2*";
string p3Adc = inputDirectory + "st_physics_adc_*Part3*";

cout << "-- Run #" << runNumber << " --" << endl;

cout << "Chain 1 File Names: " << p1All << endl;
cout << "Chain 2 File Names: " << p2All << endl;
cout << "Chain 3 File Names: " << p3All << endl;

chainAll[0]->Add( p1All.c_str() );
chainAll[1]->Add( p2All.c_str() );
chainAll[2]->Add( p3All.c_str() );

cout << "Chain 1 (only ADC) File Names: " << p1Adc << endl;
cout << "Chain 2 (only ADC) File Names: " << p2Adc << endl;
cout << "Chain 3 (only ADC) File Names: " << p3Adc << endl;

chainAdc[0]->Add( p1Adc.c_str() );
chainAdc[1]->Add( p2Adc.c_str() );
chainAdc[2]->Add( p3Adc.c_str() );

cout << "Chain 1 (excluding ADC) File Names: " << p1NotAdc << endl;
cout << "Chain 2 (excluding ADC) File Names: " << p2NotAdc << endl;
cout << "Chain 3 (excluding ADC) File Names: " << p3NotAdc << endl;

chainNotAdc[0]->Add( p1NotAdc.c_str() );
chainNotAdc[1]->Add( p2NotAdc.c_str() );
chainNotAdc[2]->Add( p3NotAdc.c_str() );

string outputFileNameStr = outputDirectory + "Run" + runNumber + ".root";

cout << "This makes the output file name: " << outputFileNameStr << endl;

/*
*
* Entry Gathering
*
*/

cout << "Getting entries..." << endl;

UInt_t numEntriesAll[3] = {0,0,0};
for( UInt_t i=0; i<3; ++i )
    numEntriesAll[i] = chainAll[i]->GetEntries();;

cout << "Entries in the chains: " << numEntriesAll[0] << ' ' << numEntriesAll[1] << ' ' << numEntriesAll[2] << endl;

if( numEntriesAll[0] != numEntriesAll[1] || numEntriesAll[1] != numEntriesAll[2] ){
    cerr << "Chains do not have the same number of entries" << endl;
    return;
};

/*
*
* Selector Shenanigans
*
*/

cout << "-- Constructing selector --" << endl;

//Create a new selector object that houses other cuts
Pi0selector* selector = new Pi0selector();

selector->setVertexZrange( lowerZ, higherZ );

selector->setEtaRange( lowerEta, higherEta );
selector->setDetEtaRange( lowerDetEta, higherDetEta );
selector->setBBcTimeBinRange( lowerBBC, higherBBC );
//   selector->requireBothTriggers();

selector->setPre1thres( maxPre1 );

selector->setMaxClusPerLayerPerSector( numClusPerSec );
selector->setClusSeedEthres( clusSeedEthres );
selector->setIsolationThres( 0 );
selector->setIsolationRange( 5, 20 );
selector->setSMDrelEthes( smdRelEthres );
selector->requireBxingCut( 0 );

// These cuts will take action when creating the Pi0 vectors in Pi0user.cxx
selector->setPTrange(lowerPT, higherPT);
selector->setPi0MassRange(lowerPi0Mass, higherPi0Mass);
selector->setPi0PhiRange(lowerPhi, higherPhi);
selector->keepOnlyHighestPT( keepOnlyHighestPT );
selector->setEthres(-5.0);
//selector->disableTriggerCut();

// This loads the energy branch to get nTowers entries, which is bulky. Prepare for long runtimes
selector->enableGetNTowers();

cout << "Selector Constructed!" << endl;

/*
*
* Trigger Cuts
*
*/

const UInt_t numTrigs = 3;

UInt_t softTrigIDArr[numTrigs] = {470301, 480301, 490301}; // EHT0
UInt_t hardTrigIDArr[numTrigs] = {470301, 480301, 490301}; // EHT0

cout << "-- Hardware Triggers --" << endl;
for (UInt_t i = 0; i < numTrigs; i++) {
    cout << hardTrigIDArr[i] << endl;
    selector->addHardwareTrigger( hardTrigIDArr[i] );
}

cout << "-- Software Triggers --" << endl;
for (UInt_t i = 0; i < numTrigs; i++) {
    cout << softTrigIDArr[i] << endl;
    // selector->addSoftwareTrigger( softTrigIDArr[i] );
}

/*
*
* Processing and Output
*
*/

cout << "-- Process --" << endl;
chainAll[0]->AddFriend( chainAll[1], "part2" );
chainAll[0]->AddFriend( chainAll[2], "part3" );

//This process method here will apply cuts found in the header file "modifiedPi0selector.h" & "modifiedPi0selector.cxx"
chainAll[0]->Process(selector, algoSMD );

cout << "Processing Complete. Saving Results." << endl;

const TList *listPtr = selector->GetOutputList();

// open a root file
TFile *outfile = TFile::Open( outputFileNameStr.c_str(), "RECREATE" );
assert( outfile && outfile->IsOpen() );

cout << "-- Histograms --" << endl;
// loop through all output and write the objects
TIter iter( listPtr );
TObject *obj = 0;

// pi0MassHisto     -> 0 < M < 0.3
// pi0MidMassHisto  -> 0 < M < 1.0
// pi0WideMassHisto -> 0 < M < 1.5

TH1F *pi0MassHisto = 0, *pi0WideMassHisto = 0, *pi0MidMassHisto = 0, *pi0PTHisto = 0, *nTowersHisto = 0;

while ((obj = iter.Next())) {
    obj->Write();
    // This is to ensure that the object will write a histogram that can be handled by the functions
    if (obj->InheritsFrom("TH1F")) {
        std::cout << "Histogram: " << obj->GetName() << std::endl;
        // Write each histogram to its corresponding object to be passed into summaryStatistics
        if (strcmp(obj->GetName(), "hIM_pi0_cut_wide") == 0) {
            pi0WideMassHisto = dynamic_cast<TH1F*>(obj);
        } else if (strcmp(obj->GetName(), "hIM_pi0_cut_mid") == 0) {
            pi0MidMassHisto = dynamic_cast<TH1F*>(obj);
        } else if (strcmp(obj->GetName(), "hIM_pi0_cut") == 0) {
            pi0MassHisto = dynamic_cast<TH1F*>(obj);
        } else if (strcmp(obj->GetName(), "hPT_pi0_all") == 0) {
            pi0PTHisto = dynamic_cast<TH1F*>(obj);
        } else if (strcmp(obj->GetName(), "hNTowers_all") == 0 ) {
            nTowersHisto = dynamic_cast<TH1F*>(obj);
        }
    }
}

// close file
outfile->Close();

/*
*
* Begin SummaryStatistics Stuff
*
*/
cout << "************************************" << endl;
cout << "*         SummaryStatistics        *" << endl;
cout << "************************************" << endl;

cout << runNumber << ", Folder: " << inputDirectory << endl;
cout << runNumber << ", Entries part1: " << numEntriesAll[0] << endl;
cout << runNumber << ", Entries part2: " << numEntriesAll[1] << endl;
cout << runNumber << ", Entries part3: " << numEntriesAll[2] << endl;

cout << runNumber << ", part1Chain->GetEntries():"     << chainNotAdc[0]->GetEntries() << endl;
cout << runNumber << ", part2Chain->GetEntries():"     << chainNotAdc[1]->GetEntries() << endl;
cout << runNumber << ", part3Chain->GetEntries():"     << chainNotAdc[2]->GetEntries() << endl;

cout << runNumber << ", part1Chain_adc->GetEntries():" << chainAdc[0]->GetEntries() << endl;
cout << runNumber << ", part2Chain_adc->GetEntries():" << chainAdc[1]->GetEntries() << endl;
cout << runNumber << ", part3Chain_adc->GetEntries():" << chainAdc[2]->GetEntries() << endl;

cout << runNumber << ", pi0MassHisto Entries: "     << pi0MassHisto->GetEntries() << endl;
cout << runNumber << ", pi0WideMassHisto Entries: " << pi0WideMassHisto->GetEntries() << endl;
cout << runNumber << ", pi0MidMassHisto Entries: "  << pi0MidMassHisto->GetEntries() << endl;
cout << runNumber << ", pi0PTHisto Entries: "       << pi0PTHisto->GetEntries() << endl;
cout << runNumber << ", nTowersHisto Entries: "     << nTowersHisto->GetEntries() << endl;

// friend the part 3 trees and the part 1 trees
chainNotAdc[2]->AddFriend( chainNotAdc[0], "Part1" );
chainAdc[2]->AddFriend( chainAdc[0], "Part1" );
// histo from 0 < m < 0.3
pnord_analysis(runNumber, pi0MassHisto, pi0PTHisto, nTowersHisto, outputDirectory);
// histo from 0 < m < 1.5
poly_analysis (runNumber, pi0WideMassHisto, outputDirectory);
// histo from 0 < m < 1.0
cheby_analysis(runNumber, pi0MidMassHisto, outputDirectory);
};

void combinedSetPars(Int_t loRange, Int_t hiRange, Double_t* loMultiplier, Double_t* hiMultiplier, TF1* gaussAndCheby)
{
    // This function will take in a range of parameters and float/fix based on the corresponding multiplier entry in params.
    // Fix a parameter by setting both of the parameter's multipliers to 1.
    for (int i = loRange; i <= hiRange; i++) {
        // set the range of a parameter by taking the parameter and letting its range float.
        gaussAndCheby->SetParLimits(i, gaussAndCheby->GetParameter(i) * loMultiplier[i], gaussAndCheby->GetParameter(i) * hiMultiplier[i]);
    }
};

void pnord_analysis(string run, TH1F* massHisto, TH1F* pTHisto, TH1F* nTowersHisto, string outputDir) {
    cout << "************************************" << endl;
    cout << "*          pnord_analysis          *" << endl;
    cout << "************************************" << endl;

    cout << "Called pnord_analysis with Run#" << run << " for directory " << outputDir << endl;
    cout << "Passing Histogram: " << massHisto->GetName() << " Entries : " << massHisto->GetEntries() << endl;

    // Plot some histograms and write them to file
    TCanvas* x = new TCanvas();

    int currentPad = 1;
    x->Divide(2,2);
    x->cd(currentPad++);
    if (massHisto != 0) {
        cout << run << ", pi0 mean mass1 is " << massHisto->GetMean() << endl;
        cout << run << ", pi0 mean mass1 error is " << massHisto->GetMeanError() << endl;
        cout << run << ", entries = " << massHisto->GetEntries() << endl;
        double Pi0_Bgd_1 = massHisto->Integral(33,55);
        double Bgd_1 = massHisto->Integral(70,92);
        double Signal_1 = (Pi0_Bgd_1)-Bgd_1;
        double Signal_Fraction_1 = Signal_1/(Pi0_Bgd_1);
        cout << run << ", peak integral = " << Pi0_Bgd_1 << endl;
        cout << run << ", background = " << Bgd_1 << endl;
        cout << run << ", # of pi0's = " << Signal_1 << endl;
        cout << run << ", signal fraction = " << Signal_Fraction_1 << endl;
        //TF1 *ftot = new TF1("ftot",ftotal,0,0.3,4);
        //TF1 *ftot = new TF1("ftot","[3]+x*[4]+5.44*[0]*TMath::Landau(x,[1],[2],0)",0,.3);
        TF1 *ftot = new TF1("ftot","[3]+5.44*[0]*TMath::Landau(x,[1],[2],0)",0,.3);
	
	// double check and understand what zach used for his QA
	
        Double_t norm = massHisto->GetMaximum();
        ftot->SetParameters(norm,0.15,0.03);
        //ftot->SetParLimits(0,.3*norm,norm);
        //
        //masshisto1->Fit("ftot","b");
        massHisto->Fit("ftot","b");
        massHisto->SetName("hIM_pi0");
        massHisto->Draw(); // Draw the mass histogram
    } else {
        cout << run << ", NO EVENTS MATCHED hardwareTriggers.mTrigArray == 470301, 480301, or 490301" << endl;
    };

    x->cd(currentPad++);
    if (pTHisto != 0) {
        pTHisto->Draw();
    } else {
        cout << run << ", pTHisto is null" << endl;
    }

    x->cd(currentPad++);
    if (nTowersHisto != 0) {
        nTowersHisto->Draw();
        cout << run << ",  ntowers1 mean is " << nTowersHisto->GetMean() << endl;
        cout << run << ",  ntowers1 mean error is " << nTowersHisto->GetMeanError() << endl;
    } else {
        cout << run << ", nTowersHisto is null" << endl;
    }

    x->cd(currentPad++);
    /*
    part1->Draw("mBunchCrossing48bit");
    TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
    if (htemp != 0) {
        string histName = "Run" + run + "_bunchCrossing";
        htemp->SetName(histName.c_str());
    }
    */

    string output = outputDir + "/" + run + "_pnord_stat.pdf";
    x->Print(output.c_str());
};

void cheby_analysis (string run, TH1F* massHisto, string outputDir) {
    cout << "************************************" << endl;
    cout << "*          cheby_analysis          *" << endl;
    cout << "************************************" << endl;

    cout << "Called cheby_analysis with Run#" << run << " for directory " << outputDir << endl;
    cout << "Passing Histogram " << massHisto -> GetName() << endl;

    string pdfName = outputDir + "/Run_" + run + "_QA_cheby_stat.pdf";
    string outName = outputDir + "/Run_" + run + "_QA_cheby_stat.out";

    TCanvas *canvas = new TCanvas("canvas","2015 QA",200,10,800,600);

    //-----------------------------------------------------------------------------------------
    //-------------- Define the skewed Gaussian functions for pi0 peak in the histogram -------
    //-----------------------------------------------------------------------------------------

    TF1 *skewedGaussian = new TF1("skewedGaussian","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)",0.05,1.0);

    //---------------------------------------------------------------------------------------------
    //------- Define the function to fit histograms: skewed Gaussian + Chebyshev polynomial -------
    //
    //   There are 10 parameters: 0-3 for the skewed Gaussian, 4-8 for the background Cheby polynomial
    //---------------------------------------------------------------------------------------------

    TF1 *gaussAndCheby = new TF1("gaussAndCheby","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+[9]*([4]+[5]*x+[6]*(2*x**2-1)+[7]*(4*x**3-3*x)+[8]*(8*x**4-8*x**2+1))",0.05,1.0);

    //-----------------------------------------------------------------------------------------------
    //-------------- Start fitting Invariant Mass spectra to a function:  pi0 + background spectrum
    //-----------------------------------------------------------------------------------------------

    Double_t par_out[10];   //   Define the parameters used for the fit -- 10 parameters

    cout << "*****************" << endl;
    cout << "Fitting pi0 total" << endl;
    cout << "*****************" << endl;

    canvas->cd(1);

    //Initial Parameters
    gaussAndCheby -> SetParameters(
        2938.0,      //0
        0.133,       //1
        0.027,       //2
        3.5,         //3
        -68500.0,    //4
        108300.0,    //5
        -82150.0,    //6
        33480.0,     //7
        -13660.0,    //8
        1.0          //9
    );

    /*
    * First Pass: Float params 1-3, heavily constrain param 0, fix params 4-8
    */

    cout << "\n\n---- First Pass ----" << endl;
    // parameters are fixed by setting their value to 1.
    Double_t lo_multiplier[10] = {1, 0.95, 0.9, 0.8, 1, 1, 1, 1, 1, 1};
    Double_t hi_multiplier[10] = {1, 1.05, 1.1, 1.2, 1, 1, 1, 1, 1, 1};
    // this goes from 1 to 8 because the 0th param is constrained in the next line
    // a bit concerned about what is going on with parameter 9
    combinedSetPars(1, 8, lo_multiplier, hi_multiplier, gaussAndCheby);
    gaussAndCheby -> SetParLimits(0,10,10000);
    massHisto -> Fit("gaussAndCheby","R","",0.06,0.5);

    /*
    * Second Pass: Float params 4-8, fix params 0-3
    *
    * Important Note: Parameters 4, 6, 8 are negative so their lo multipliers being bigger
    *           and the hi multipliers being smaller is intentional. This pattern follows
    *           for subsequent passes.
    */

    cout << "\n\n---- Second Pass ----" << endl;
    Double_t lo_multiplier[10] = {1, 1, 1, 1, 1.05, 0.95, 1.05, 0.95, 1.05, 1};
    Double_t hi_multiplier[10] = {1, 1, 1, 1, 0.95, 1.05, 0.95, 1.05, 0.95, 1};
    combinedSetPars(0,8, lo_multiplier, hi_multiplier, gaussAndCheby);
    massHisto -> Fit("gaussAndCheby","R","",0.06,0.5);

    /*
    * Third Pass: Float params 0-3, fix params 4-8
    */

    cout << "\n\n---- Third Pass ----" << endl;
    Double_t lo_multiplier[10] = {0.8, 0.95, 0.9, 0.8, 1, 1, 1, 1, 1, 1};
    Double_t hi_multiplier[10] = {1.2, 1.05, 1.2, 1.2, 1, 1, 1, 1, 1, 1};
    combinedSetPars(0,8, lo_multiplier, hi_multiplier, gaussAndCheby);
    massHisto -> Fit("gaussAndCheby","R","",0.06,0.5);

    /*
    * Fourth Pass: Float all params
    */

    cout << "\n\n---- Fourth Pass ----" << endl;
    Double_t lo_multiplier[10] = {0.9, 0.9, 0.9, 0.9, 1.1, 0.9, 1.1, 0.9, 1.1, 0.5};
    Double_t hi_multiplier[10] = {1.1, 1.1, 1.1, 1.5, 0.9, 1.1, 0.9, 1.1, 0.9, 1.5};
    combinedSetPars(4,9, lo_multiplier, hi_multiplier, gaussAndCheby);
    massHisto -> Fit("gaussAndCheby","R","",0.06,0.5);

    // set the skewed gaussian's first parameter to be the first parameter of the
    // skewed gaussian + chebyshev function
    gaussAndCheby -> GetParameters(&par_out[0]);
    skewedGaussian -> SetParameters(&par_out[0]);

    TF1 *fBackground = new TF1("fBackground","gaussAndCheby-skewedGaussian");
    skewedGaussian -> SetLineColor(kRed);
    fBackground -> SetLineColor(kBlue);

    skewedGaussian -> Draw("same");
    fBackground -> Draw("same");

    Double_t par1 = gaussAndCheby->GetParameter(1);
    Double_t par2 = gaussAndCheby->GetParameter(2);
    Int_t ibin1 = (par1-2*par2)/0.005;
    Int_t ibin2 = (par1+2*par2)/0.005;
    Int_t ibin3 = (par1-par2)/0.005;
    Int_t ibin4 = (par1+par2)/0.005;

    Double_t pi0 = 0;
        for (Int_t ibin = 1; ibin <= 100; ++ibin) {pi0 += (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    Double_t pi01 = 0;
        for (Int_t ibin = ibin3; ibin <= ibin4; ++ibin) {pi01 += (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    Double_t pi02 = 0;
        for (Int_t ibin = ibin1; ibin <= ibin2; ++ibin) {pi02 += (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    Double_t bgd1 = 0;
        for (Int_t ibin = ibin3; ibin <= ibin4; ++ibin) {bgd1 += (fBackground->Eval( massHisto->GetBinCenter(ibin) ));}
    Double_t bgd2 = 0;
        for (Int_t ibin = ibin1; ibin <= ibin2; ++ibin) {bgd2 += (fBackground->Eval( massHisto->GetBinCenter(ibin) ));}

    Double_t pi0_mass = gaussAndCheby -> GetParameter(1);
    Double_t pi0_mass_sigma = gaussAndCheby -> GetParError(1);
    Double_t pi0_width = gaussAndCheby -> GetParameter(2);
    Double_t pi0_width_sigma = gaussAndCheby -> GetParError(2);
    Double_t reduced_chi_square = gaussAndCheby -> GetChisquare() / gaussAndCheby -> GetNDF();
    //--------------------------------------------------------------------

    Int_t ipi0  = (Int_t)pi0;
    Int_t ipi01 = (Int_t)pi01;
    Int_t ipi02 = (Int_t)pi02;

    Int_t ibgd1 = (Int_t)bgd1;
    Int_t ibgd2 = (Int_t)bgd2;

    Double_t sigfac1 = pi01/(pi01+bgd1);
    Double_t sigfac2 = pi02/(pi02+bgd2);
    Double_t sigfac1_error = sigfac1*sqrt(1/pi01 +1/(pi01+bgd1));
    Double_t sigfac2_error = sigfac2*sqrt(1/pi02 +1/(pi02+bgd2));

    canvas->SaveAs(pdfName.c_str());
    // file.Close();

    //----------------------------------------------------------------------------
    //------------ All of the fits and calculations are done. Now write out the final results.
    //----------------------------------------------------------------------------

    cout <<setw(40)<<" \nTotal Pi0s from the fits to the entire Fill -  Skewed Gaussian + Chebyshev Background" << endl<<endl;
    cout <<"     "<<setw(12)<<"Pi0s-all"<<setw(12)<<"Pi0s-1sig"<<setw(12)<<"Pi0s-2sig"<<setw(12)<<"Bgd_1sig"<<setw(12)<<"Bgd_2sig"<< endl<<endl;
    cout.precision(4);
    cout <<"     "<<setw(12)<<ipi0<<setw(12)<<ipi01<<setw(12)<<ipi02<<setw(12)<<ibgd1<<setw(12)<<ibgd2<< endl;

    // Write output to a file

    cout << "\nSignal Fraction 1 sigma = " << sigfac1 << "  " << sigfac1_error << endl;
    cout << "Signal Fraction 2 sigma = "  <<sigfac2<<"  "<<sigfac2_error<<endl;
    cout << "Pi0 mass  = "<<pi0_mass<<"  "<<pi0_mass_sigma<<endl;
    cout << "Pi0 width = "<<pi0_width<<"  "<<pi0_width_sigma<<endl;
    cout << "Reduced chi-square = "<<reduced_chi_square<<endl;

    ofstream my_file(outName.c_str());

    my_file <<setw(40)<<" \nTotal Pi0s from the fits to the entire Fill -  Skewed Gaussian + Chebeshev Background" << endl<<endl;
    my_file <<"     "<<setw(12)<<"Pi0s-all"<<setw(12)<<"Pi0s-1sig"<<setw(12)<<"Pi0s-2sig"<<setw(12)<<"Bgd_1sig"<<setw(12)<<"Bgd_2sig"<< endl<<endl;
    my_file.precision(4);
    my_file <<"     "<<setw(12)<<ipi0<<setw(12)<<ipi01<<setw(12)<<ipi02<<setw(12)<<ibgd1<<setw(12)<<ibgd2<< endl;


    my_file << "\nsignal Fraction 1 sigma = "<<sigfac1<<"  "<<sigfac1_error<<endl;
    my_file << "signal Fraction 2 sigma = "<<sigfac2<<"  "<<sigfac2_error<<endl;
    my_file << "pi0 mass  = "<<pi0_mass<<"  "<<pi0_mass_sigma<<endl;
    my_file << "pi0 width = "<<pi0_width<<"  "<<pi0_width_sigma<<endl;
    my_file << "reduced chi-square = "<<reduced_chi_square<<endl;

};

void poly_analysis(string run, TH1F* massHisto, string outputDir) {
    cout << "************************************" << endl;
    cout << "*          poly_analysis           *" << endl;
    cout << "************************************" << endl;
    cout << "Called poly_analysis with Run#" << run << " for directory " << outputDir << endl;
    cout << "Passing Histogram " << massHisto -> GetName() << endl;

    string pdfName = outputDir + "/Run_" + run + "_QA_poly_stat.pdf";
    string outName = outputDir + "/Run_" + run + "_QA_poly_stat.out";

    TCanvas *c2 = new TCanvas("c2","2015 Fill QA",200,10,800,600);

    Double_t par[11];   //   Define the parameters used for the fit -- 11 parameters

    //-----------------------------------------------------------------------------------------
    //-------------- Define the skewed Gaussian functions for pi0 peak in the histogram -------
    //-----------------------------------------------------------------------------------------

    TF1 *skewedGaussian = new TF1("skewedGaussian","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)",0.05,0.5);


    //---------------------------------------------------------------------------------------------
    //------- Define the function to fit histograms: skewed Gaussian + Chebyshev polynomial -------
    //
    //   There are 10 parameters: 0-3 for the skewed Gaussian, 4-8 for the background Cheby polynomial
    //---------------------------------------------------------------------------------------------

    //TF1 *f1 = new TF1("f1","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+5.44*[4]*TMath::Landau(x,[5],[6],0)",0.05,1.0);
    TF1 *gaussAndPoly = new TF1("gaussAndPoly","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+[4]+[5]*x+[6]*x*x+[7]*x*x*x+[8]*x**4",0.05,1.5);

    //-----------------------------------------------------------------------------------------------
    //-------------- Start fitting Invariant Mass spectra to a function:  pi0 + background spectrum
    //-----------------------------------------------------------------------------------------------

    //--------------------------------------------------------------------

    cout <<"****************" <<endl;
    cout <<"Fitting pi0 total"<<endl;
    cout <<"****************" <<endl;

    c2->cd(1);

    gaussAndPoly->SetParameter(0,2938.0);
    gaussAndPoly->SetParameter(1,0.1304);
    gaussAndPoly->SetParameter(2,0.033);
    // gaussAndPoly->SetParameter(3,3.0);
    // gaussAndPoly->SetParameter(4,-68500.);
    // gaussAndPoly->SetParameter(5,108300.);
    // gaussAndPoly->SetParameter(6,-82150.);

    double par1 = gaussAndPoly->GetParameter(1);
    double par2 = gaussAndPoly->GetParameter(2);
    double par3 = gaussAndPoly->GetParameter(3);
    double par4 = gaussAndPoly->GetParameter(4);
    double par5 = gaussAndPoly->GetParameter(5);
    double par6 = gaussAndPoly->GetParameter(6);

    double par1lo = par1*0.80;
    double par2lo = par2*0.9;
    double par3lo = par3*0.8;

    double par1hi = par1*1.20;
    double par2hi = par2*1.1;
    double par3hi = par3*1.2;

    //gaussAndPoly->SetParLimits(0,10,10000);
    //gaussAndPoly->SetParLimits(1,par1lo,par1hi);
    //gaussAndPoly->SetParLimits(2,par2lo,par2hi);
    //gaussAndPoly->SetParLimits(3,par3lo,par3hi);
    //gaussAndPoly->SetParLimits(4,par4,par4);
    //gaussAndPoly->SetParLimits(5,par5,par5);
    //gaussAndPoly->SetParLimits(6,par6,par6);

    massHisto->Fit("gaussAndPoly","R","",0.05,1.5);

    gaussAndPoly->GetParameters(&par[0]);
    skewedGaussian->SetParameters(&par[0]);
    TF1 *fBackground = new TF1("fBackground","gaussAndPoly-skewedGaussian");
    skewedGaussian->SetLineColor(kRed);
    fBackground->SetLineColor(kBlue);

    skewedGaussian->Draw("same");
    fBackground->Draw("same");

    double par1 = gaussAndPoly->GetParameter(1);
    double par2 = gaussAndPoly->GetParameter(2);
    int ibin1 = (par1-2*par2)/0.005;
    int ibin2 = (par1+2*par2)/0.005;
    int ibin3 = (par1-par2)/0.005;
    int ibin4 = (par1+par2)/0.005;

    double pi0 = 0;
        for (int ibin = 1; ibin <= 100; ++ibin) {pi0 = pi0 + (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    double pi01 = 0;
        for (int ibin = ibin3; ibin <= ibin4; ++ibin) {pi01 = pi01 + (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    double pi02 = 0;
        for (int ibin = ibin1; ibin <= ibin2; ++ibin) {pi02 = pi02 + (skewedGaussian->Eval( massHisto->GetBinCenter(ibin) ));}
    double bgd1 = 0;
        for (int ibin = ibin3; ibin <= ibin4; ++ibin) {bgd1 = bgd1 + (fBackground->Eval( massHisto->GetBinCenter(ibin) ));}
    double bgd2 = 0;
        for (int ibin = ibin1; ibin <= ibin2; ++ibin) {bgd2 = bgd2 + (fBackground->Eval( massHisto->GetBinCenter(ibin) ));}

    double pi0_mass = gaussAndPoly->GetParameter(1);
    double pi0_mass_sigma = gaussAndPoly->GetParError(1);
    double pi0_width = gaussAndPoly->GetParameter(2);
    double pi0_width_sigma = gaussAndPoly->GetParError(2);
    double rsq = gaussAndPoly->GetChisquare()/gaussAndPoly->GetNDF();
    //--------------------------------------------------------------------

    int ipi0  = (int)pi0;
    int ipi01 = (int)pi01;
    int ipi02 = (int)pi02;

    int ibgd1 = (int)bgd1;
    int ibgd2 = (int)bgd2;


    double sigfac1 = pi01/(pi01+bgd1);
    double sigfac2 = pi02/(pi02+bgd2);
    double sigfac1_error = sigfac1*sqrt(1/pi01 +1/(pi01+bgd1));
    double sigfac2_error = sigfac2*sqrt(1/pi02 +1/(pi02+bgd2));

    c2->SaveAs(pdfName.c_str());


    // file.Close();

    //----------------------------------------------------------------------------
    //------------ All of the fits and calculations are done. Now write out the final results.
    //----------------------------------------------------------------------------

    cout <<" " << endl;
    cout <<setw(40)<<" Total Pi0s from the fits to Single Run -  Skewed Gaussian + Polynomial Background" << endl<<endl;

    cout <<"     "<<setw(12)<<"Pi0s-all"<<setw(12)<<"Pi0s-1sig"<<setw(12)<<"Pi0s-2sig"<<setw(12)<<"Bgd_1sig"<<setw(12)<<"Bgd_2sig"<< endl<<endl;

    cout.precision(4);

    cout <<"     "<<setw(12)<<ipi0<<setw(12)<<ipi01<<setw(12)<<ipi02<<setw(12)<<ibgd1<<setw(12)<<ibgd2<< endl;

    // Write output to a file


    cout <<" " << endl;

    cout << "signal Fraction 1 sigma = "<<sigfac1<<"  "<<sigfac1_error<<endl;
    cout << "signal Fraction 2 sigma = "<<sigfac2<<"  "<<sigfac2_error<<endl;
    cout << "pi0 mass  = "<<pi0_mass<<"  "<<pi0_mass_sigma<<endl;
    cout << "pi0 width = "<<pi0_width<<"  "<<pi0_width_sigma<<endl;
    cout << "reduced chi-square = "<<rsq<<endl;

    ofstream my_file(outName.c_str());

    my_file <<" " << endl;
    my_file <<setw(40)<<" Total Pi0s from the fits to Single Run -  Skewed Gaussian + Polynomial Background" << endl<<endl;

    my_file <<"     "<<setw(12)<<"Pi0s-all"<<setw(12)<<"Pi0s-1sig"<<setw(12)<<"Pi0s-2sig"<<setw(12)<<"Bgd_1sig"<<setw(12)<<"Bgd_2sig"<< endl<<endl;

    my_file.precision(4);

    my_file <<"     "<<setw(12)<<ipi0<<setw(12)<<ipi01<<setw(12)<<ipi02<<setw(12)<<ibgd1<<setw(12)<<ibgd2<< endl;

    my_file <<" " << endl;

    my_file << "signal Fraction 1 sigma = "<<sigfac1<<"  "<<sigfac1_error<<endl;
    my_file << "signal Fraction 2 sigma = "<<sigfac2<<"  "<<sigfac2_error<<endl;
    my_file << "pi0 mass  = "<<pi0_mass<<"  "<<pi0_mass_sigma<<endl;
    my_file << "pi0 width = "<<pi0_width<<"  "<<pi0_width_sigma<<endl;
    my_file << "reduced chi-square = "<<rsq<<endl;

};
