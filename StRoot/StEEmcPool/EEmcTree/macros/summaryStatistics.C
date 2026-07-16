
Double_t ftotal(Double_t *x, Double_t *par) {
   Double_t xx = x[0];
   Double_t arg = (xx-par[1])/par[2];
   Double_t sr = par[0]*TMath::Exp(-0.5*arg*arg);
   return sr ;
}

void summaryStatistics(string folder,string outputDir="/gpfs01/star/scratch/cnoga/summaryStatistics/") {

fprintf(stderr, "INFORMATION: Starting summaryStatistics\n");

string TriggerSelection = "((hardwareTriggers.mTrigArray == 470301) || (hardwareTriggers.mTrigArray == 480301)|| (hardwareTriggers.mTrigArray == 490301))";

// Parse run number from folder name string
string tmp = folder.substr(0,folder.length()-1);
string run = tmp.substr(tmp.rfind("/")+1);

TChain *part1Chain = new TChain("tree");
TChain *part1Chain_adc = new TChain("tree");
TChain *part1 = new TChain("tree");

TChain *part2Chain = new TChain("tree");
TChain *part2Chain_adc = new TChain("tree");
TChain *part2 = new TChain("tree");

TChain *part3Chain = new TChain("tree");
TChain *part3Chain_adc = new TChain("tree");
TChain *part3 = new TChain("tree");

string p1Chain = folder + "st_physics_1*Part1*";
string p1Chain_adc = folder + "st_physics_adc_*Part1*";
string p1All = folder + "*Part1*";

string p2Chain = folder + "st_physics_1*Part2*";
string p2Chain_adc = folder + "st_physics_adc_*Part2*";
string p2All = folder + "*Part2*";

string p3Chain = folder + "st_physics_1*Part3*";
string p3Chain_adc = folder + "st_physics_adc_*Part3*";
string p3All = folder + "*Part3*";

part1Chain->Add(p1Chain.c_str());
part1Chain_adc->Add(p1Chain_adc.c_str());
part1->Add(p1All.c_str());

part2Chain->Add(p2Chain.c_str());
part2Chain_adc->Add(p2Chain_adc.c_str());
part2->Add(p2All.c_str());

part3Chain->Add(p3Chain.c_str());
part3Chain_adc->Add(p3Chain_adc.c_str());
part3->Add(p3All.c_str());


// Print Summary of number of entries

cout << run << ", Folder: " << folder << endl;
cout << run << ", part1Chain->GetEntries():" << part1Chain->GetEntries() << endl;
cout << run << ", part1Chain_adc->GetEntries():" << part1Chain_adc->GetEntries() << endl;
cout << run << ", part2Chain->GetEntries():" << part2Chain->GetEntries() << endl;
cout << run << ", part2Chain_adc->GetEntries():" << part2Chain_adc->GetEntries() << endl;
cout << run << ", part3Chain->GetEntries():" << part3Chain->GetEntries() << endl;
cout << run << ", part3Chain_adc->GetEntries():" << part3Chain_adc->GetEntries() << endl;
cout << run << ", Entries part1: " << part1->GetEntries() << endl;
cout << run << ", Entries part2: " << part2->GetEntries() << endl;
cout << run << ", Entries part3: " << part3->GetEntries() << endl;
part3Chain->AddFriend( part1Chain, "Part1");
part3Chain_adc->AddFriend( part1Chain_adc, "Part1");
part3->AddFriend( part1, "Part1");


int a=part3->GetEntries();
int b=part1->GetEntries();

if (a != b) {
    /* Other analysis can proceed with some mismatched triggers, but we'll report zeros here */
    cout << run << ", Part 1 and Part 3 DO NOT HAVE THE SAME NUMBER OF ENTRIES" << endl;
    cout << run << ", EHT0 Triggers regular: 0" << endl;
    cout << run << ", EHT0 Triggers adc: 0" << endl;
    cout << run << ", EHT0 Triggers total: 0" << endl;
} else {
    cout << run << ", EHT0 Triggers regular: " << part3Chain->GetEntries(TriggerSelection.c_str()) << endl;
    cout << run << ", EHT0 Triggers adc: " << part3Chain_adc->GetEntries(TriggerSelection.c_str()) << endl;
    cout << run << ", EHT0 Triggers total: " << part3->GetEntries(TriggerSelection.c_str()) << endl;
}


pnord_analysis(run, part1, part3, outputDir, TriggerSelection);
poly_analysis(run, part1, part3, outputDir, TriggerSelection);
cheby_analysis(run, part1, part3, outputDir, TriggerSelection);

}

void pnord_analysis(string run, TChain *part1, TChain *part3, string outputDir, string TriggerSelection) {

// Plot some histograms and write them to file
TCanvas* x = new TCanvas();

int currentPad = 1;
x->Divide(2,2);
x->cd(currentPad++);
string tmp = TriggerSelection + " && (pi0.M > 0&& pi0.M<0.3)";
part3->Draw("pi0.M",tmp.c_str());
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
    htemp->SetName("masshisto1");
    cout << run << ",  pi0 mean mass1 is " << masshisto1->GetMean() << endl;
    cout << run << ",  pi0 mean mass1 error is " << masshisto1->GetMeanError() << endl;
    cout << run << ", entries = " << masshisto1->GetEntries() << endl;
    double Pi0_Bgd_1 = masshisto1->Integral(33,55);
    double  Bgd_1 = masshisto1->Integral(70,92);
    double Signal_1 =(Pi0_Bgd_1)-Bgd_1;
    double Signal_Fraction_1 = Signal_1/(Pi0_Bgd_1);
    cout << run<< ", peak integral = " <<Pi0_Bgd_1 << endl;
    cout << run<< ", background = " << Bgd_1 << endl;
    cout << run<< ", # of pi0's = " << Signal_1 << endl;
    cout << run<< ", signal fraction = "<< Signal_Fraction_1 <<endl;
    //TF1 *ftot = new TF1("ftot",ftotal,0,0.3,4);
    //TF1 *ftot = new TF1("ftot","[3]+x*[4]+5.44*[0]*TMath::Landau(x,[1],[2],0)",0,.3);
    TF1 *ftot = new TF1("ftot","[3]+5.44*[0]*TMath::Landau(x,[1],[2],0)",0,.3);
    Double_t norm = masshisto1->GetMaximum();
    ftot->SetParameters(norm,0.15,0.03);
    //ftot->SetParLimits(0,.3*norm,norm);
    //
    //masshisto1->Fit("ftot","b");
    masshisto1->Fit("ftot","b");
    masshisto1->SetName("hIM_pi0");
} else {
    cout << run << ", NO EVENTS MATCHED hardwareTriggers.mTrigArray == 470301, 480301, or 490301" << endl;
};

x->cd(currentPad++);
part3->Draw("pi0.PT", TriggerSelection.c_str());
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
    htemp->SetName("pi0PT");
}

x->cd(currentPad++);
part1->Draw("nTowers", TriggerSelection.c_str());
//TH1F *htemp = (TH1F*)gPad->GetSelectedPad();
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
    htemp->SetName("ntowers1");
    cout << run << ",  ntowers1 mean is " << ntowers1->GetMean() << endl;
    cout << run << ",  ntowers1 mean error is " << ntowers1->GetMeanError() << endl;
} else {
    cout << run << ", NO EVENTS MATCHED hardwareTriggers.mTrigArray == 470301, 480301, or 490301" << endl;
};

x->cd(currentPad++);
part1->Draw("mBunchCrossing48bit");
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
    string histName = "Run" + run + "_bunchCrossing";
    htemp->SetName(histName.c_str());
}

string output = outputDir + "/" + run + "_summaryStatistics.pdf";
c1->Print(output.c_str());

}
void cheby_analysis(string run, TChain *part1, TChain *part3, string outputDir, string TriggerSelection ) {

  /*
 ****************************** QA on Fills ***************************************
  
  
           Author: Shirvel Stanislaus -- 18 June 2020
  
 ***********************************************************************************
      JD is doing QA run by run without doing fits.

      This macro will do QA Fill by Fill by doing fits on the pi0 invariant mass histogram.

      Signal is fitted using a Skewed Gaussian and the background using a chebyshev polynomial

 ***********************************************************************************
  */

    //TFile *file = new TFile("Fill17352.root");

TCanvas *c2 = new TCanvas("c2","2015 Fill QA",200,10,800,600);

 Double_t par[11];   //   Define the parameters used for the fit -- 11 parameters

    //-----------------------------------------------------------------------------------------
    //-------------- Define the skewed Gaussian functions for pi0 peak in the histogram -------
    //-----------------------------------------------------------------------------------------

TF1 *fg = new TF1("fg","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)",0.05,1.0);


    //---------------------------------------------------------------------------------------------
    //------- Define the function to fit histograms: skewed Gaussian + Chebyshev polynomial -------
    //
    //   There are 10 parameters: 0-3 for the skewed Gaussian, 4-8 for the background Cheby polynomial
    //---------------------------------------------------------------------------------------------

TF1 *f1 = new TF1("f1","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+[9]*([4]+[5]*x+[6]*(2*x**2-1)+[7]*(4*x**3-3*x)+[8]*(8*x**4-8*x**2+1))",0.05,1.0);


//-----------------------------------------------------------------------------------------------
//-------------- Start fitting Invariant Mass spectra to a function:  pi0 + bacground spectrum
//-----------------------------------------------------------------------------------------------


//--------------------------------------------------------------------

 cout <<"****************"<<endl;
 cout <<"Fitting pi0 total"<<endl;
 cout <<"****************"<<endl;

c2->cd(1);

 f1->SetParameter(0,2938.0);
 f1->SetParameter(1,0.1304);
 f1->SetParameter(2,0.027);  // pmn -changed from 0.02222
 f1->SetParameter(3,3.0);
 f1->SetParameter(4,-68500.);
 f1->SetParameter(5,108300.);
 f1->SetParameter(6,-82150.);
 f1->SetParameter(7,33480.);
 f1->SetParameter(8,-13660.);
 f1->SetParameter(9,1.0);

double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
double par3 = f1->GetParameter(3);
double par4 = f1->GetParameter(4);
double par5 = f1->GetParameter(5);
double par6 = f1->GetParameter(6);
double par7 = f1->GetParameter(7);
double par8 = f1->GetParameter(8);

double par1lo = par1*0.80;
double par1hi = par1*1.20;
double par2lo = par2*0.8;
double par2hi = par2*1.2;
double par3lo = par3*0.8;
double par3hi = par3*1.2;

f1->SetParLimits(0,10,10000);
f1->SetParLimits(1,par1lo,par1hi);
f1->SetParLimits(2,par2lo,par2hi);
f1->SetParLimits(3,par3lo,par3hi);
f1->SetParLimits(4,par4,par4);
f1->SetParLimits(5,par5,par5);
f1->SetParLimits(6,par6,par6);
f1->SetParLimits(7,par7,par7);
f1->SetParLimits(8,par8,par8);

part3->Draw("pi0.M",(TriggerSelection + " && (pi0.M > 0&& pi0.M<1.5)").c_str());
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
  htemp->SetName("hIM_pi0");
} else {
  return;
}


//hIM_pi0->Rebin(2);
hIM_pi0->Fit("f1","R","",0.05,0.5);

double par0 = f1->GetParameter(0);
double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
double par3 = f1->GetParameter(3);

double par4lo = par4*1.05;
double par4hi = par4*0.95;
double par5lo = par5*0.95;
double par5hi = par5*1.05;
double par6lo = par6*1.05;
double par6hi = par6*0.95;
double par7lo = par7*0.95;
double par7hi = par7*1.05;
double par8lo = par8*1.05;
double par8hi = par8*0.95;

f1->SetParLimits(0,par0,par0);
f1->SetParLimits(1,par1,par1);
f1->SetParLimits(2,par2,par2);
f1->SetParLimits(3,par3,par3);
f1->SetParLimits(4,par4lo,par4hi);
f1->SetParLimits(5,par5lo,par5hi);
f1->SetParLimits(6,par6lo,par6hi);
f1->SetParLimits(7,par7lo,par7hi);
f1->SetParLimits(8,par8lo,par8hi);

hIM_pi0->Fit("f1","R","",0.05,0.5);

double par0lo = par0*0.95;
double par0hi = par0*1.05;
double par1lo = par1*0.95;
double par1hi = par1*1.05;
double par2lo = par2*0.8;
double par2hi = par2*1.2;
double par3lo = par3*0.8;
double par3hi = par3*1.2;

double par4 = f1->GetParameter(4);
double par5 = f1->GetParameter(5);
double par6 = f1->GetParameter(6);
double par7 = f1->GetParameter(7);
double par8 = f1->GetParameter(8);

f1->SetParLimits(0,par0lo,par0hi);
f1->SetParLimits(1,par1lo,par1hi);
f1->SetParLimits(2,par2lo,par2hi);
f1->SetParLimits(3,par3lo,par3hi);
f1->SetParLimits(4,par4,par4);
f1->SetParLimits(5,par5,par5);
f1->SetParLimits(6,par6,par6);
f1->SetParLimits(7,par7,par7);
f1->SetParLimits(8,par8,par8);

hIM_pi0->Fit("f1","R","",0.05,0.5);

double par0 = f1->GetParameter(0);
double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
double par3 = f1->GetParameter(3);
double par4 = f1->GetParameter(4);
double par5 = f1->GetParameter(5);
double par6 = f1->GetParameter(6);
double par7 = f1->GetParameter(7);
double par8 = f1->GetParameter(8);
double par9 = f1->GetParameter(9);

double par0lo = par0*0.9;
double par0hi = par0*1.1;
double par1lo = par1*0.9;
double par1hi = par1*1.1;
double par2lo = par2*0.8;
double par2hi = par2*1.2;
double par3lo = par3*0.9;
double par3hi = par3*1.1;
double par4lo = par4*1.1;
double par4hi = par4*0.9;
double par5lo = par5*0.9;
double par5hi = par5*1.1;
double par6lo = par6*1.1;
double par6hi = par6*0.9;
double par7lo = par7*0.9;
double par7hi = par7*1.1;
double par8lo = par8*1.1;
double par8hi = par8*0.9;
double par9lo = par9*0.9;
double par9hi = par9*1.1;

f1->SetParLimits(4,par4lo,par4hi);
f1->SetParLimits(5,par5lo,par5hi);
f1->SetParLimits(6,par6lo,par6hi);
f1->SetParLimits(7,par7lo,par7hi);
f1->SetParLimits(8,par8lo,par8hi);
f1->SetParLimits(9,par9lo,par9hi);

hIM_pi0->Fit("f1","R","",0.06,0.5);

f1->GetParameters(&par[0]);
fg->SetParameters(&par[0]);
TF1 *fbg = new TF1("fbg","f1-fg");
fg->SetLineColor(kRed);
fbg->SetLineColor(kBlue);

fg->Draw("same");
fbg->Draw("same");

double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
 int ibin1 = (par1-2*par2)/0.005;
 int ibin2 = (par1+2*par2)/0.005;
 int ibin3 = (par1-par2)/0.005;
 int ibin4 = (par1+par2)/0.005;

double pi0 = 0;
 for (int ibin = 1; ibin <= 100; ++ibin) {pi0 = pi0 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double pi01 = 0;
 for (int ibin = ibin3; ibin <= ibin4; ++ibin) {pi01 = pi01 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double pi02 = 0;
 for (int ibin = ibin1; ibin <= ibin2; ++ibin) {pi02 = pi02 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double bgd1 = 0;
 for (int ibin = ibin3; ibin <= ibin4; ++ibin) {bgd1 = bgd1 +  (fbg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double bgd2 = 0;
 for (int ibin = ibin1; ibin <= ibin2; ++ibin) {bgd2 = bgd2 +  (fbg->Eval( hIM_pi0->GetBinCenter(ibin) ));}

double pi0_mass = f1->GetParameter(1);
double pi0_mass_sigma = f1->GetParError(1);
double pi0_width = f1->GetParameter(2);
double pi0_width_sigma = f1->GetParError(2);
double rsq = f1->GetChisquare()/f1->GetNDF();
//--------------------------------------------------------------------

 int ipi0= (int)pi0;
 int ipi01 = (int)pi01;
 int ipi02 = (int)pi02;

 int ibgd1 = (int)bgd1;
 int ibgd2 = (int)bgd2;


 double sigfac1 = pi01/(pi01+bgd1);
 double sigfac2 = pi02/(pi02+bgd2);
 double sigfac1_error = sigfac1*sqrt(1/pi01 +1/(pi01+bgd1));
 double sigfac2_error = sigfac2*sqrt(1/pi02 +1/(pi02+bgd2));
   
 string pdfName = outputDir+"/Run_"+run+"_QA_cheby_stat.pdf";
 c2->SaveAs(pdfName.c_str());

 
 
 // file.Close();

    //----------------------------------------------------------------------------
    //------------ All of the fits and calculations are done. Now write out the final results.
    //----------------------------------------------------------------------------

cout <<" " << endl;
 cout <<setw(40)<<" Total Pi0s from the fits to Single Run -  Skewed Gaussian + Chebeshev Background" << endl<<endl;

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

 string fileName = outputDir+"/Run_"+run+"_QA_cheby_stat.out";
 ofstream my_file(fileName.c_str());

my_file <<" " << endl;
 my_file <<setw(40)<<" Total Pi0s from the fits to Single Run -  Skewed Gaussian + Chebeshev Background" << endl<<endl;

 my_file <<"     "<<setw(12)<<"Pi0s-all"<<setw(12)<<"Pi0s-1sig"<<setw(12)<<"Pi0s-2sig"<<setw(12)<<"Bgd_1sig"<<setw(12)<<"Bgd_2sig"<< endl<<endl;

 my_file.precision(4);

 my_file <<"     "<<setw(12)<<ipi0<<setw(12)<<ipi01<<setw(12)<<ipi02<<setw(12)<<ibgd1<<setw(12)<<ibgd2<< endl;

 
my_file <<" " << endl;

 my_file << "signal Fraction 1 sigma = "<<sigfac1<<"  "<<sigfac1_error<<endl;
 my_file << "signal Fraction 2 sigma = "<<sigfac2<<"  "<<sigfac2_error<<endl;
 my_file << "pi0 mass  = "<<pi0_mass<<"  "<<pi0_mass_sigma<<endl;
 my_file << "pi0 width = "<<pi0_width<<"  "<<pi0_width_sigma<<endl;
 my_file << "reduced chi-square = "<<rsq<<endl;

}


void poly_analysis(string run, TChain *part1, TChain *part3, string outputDir, string TriggerSelection) {

  /*
 ****************************** QA on Fills ***************************************
  
  
           Author: Shirvel Stanislaus -- 18 June 2020
  
 ***********************************************************************************
      JD is doing QA run by run without doing fits.

      This macro will do QA Fill by Fill by doing fits on the pi0 invariant mass histogram.

      Signal is fitted using a Skewed Gaussian and the background using a chebyshev polynomial

 ***********************************************************************************
  */

    //TFile *file = new TFile("Fill17352.root");

TCanvas *c2 = new TCanvas("c2","2015 Fill QA",200,10,800,600);

 Double_t par[11];   //   Define the parameters used for the fit -- 11 parameters

    //-----------------------------------------------------------------------------------------
    //-------------- Define the skewed Gaussian functions for pi0 peak in the histogram -------
    //-----------------------------------------------------------------------------------------

TF1 *fg = new TF1("fg","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)",0.05,0.5);


    //---------------------------------------------------------------------------------------------
    //------- Define the function to fit histograms: skewed Gaussian + Chebyshev polynomial -------
    //
    //   There are 10 parameters: 0-3 for the skewed Gaussian, 4-8 for the background Cheby polynomial
    //---------------------------------------------------------------------------------------------

//TF1 *f1 = new TF1("f1","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+5.44*[4]*TMath::Landau(x,[5],[6],0)",0.05,1.0);
TF1 *f1 = new TF1("f1","[0]*exp(-0.5*((x-[1])/([2]*(1+[3]*(x-[1]))))**2)+[4]+[5]*x+[6]*x*x+[7]*x*x*x+[8]*x**4",0.05,1.5);


//-----------------------------------------------------------------------------------------------
//-------------- Start fitting Invariant Mass spectra to a function:  pi0 + bacground spectrum
//-----------------------------------------------------------------------------------------------


//--------------------------------------------------------------------

 cout <<"****************"<<endl;
 cout <<"Fitting pi0 total"<<endl;
 cout <<"****************"<<endl;

c2->cd(1);

 f1->SetParameter(0,2938.0);
 f1->SetParameter(1,0.1304);
 f1->SetParameter(2,0.033);
// f1->SetParameter(3,3.0);
// f1->SetParameter(4,-68500.);
// f1->SetParameter(5,108300.);
// f1->SetParameter(6,-82150.);

double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
double par3 = f1->GetParameter(3);
double par4 = f1->GetParameter(4);
double par5 = f1->GetParameter(5);
double par6 = f1->GetParameter(6);

double par1lo = par1*0.80;
double par1hi = par1*1.20;
double par2lo = par2*0.9;
double par2hi = par2*1.1;
double par3lo = par3*0.8;
double par3hi = par3*1.2;

//f1->SetParLimits(0,10,10000);
//f1->SetParLimits(1,par1lo,par1hi);
//f1->SetParLimits(2,par2lo,par2hi);
//f1->SetParLimits(3,par3lo,par3hi);
//f1->SetParLimits(4,par4,par4);
//f1->SetParLimits(5,par5,par5);
//f1->SetParLimits(6,par6,par6);

part3->Draw("pi0.M",(TriggerSelection + " && (pi0.M > 0&& pi0.M<1.5)").c_str());
TH1F *htemp = (TH1F*)gPad->GetPrimitive("htemp");
if (htemp != 0) {
  htemp->SetName("hIM_pi0");
} else {
  return;
}

hIM_pi0->Fit("f1","R","",0.05,1.5);

f1->GetParameters(&par[0]);
fg->SetParameters(&par[0]);
TF1 *fbg = new TF1("fbg","f1-fg");
fg->SetLineColor(kRed);
fbg->SetLineColor(kBlue);

fg->Draw("same");
fbg->Draw("same");


double par1 = f1->GetParameter(1);
double par2 = f1->GetParameter(2);
 int ibin1 = (par1-2*par2)/0.005;
 int ibin2 = (par1+2*par2)/0.005;
 int ibin3 = (par1-par2)/0.005;
 int ibin4 = (par1+par2)/0.005;

double pi0 = 0;
 for (int ibin = 1; ibin <= 100; ++ibin) {pi0 = pi0 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double pi01 = 0;
 for (int ibin = ibin3; ibin <= ibin4; ++ibin) {pi01 = pi01 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double pi02 = 0;
 for (int ibin = ibin1; ibin <= ibin2; ++ibin) {pi02 = pi02 +  (fg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double bgd1 = 0;
 for (int ibin = ibin3; ibin <= ibin4; ++ibin) {bgd1 = bgd1 +  (fbg->Eval( hIM_pi0->GetBinCenter(ibin) ));}
double bgd2 = 0;
 for (int ibin = ibin1; ibin <= ibin2; ++ibin) {bgd2 = bgd2 +  (fbg->Eval( hIM_pi0->GetBinCenter(ibin) ));}

double pi0_mass = f1->GetParameter(1);
double pi0_mass_sigma = f1->GetParError(1);
double pi0_width = f1->GetParameter(2);
double pi0_width_sigma = f1->GetParError(2);
double rsq = f1->GetChisquare()/f1->GetNDF();
//--------------------------------------------------------------------

 int ipi0= (int)pi0;
 int ipi01 = (int)pi01;
 int ipi02 = (int)pi02;

 int ibgd1 = (int)bgd1;
 int ibgd2 = (int)bgd2;


 double sigfac1 = pi01/(pi01+bgd1);
 double sigfac2 = pi02/(pi02+bgd2);
 double sigfac1_error = sigfac1*sqrt(1/pi01 +1/(pi01+bgd1));
 double sigfac2_error = sigfac2*sqrt(1/pi02 +1/(pi02+bgd2));
   
 string pdfName = outputDir+"/Run_"+run+"_QA_poly_stat.pdf";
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

 string fileName = outputDir+"/Run_"+run+"_QA_poly_stat.out";
 ofstream my_file(fileName.c_str());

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

}



