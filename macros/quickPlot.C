TChain *part1Chain = new TChain("tree");
TChain *part3Chain = new TChain("tree");

void plotEveryPi0() {
    part3Chain->Draw("pi0.PT:pi0.M >> everyPi0","pi0.M>0&&pi0.M<0.3&&pi0.PT<15","cont");
    // Get the histogram object
    TH2* histogram = dynamic_cast<TH2*>(gPad->GetPrimitive( "everyPi0"));
    if (histogram) {
      // Enable the statistics box
      histogram->SetStats(kTRUE);
      histogram->GetXaxis()->SetTitle("Pi0 Mass");
      histogram->GetYaxis()->SetTitle("Pi0 PT");
      histogram->GetXaxis()->SetRangeUser(0, 0.3);
      histogram->GetYaxis()->SetRangeUser(0, 15);
    }
}

void plotEHT0only() {
    part3Chain->AddFriend( part1Chain, "Part1");
    part3Chain->Draw("pi0.PT:pi0.M >> EHT0selected","pi0.M>0&&pi0.M<0.3&&pi0.PT<15&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)","cont");
    // Get the histogram object
    TH2* histogram = dynamic_cast<TH2*>(gPad->GetPrimitive("EHT0selected"));
    if (histogram) {
      // Enable the statistics box
      histogram->SetStats(kTRUE);
      histogram->GetXaxis()->SetTitle("Pi0 Mass");
      histogram->GetYaxis()->SetTitle("Pi0 PT");
      histogram->GetXaxis()->SetRangeUser(0, 0.3);
      histogram->GetYaxis()->SetRangeUser(0, 15);
    }
}

void drawPageLabel(const char* myLabel) {
    //Create an overlay pad covering the entire canvas
    TPad* overlayPad = new TPad("overlayPad", "overlayPad", 0, 0, 1, 1);
    overlayPad->SetFillStyle(0);  // Make the pad transparent
    overlayPad->SetFillColor(0);
    overlayPad->SetFrameFillStyle(0);
    overlayPad->SetFrameBorderMode(0);
    overlayPad->Draw();
    
    overlayPad->cd();  // Switch to the overlay pad

    TPaveText* text = new TPaveText(0.45, 0.49, 0.85, 0.53);  // Adjust the position as desired
    text->AddText(myLabel);
    text->SetFillColor(0);
    text->SetBorderSize(1);
    text->SetTextAlign(22);
    text->Draw();
}


zachPlot1b() {

int nbins = 30;
float xmin = 0;
float xmax = 0.3 ;

TH1F* hist1 = new TH1F("hist1", "Histogram 1", nbins, xmin, xmax);
TH1F* hist2 = new TH1F("hist2", "Histogram 2", nbins, xmin, xmax);
TH1F* hist3 = new TH1F("hist3", "Histogram 3", nbins, xmin, xmax);
TH1F* hist4 = new TH1F("hist4", "Histogram 4", nbins, xmin, xmax);
TH1F* hist5 = new TH1F("hist5", "Histogram 5", nbins, xmin, xmax);

part3Chain->Draw("pi0.M >> hist1","pi0.M>0&&pi0.M<0.3&&pi0.PT<4&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)");
part3Chain->Draw("pi0.M >> hist2","pi0.M>0&&pi0.M<0.3&&pi0.PT>=4&&pi0.PT<5&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)");
part3Chain->Draw("pi0.M >> hist3","pi0.M>0&&pi0.M<0.3&&pi0.PT>=5&&pi0.PT<6&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)");
part3Chain->Draw("pi0.M >> hist4","pi0.M>0&&pi0.M<0.3&&pi0.PT>=6&&pi0.PT<7&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)");
part3Chain->Draw("pi0.M >> hist5","pi0.M>0&&pi0.M<0.3&&pi0.PT>=7&&(hardwareTriggers.mTrigArray==470301||hardwareTriggers.mTrigArray==480301||hardwareTriggers.mTrigArray==490301)");

hist1->SetFillColor(kBlue);  // Set fill color for histogram 1
hist2->SetFillColor(kRed);   // Set fill color for histogram 2
hist3->SetFillColor(kYellow);
hist4->SetFillColor(kGreen);
hist5->SetFillColor(kOrange);

// Create a THStack object
THStack* stack = new THStack("stack", "Pi0 Mass");

// Add the histograms to the stack
stack->Add(hist1);
stack->Add(hist2);
stack->Add(hist3);
stack->Add(hist4);
stack->Add(hist5);

// Add more histograms to the stack

// Draw the stacked histogram
stack->Draw("hist");


TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);  // Adjust the legend position as desired
legend->AddEntry(hist1, "PT < 4", "f");
legend->AddEntry(hist2, "PT >= 4 && PT < 5", "f");
legend->AddEntry(hist3, "PT >= 5 && PT < 6", "f");
legend->AddEntry(hist4, "PT >= 6 && PT < 7", "f");
legend->AddEntry(hist5, "PT >= 7", "f");
// Add entries for other histograms as needed
legend->Draw();

} 

zachPlot1() {

int nbins = 30;
float xmin = 0;
float xmax = 0.3 ;

TH1F* hist1 = new TH1F("hist1", "Histogram 1", nbins, xmin, xmax);
TH1F* hist2 = new TH1F("hist2", "Histogram 2", nbins, xmin, xmax);
TH1F* hist3 = new TH1F("hist3", "Histogram 3", nbins, xmin, xmax);
TH1F* hist4 = new TH1F("hist4", "Histogram 4", nbins, xmin, xmax);
TH1F* hist5 = new TH1F("hist5", "Histogram 5", nbins, xmin, xmax);

part3Chain->Draw("pi0.M >> hist1","pi0.M>0&&pi0.M<0.3&&pi0.PT<4");
part3Chain->Draw("pi0.M >> hist2","pi0.M>0&&pi0.M<0.3&&pi0.PT>=4&&pi0.PT<5");
part3Chain->Draw("pi0.M >> hist3","pi0.M>0&&pi0.M<0.3&&pi0.PT>=5&&pi0.PT<6");
part3Chain->Draw("pi0.M >> hist4","pi0.M>0&&pi0.M<0.3&&pi0.PT>=6&&pi0.PT<7");
part3Chain->Draw("pi0.M >> hist5","pi0.M>0&&pi0.M<0.3&&pi0.PT>=7");

hist1->SetFillColor(kBlue);  // Set fill color for histogram 1
hist2->SetFillColor(kRed);   // Set fill color for histogram 2
hist3->SetFillColor(kYellow);
hist4->SetFillColor(kGreen);
hist5->SetFillColor(kOrange);

// Create a THStack object
THStack* stack = new THStack("stack", "Pi0 Mass");

// Add the histograms to the stack
stack->Add(hist1);
stack->Add(hist2);
stack->Add(hist3);
stack->Add(hist4);
stack->Add(hist5);

// Add more histograms to the stack

// Draw the stacked histogram
stack->Draw("hist");


TLegend* legend = new TLegend(0.7, 0.7, 0.9, 0.9);  // Adjust the legend position as desired
legend->AddEntry(hist1, "PT < 4", "f");
legend->AddEntry(hist2, "PT >= 4 && PT < 5", "f");
legend->AddEntry(hist3, "PT >= 5 && PT < 6", "f");
legend->AddEntry(hist4, "PT >= 6 && PT < 7", "f");
legend->AddEntry(hist5, "PT >= 7", "f");
// Add entries for other histograms as needed
legend->Draw();

} 

zachPlot2() {

int nbins = 30;
float xmin = 0;
float xmax = 0.3 ;

TH1F* hist3 = new TH1F("hist3", "Histogram 3", nbins, xmin, xmax);
TH1F* hist4 = new TH1F("hist4", "Histogram 4", nbins, xmin, xmax);
TH1F* hist5 = new TH1F("hist5", "Histogram 5", nbins, xmin, xmax);

part3Chain->Draw("pi0.M >> hist3","pi0.M>0&&pi0.M<0.3&&pi0.PT>=5&&pi0.PT<6");
part3Chain->Draw("pi0.M >> hist4","pi0.M>0&&pi0.M<0.3&&pi0.PT>=6&&pi0.PT<7");
part3Chain->Draw("pi0.M >> hist5","pi0.M>0&&pi0.M<0.3&&pi0.PT>=7");

hist3->SetFillColor(kYellow);
hist4->SetFillColor(kGreen);
hist5->SetFillColor(kOrange);

// Create a THStack object
THStack* stackBigPT = new THStack("stackBigPT", "Pi0 Mass");

// Add the histograms to the stack
stackBigPT->Add(hist3);
stackBigPT->Add(hist4);
stackBigPT->Add(hist5);

// Add more histograms to the stack

// Draw the stacked histogram
stackBigPT->Draw("hist");

TLegend* legend2 = new TLegend(0.7, 0.7, 0.9, 0.9);
legend2->AddEntry(hist3, "PT >= 5 && PT < 6", "f");
legend2->AddEntry(hist4, "PT >= 6 && PT < 7", "f");
legend2->AddEntry(hist5, "PT >= 7", "f");
legend2->Draw();

}

int quickPlot() {

TCanvas* myCanvas = new TCanvas("myCanvas","2015 Run QA",200,10,800,600);

int currentPad = 1;
myCanvas->Divide(2,2);

part1Chain->Add("st_physics_*Part1*");
part1Chain->Add("st_physics_adc_*Part1*");
part3Chain->Add("st_physics_*Part3*");
part3Chain->Add("st_physics_adc_*Part3*");


myCanvas->cd(currentPad++);
plotEveryPi0();
myCanvas->Update();

myCanvas->cd(currentPad++);
plotEHT0only();
myCanvas->Update();

myCanvas->cd(currentPad++);
zachPlot1();

myCanvas->cd(currentPad++);
zachPlot1b();


myCanvas->cd();
drawPageLabel("The Quick Brown Fox Jumps Over The Lazy Dog");
myCanvas->Update();

myCanvas->Print("histogram.pdf");  

}
