// plot_tree_hist_comparison.C
//
// Make a landscape PDF from a histogram comparison ROOT file
// produced by macros/hist_tree_values.C.
//
// Layout:
//   - one variable per page
//   - landscape page
//   - top:    OLD and NEW value histograms overlaid
//             plus binned residual NEW - OLD counts on a right-side y-axis
//   - bottom: NEW - OLD value-difference histogram, semi-log y-axis
//
// Usage:
//   root4star -b -q 'macros/plot_tree_hist_comparison.C++("hist_file.root","plots.pdf")'
//
// Optional:
//   root4star -b -q 'macros/plot_tree_hist_comparison.C++("hist_file.root","plots.pdf",0)'
//      onlyInteresting = 1 default: plot leaves with nonzero diff or length mismatch
//      onlyInteresting = 0: plot all leaves

#include <TFile.h>
#include <TKey.h>
#include <TH1.h>
#include <TCanvas.h>
#include <TPad.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TROOT.h>
#include <TObject.h>
#include <TAxis.h>
#include <TGraph.h>
#include <TGaxis.h>
#include <TLine.h>

#include <iostream>
#include <vector>
#include <string>
#include <cstdio>
#include <cstring>
#include <cmath>

using std::cout;
using std::endl;
using std::vector;
using std::string;

struct HistGroup {
    string suffix;
    string label;

    TH1* hOld;
    TH1* hNew;
    TH1* hDiff;
    TH1* hRelDiff;
    TH1* hOldN;
    TH1* hNewN;

    HistGroup() {
        suffix = "";
        label = "";
        hOld = 0;
        hNew = 0;
        hDiff = 0;
        hRelDiff = 0;
        hOldN = 0;
        hNewN = 0;
    }
};

static bool startsWith(const string& s, const string& prefix) {
    if (s.size() < prefix.size()) return false;
    return s.substr(0, prefix.size()) == prefix;
}

static string stripPrefixNumber(const string& name, const string& prefix) {
    if (!startsWith(name, prefix)) return "";
    return name.substr(prefix.size());
}

static string labelFromTitle(TH1* h) {
    if (!h) return "";

    string title = h->GetTitle();

    size_t pos = title.find(": ");
    if (pos != string::npos) {
        return title.substr(pos + 2);
    }

    return title;
}

static TH1* getHist(TFile* f, const string& name) {
    if (!f) return 0;

    TObject* obj = f->Get(name.c_str());
    if (!obj) return 0;
    if (!obj->InheritsFrom("TH1")) return 0;

    return (TH1*)obj;
}

static double histMax(TH1* a, TH1* b) {
    double m = 0.0;

    if (a && a->GetMaximum() > m) m = a->GetMaximum();
    if (b && b->GetMaximum() > m) m = b->GetMaximum();

    if (m <= 0.0) m = 1.0;

    return m;
}

static void configureAxisText(TH1* h) {
    if (!h) return;

    h->GetXaxis()->SetTitleSize(0.045);
    h->GetYaxis()->SetTitleSize(0.042);

    h->GetXaxis()->SetLabelSize(0.038);
    h->GetYaxis()->SetLabelSize(0.036);

    h->GetXaxis()->SetTitleOffset(1.05);
    h->GetYaxis()->SetTitleOffset(0.90);

    h->GetXaxis()->SetNoExponent(kFALSE);
    h->GetXaxis()->SetMoreLogLabels(kTRUE);

    h->GetXaxis()->CenterTitle();
    h->GetYaxis()->CenterTitle();
}

static void getResidualRange(TH1* hOld, TH1* hNew, double& rmin, double& rmax) {
    rmin = 0.0;
    rmax = 0.0;

    if (!hOld || !hNew) return;

    int nb = hOld->GetNbinsX();
    if (hNew->GetNbinsX() < nb) nb = hNew->GetNbinsX();

    for (int i = 1; i <= nb; ++i) {
        double r = hNew->GetBinContent(i) - hOld->GetBinContent(i);

        if (i == 1) {
            rmin = r;
            rmax = r;
        } else {
            if (r < rmin) rmin = r;
            if (r > rmax) rmax = r;
        }
    }

    // Make the residual axis symmetric around zero.
    double maxAbs = fabs(rmin);
    if (fabs(rmax) > maxAbs) maxAbs = fabs(rmax);

    if (maxAbs <= 0.0) maxAbs = 1.0;

    rmin = -maxAbs;
    rmax =  maxAbs;
}

static double mapResidualToPadY(double r, double rmin, double rmax, double ymin, double ymax) {
    if (rmax == rmin) return 0.5 * (ymin + ymax);

    return ymin + (r - rmin) * (ymax - ymin) / (rmax - rmin);
}

static void drawResidualOnRightAxis(TH1* hOld, TH1* hNew, double padYmin, double padYmax) {
    if (!hOld || !hNew) return;

    int nb = hOld->GetNbinsX();
    if (hNew->GetNbinsX() < nb) nb = hNew->GetNbinsX();

    if (nb <= 0) return;

    double rmin = 0.0;
    double rmax = 0.0;
    getResidualRange(hOld, hNew, rmin, rmax);

    vector<double> xs;
    vector<double> ys;

    for (int i = 1; i <= nb; ++i) {
        double x = hOld->GetBinCenter(i);
        double r = hNew->GetBinContent(i) - hOld->GetBinContent(i);
        double y = mapResidualToPadY(r, rmin, rmax, padYmin, padYmax);

        xs.push_back(x);
        ys.push_back(y);
    }

    TGraph* gr = new TGraph(nb, &xs[0], &ys[0]);
    gr->SetLineColor(kMagenta + 2);
    gr->SetLineWidth(2);
    gr->Draw("L same");

    // Draw a residual zero line.
    double yzero = mapResidualToPadY(0.0, rmin, rmax, padYmin, padYmax);
    double xmin = hOld->GetXaxis()->GetXmin();
    double xmax = hOld->GetXaxis()->GetXmax();

    TLine* zeroLine = new TLine(xmin, yzero, xmax, yzero);
    zeroLine->SetLineColor(kMagenta + 2);
    zeroLine->SetLineStyle(2);
    zeroLine->SetLineWidth(1);
    zeroLine->Draw("same");

    // Right-side residual axis.
    TGaxis* axis = new TGaxis(
        xmax,
        padYmin,
        xmax,
        padYmax,
        rmin,
        rmax,
        505,
        "+L"
    );

    axis->SetLineColor(kMagenta + 2);
    axis->SetLabelColor(kMagenta + 2);
    axis->SetTitleColor(kMagenta + 2);
    axis->SetTextColor(kMagenta + 2);

    axis->SetTitle("NEW - OLD bin counts");
    axis->SetTitleSize(0.038);
    axis->SetTitleOffset(1.05);
    axis->SetLabelSize(0.032);

    axis->Draw();
}

static void drawOverlayWithResidual(TH1* hOld, TH1* hNew, const char* variableName) {
    if (!hOld && !hNew) return;

    char title[2048];
    sprintf(title, "%s;value;counts", variableName);

    double yMax = 1.25 * histMax(hOld, hNew);
    double yMin = 0.0;

    if (hOld) {
        hOld->SetLineColor(kBlue + 1);
        hOld->SetLineWidth(2);
        hOld->SetStats(0);
        hOld->SetTitle(title);
        hOld->SetMinimum(yMin);
        hOld->SetMaximum(yMax);
        configureAxisText(hOld);
        hOld->Draw("hist");
    }

    if (hNew) {
        hNew->SetLineColor(kRed + 1);
        hNew->SetLineWidth(2);
        hNew->SetStats(0);
        hNew->SetTitle(title);
        hNew->SetMinimum(yMin);
        hNew->SetMaximum(yMax);
        configureAxisText(hNew);

        if (hOld) {
            hNew->Draw("hist same");
        } else {
            hNew->Draw("hist");
        }
    }

    // Overlay residual on same pad using right y-axis.
    if (hOld && hNew) {
        drawResidualOnRightAxis(hOld, hNew, yMin, yMax);
    }

    TLegend* leg = new TLegend(0.68, 0.72, 0.90, 0.90);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);

    if (hOld) leg->AddEntry(hOld, "OLD", "l");
    if (hNew) leg->AddEntry(hNew, "NEW", "l");

    // Dummy graph only for legend entry.
    TGraph* dummy = new TGraph();
    dummy->SetLineColor(kMagenta + 2);
    dummy->SetLineWidth(2);
    leg->AddEntry(dummy, "NEW - OLD bin counts", "l");

    leg->Draw();
}

static void drawDiffSemiLog(TH1* hDiff, const char* variableName) {
    if (!hDiff) return;

    char title[2048];
    sprintf(title, "%s: event/value differences;NEW - OLD;counts", variableName);

    hDiff->SetLineColor(kBlack);
    hDiff->SetLineWidth(2);
    hDiff->SetStats(0);
    hDiff->SetTitle(title);

    configureAxisText(hDiff);

    hDiff->GetXaxis()->SetNdivisions(505);

    double max = hDiff->GetMaximum();
    if (max <= 0.0) max = 1.0;

    hDiff->SetMinimum(0.5);
    hDiff->SetMaximum(max * 5.0);

    hDiff->Draw("hist");
}

static bool isInteresting(HistGroup& g) {
    // Difference histogram is interesting if anything lies outside the zero bin.
    if (g.hDiff) {
        int zeroBin = g.hDiff->FindBin(0.0);
        double total = g.hDiff->GetEntries();
        double zeroLike = g.hDiff->GetBinContent(zeroBin);

        if (total > zeroLike) return true;
    }

    // Ndata comparison is interesting if the old/new length distributions differ.
    if (g.hOldN && g.hNewN) {
        int nb = g.hOldN->GetNbinsX();
        if (g.hNewN->GetNbinsX() > nb) nb = g.hNewN->GetNbinsX();

        for (int i = 1; i <= nb; ++i) {
            double a = 0.0;
            double b = 0.0;

            if (i <= g.hOldN->GetNbinsX()) a = g.hOldN->GetBinContent(i);
            if (i <= g.hNewN->GetNbinsX()) b = g.hNewN->GetBinContent(i);

            if (a != b) return true;
        }
    }

    return false;
}

static void drawHeader(const char* inputFile, const char* leafLabel, int pageIndex) {
    TLatex latex;
    latex.SetNDC();
    latex.SetTextAlign(13);

    latex.SetTextSize(0.030);

    char line[2048];
    sprintf(line, "Variable: %s", leafLabel);
    latex.DrawLatex(0.03, 0.985, line);

    latex.SetTextSize(0.020);
    sprintf(line, "Input: %s    Page %d", inputFile, pageIndex);
    latex.DrawLatex(0.03, 0.955, line);
}

static void drawGroupPage(TCanvas* c, HistGroup& g, const char* inputFile, int pageIndex) {
    c->Clear();

    TPad* header = new TPad("header", "header", 0.0, 0.92, 1.0, 1.0);
    header->SetFillColor(0);
    header->SetBorderMode(0);
    header->Draw();

    header->cd();
    drawHeader(inputFile, g.label.c_str(), pageIndex);

    c->cd();

    // Landscape top/bottom layout.
    TPad* p1 = new TPad("p1", "old_new_residual", 0.06, 0.50, 0.94, 0.90);
    TPad* p2 = new TPad("p2", "diff",             0.06, 0.08, 0.94, 0.45);

    p1->SetGrid();
    p2->SetGrid();

    // Leave room on the right of top pad for residual axis.
    p1->SetLeftMargin(0.08);
    p1->SetRightMargin(0.10);
    p1->SetBottomMargin(0.14);
    p1->SetTopMargin(0.12);

    p2->SetLeftMargin(0.08);
    p2->SetRightMargin(0.10);
    p2->SetBottomMargin(0.16);
    p2->SetTopMargin(0.12);

    p2->SetLogy();

    p1->Draw();
    p2->Draw();

    p1->cd();
    drawOverlayWithResidual(g.hOld, g.hNew, g.label.c_str());

    p2->cd();
    drawDiffSemiLog(g.hDiff, g.label.c_str());

    c->cd();
}

void plot_tree_hist_comparison(
    const char* histFileName,
    const char* pdfFileName,
    int onlyInteresting = 1
) {
    printf("============================================================\n");
    printf("Plot histogram comparison file\n");
    printf("INPUT: %s\n", histFileName);
    printf("PDF:   %s\n", pdfFileName);
    printf("onlyInteresting = %d\n", onlyInteresting);
    printf("============================================================\n");

    gROOT->SetBatch(kTRUE);

    gStyle->SetOptStat(0);
    gStyle->SetTitleFontSize(0.045);
    gStyle->SetPadGridX(kTRUE);
    gStyle->SetPadGridY(kTRUE);

    TFile* f = TFile::Open(histFileName);
    if (!f || f->IsZombie()) {
        printf("PLOT_RESULT: ERROR_OPEN_INPUT\n");
        return;
    }

    vector<string> suffixes;

    TIter next(f->GetListOfKeys());
    TKey* key = 0;

    while ((key = (TKey*)next())) {
        string name = key->GetName();

        if (startsWith(name, "hOld_")) {
            string suffix = stripPrefixNumber(name, "hOld_");
            suffixes.push_back(suffix);
        }
    }

    if (suffixes.size() == 0) {
        printf("No hOld_* histograms found.\n");
        printf("PLOT_RESULT: ERROR_NO_HISTS\n");
        return;
    }

    vector<HistGroup> groups;

    for (size_t i = 0; i < suffixes.size(); ++i) {
        HistGroup g;
        g.suffix = suffixes[i];

        g.hOld     = getHist(f, string("hOld_")     + g.suffix);
        g.hNew     = getHist(f, string("hNew_")     + g.suffix);
        g.hDiff    = getHist(f, string("hDiff_")    + g.suffix);
        g.hRelDiff = getHist(f, string("hRelDiff_") + g.suffix);
        g.hOldN    = getHist(f, string("hOldN_")    + g.suffix);
        g.hNewN    = getHist(f, string("hNewN_")    + g.suffix);

        if (g.hOld) {
            g.label = labelFromTitle(g.hOld);
        } else {
            g.label = g.suffix;
        }

        if (onlyInteresting && !isInteresting(g)) {
            continue;
        }

        groups.push_back(g);
    }

    printf("Histogram groups found: %d\n", (int)suffixes.size());
    printf("Histogram groups plotted: %d\n", (int)groups.size());

    if (groups.size() == 0) {
        printf("No groups selected for plotting.\n");
        printf("PLOT_RESULT: EMPTY_SELECTION\n");
        return;
    }

    TCanvas* c = new TCanvas("c", "comparison plots", 1600, 900);

    string pdfOpen = string(pdfFileName) + "(";
    string pdfClose = string(pdfFileName) + ")";

    if (groups.size() == 1) {
        drawGroupPage(c, groups[0], histFileName, 1);
        c->Print(pdfFileName, "pdf");
    } else {
        for (size_t i = 0; i < groups.size(); ++i) {
            drawGroupPage(c, groups[i], histFileName, (int)i + 1);

            if (i == 0) {
                c->Print(pdfOpen.c_str(), "pdf");
            } else if (i == groups.size() - 1) {
                c->Print(pdfClose.c_str(), "pdf");
            } else {
                c->Print(pdfFileName, "pdf");
            }
        }
    }

    printf("Wrote PDF: %s\n", pdfFileName);
    printf("PLOT_RESULT: OK\n");

    f->Close();
}
