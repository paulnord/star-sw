// hist_tree_values.C
//
// Make old/new/value-difference histograms for all selected numeric leaves.
// ROOT 5 / ACLiC friendly.
//
// Usage:
//   root4star -b -q 'macros/hist_tree_values.C++("old.root","new.root","out.root")'
//
// Optional:
//   root4star -b -q 'macros/hist_tree_values.C++("old.root","new.root","out.root",200,-1)'
//
// Arguments:
//   oldFileName
//   newFileName
//   outFileName
//   nBins       default 200
//   maxEntries  default -1 means all entries

#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TKey.h>
#include <TObjArray.h>
#include <TSystem.h>
#include <TObject.h>
#include <TH1D.h>

#include <iostream>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <cfloat>

using std::cout;
using std::cerr;
using std::endl;
using std::vector;
using std::string;

struct LeafHistInfo {
    string key;
    string typeName;

    TLeaf* oldLeaf;
    TLeaf* newLeaf;

    double oldMin;
    double oldMax;
    double newMin;
    double newMax;
    double diffMin;
    double diffMax;
    double relMin;
    double relMax;

    Long64_t valuesCompared;
    Long64_t lengthMismatches;
    Long64_t valueDiffsNonzero;

    int maxOldN;
    int maxNewN;

    TH1D* hOld;
    TH1D* hNew;
    TH1D* hDiff;
    TH1D* hRelDiff;
    TH1D* hOldN;
    TH1D* hNewN;

    LeafHistInfo() {
        key = "";
        typeName = "";
        oldLeaf = 0;
        newLeaf = 0;

        oldMin = DBL_MAX;
        oldMax = -DBL_MAX;
        newMin = DBL_MAX;
        newMax = -DBL_MAX;
        diffMin = DBL_MAX;
        diffMax = -DBL_MAX;
        relMin = DBL_MAX;
        relMax = -DBL_MAX;

        valuesCompared = 0;
        lengthMismatches = 0;
        valueDiffsNonzero = 0;

        maxOldN = 0;
        maxNewN = 0;

        hOld = 0;
        hNew = 0;
        hDiff = 0;
        hRelDiff = 0;
        hOldN = 0;
        hNewN = 0;
    }
};

static TTree* getTreeFromFile(TFile* f) {
    if (!f || f->IsZombie()) return 0;

    TTree* t = 0;
    f->GetObject("tree", t);
    if (t) return t;

    TIter next(f->GetListOfKeys());
    TKey* key = 0;

    while ((key = (TKey*)next())) {
        TObject* obj = key->ReadObj();
        if (obj && obj->InheritsFrom("TTree")) {
            return (TTree*)obj;
        }
    }

    return 0;
}

static bool isNumericLeaf(TLeaf* leaf) {
    if (!leaf) return false;

    string t = leaf->GetTypeName();

    if (t == "Bool_t")    return true;
    if (t == "Char_t")    return true;
    if (t == "UChar_t")   return true;
    if (t == "Short_t")   return true;
    if (t == "UShort_t")  return true;
    if (t == "Int_t")     return true;
    if (t == "UInt_t")    return true;
    if (t == "Float_t")   return true;
    if (t == "Double_t")  return true;
    if (t == "Long64_t")  return true;
    if (t == "ULong64_t") return true;

    if (t == "bool")           return true;
    if (t == "char")           return true;
    if (t == "unsigned char")  return true;
    if (t == "short")          return true;
    if (t == "unsigned short") return true;
    if (t == "int")            return true;
    if (t == "unsigned int")   return true;
    if (t == "float")          return true;
    if (t == "double")         return true;

    return false;
}

static string leafKey(TLeaf* leaf) {
    if (!leaf) return "NULL";

    string branchName = "NO_BRANCH";
    if (leaf->GetBranch()) branchName = leaf->GetBranch()->GetName();

    string leafName = leaf->GetName();

    return branchName + "::" + leafName;
}

static string safeName(string s) {
    for (size_t i = 0; i < s.size(); ++i) {
        char c = s[i];
        bool ok =
            (c >= 'a' && c <= 'z') ||
            (c >= 'A' && c <= 'Z') ||
            (c >= '0' && c <= '9');

        if (!ok) s[i] = '_';
    }
    return s;
}

static bool looksLikePart1(const char* filename) {
    string s = filename;
    return s.find("Part1") != string::npos;
}

static bool shouldSkipPart1Leaf(TLeaf* leaf, string key) {
    if (!leaf) return true;

    if (key.find("nTrigs") != string::npos) return true;
    if (key.find("mTrigArray") != string::npos) return true;
    if (key.find("hardwareTriggers") != string::npos) return true;
    if (key.find("softwareTriggers") != string::npos) return true;

    if (leaf->GetLeafCount() != 0) return true;
    if (leaf->GetLen() != 1) return true;

    return false;
}

static TLeaf* findMatchingLeafByIndexAndName(TTree* newTree, TLeaf* oldLeaf, Int_t oldLeafIndex) {
    if (!newTree || !oldLeaf) return 0;

    TObjArray* newLeaves = newTree->GetListOfLeaves();
    if (!newLeaves) return 0;

    if (oldLeafIndex >= 0 && oldLeafIndex < newLeaves->GetEntries()) {
        TLeaf* candidate = (TLeaf*)newLeaves->At(oldLeafIndex);
        if (candidate) {
            if (strcmp(candidate->GetName(), oldLeaf->GetName()) == 0 &&
                strcmp(candidate->GetTypeName(), oldLeaf->GetTypeName()) == 0) {
                return candidate;
            }
        }
    }

    const char* oldBranchName = "";
    if (oldLeaf->GetBranch()) oldBranchName = oldLeaf->GetBranch()->GetName();

    const char* oldLeafName = oldLeaf->GetName();

    TBranch* b = newTree->GetBranch(oldBranchName);
    if (b) {
        TLeaf* l = b->GetLeaf(oldLeafName);
        if (l) return l;
    }

    string oldKey = leafKey(oldLeaf);

    for (Int_t i = 0; i < newLeaves->GetEntries(); ++i) {
        TLeaf* l = (TLeaf*)newLeaves->At(i);
        if (!l) continue;
        if (leafKey(l) == oldKey) return l;
    }

    return 0;
}

static void updateRange(double x, double& xmin, double& xmax) {
    if (x < xmin) xmin = x;
    if (x > xmax) xmax = x;
}

static void fixRange(double& xmin, double& xmax) {
    if (xmin == DBL_MAX || xmax == -DBL_MAX) {
        xmin = -0.5;
        xmax = 0.5;
        return;
    }

    if (xmin == xmax) {
        double pad = fabs(xmin) * 0.01;
        if (pad == 0.0) pad = 1.0;
        xmin -= pad;
        xmax += pad;
        return;
    }

    double pad = 0.05 * (xmax - xmin);
    xmin -= pad;
    xmax += pad;
}

static double relDiffValue(double oldVal, double newVal) {
    double scale = fabs(oldVal);
    if (fabs(newVal) > scale) scale = fabs(newVal);
    if (scale < 1.0) scale = 1.0;
    return (newVal - oldVal) / scale;
}

void hist_tree_values(
    const char* oldFileName,
    const char* newFileName,
    const char* outFileName,
    int nBins = 200,
    Long64_t maxEntries = -1
) {
    printf("============================================================\n");
    printf("Histogram old/new tree values\n");
    printf("OLD: %s\n", oldFileName);
    printf("NEW: %s\n", newFileName);
    printf("OUT: %s\n", outFileName);
    printf("nBins = %d   maxEntries = %.0f\n", nBins, (double)maxEntries);
    printf("============================================================\n");

    bool isPart1 = looksLikePart1(oldFileName) || looksLikePart1(newFileName);
    printf("File type guess: Part1=%d\n", isPart1 ? 1 : 0);

    gSystem->AddDynamicPath(".sl73_x8664_gcc485/lib");
    int loadContainers = gSystem->Load("StEEmcPoolEEmcTreeContainers.so");
    printf("Load StEEmcPoolEEmcTreeContainers.so returned %d\n", loadContainers);

    TFile* oldFile = TFile::Open(oldFileName);
    TFile* newFile = TFile::Open(newFileName);

    if (!oldFile || oldFile->IsZombie()) {
        printf("HIST_RESULT: ERROR_OPEN_OLD\n");
        return;
    }

    if (!newFile || newFile->IsZombie()) {
        printf("HIST_RESULT: ERROR_OPEN_NEW\n");
        return;
    }

    TTree* oldTree = getTreeFromFile(oldFile);
    TTree* newTree = getTreeFromFile(newFile);

    if (!oldTree) {
        printf("HIST_RESULT: ERROR_NO_TREE_OLD\n");
        return;
    }

    if (!newTree) {
        printf("HIST_RESULT: ERROR_NO_TREE_NEW\n");
        return;
    }

    Long64_t oldEntries = oldTree->GetEntries();
    Long64_t newEntries = newTree->GetEntries();

    printf("OLD entries: %.0f\n", (double)oldEntries);
    printf("NEW entries: %.0f\n", (double)newEntries);

    Long64_t nEntries = oldEntries;
    if (newEntries < nEntries) nEntries = newEntries;
    if (maxEntries >= 0 && maxEntries < nEntries) nEntries = maxEntries;

    printf("Entries used for histograms: %.0f\n", (double)nEntries);

    vector<LeafHistInfo> infos;

    TObjArray* leaves = oldTree->GetListOfLeaves();
    if (!leaves) {
        printf("HIST_RESULT: ERROR_NO_LEAVES_OLD\n");
        return;
    }

    int skippedNonNumeric = 0;
    int skippedPart1Unsafe = 0;
    int missingInNew = 0;

    for (Int_t i = 0; i < leaves->GetEntries(); ++i) {
        TLeaf* oldLeaf = (TLeaf*)leaves->At(i);
        if (!oldLeaf) continue;

        string key = leafKey(oldLeaf);

        if (!isNumericLeaf(oldLeaf)) {
            skippedNonNumeric++;
            continue;
        }

        if (isPart1 && shouldSkipPart1Leaf(oldLeaf, key)) {
            skippedPart1Unsafe++;
            continue;
        }

        TLeaf* newLeaf = findMatchingLeafByIndexAndName(newTree, oldLeaf, i);

        if (!newLeaf || !isNumericLeaf(newLeaf)) {
            missingInNew++;
            printf("Skipping missing/non-numeric NEW leaf: %s\n", key.c_str());
            continue;
        }

        LeafHistInfo info;
        info.key = key;
        info.typeName = oldLeaf->GetTypeName();
        info.oldLeaf = oldLeaf;
        info.newLeaf = newLeaf;
        infos.push_back(info);
    }

    printf("Numeric leaves selected: %d\n", (int)infos.size());
    printf("Skipped nonnumeric leaves: %d\n", skippedNonNumeric);
    printf("Skipped Part1 unsafe leaves: %d\n", skippedPart1Unsafe);
    printf("Missing/non-numeric leaves in NEW: %d\n", missingInNew);

    // First pass: determine ranges.
    printf("First pass: finding histogram ranges...\n");

    for (Long64_t entry = 0; entry < nEntries; ++entry) {
        oldTree->GetEntry(entry);
        newTree->GetEntry(entry);

        for (size_t il = 0; il < infos.size(); ++il) {
            TLeaf* oldLeaf = infos[il].oldLeaf;
            TLeaf* newLeaf = infos[il].newLeaf;

            Int_t oldN = oldLeaf->GetNdata();
            Int_t newN = newLeaf->GetNdata();

            if (oldN > infos[il].maxOldN) infos[il].maxOldN = oldN;
            if (newN > infos[il].maxNewN) infos[il].maxNewN = newN;

            if (oldN != newN) infos[il].lengthMismatches++;

            Int_t n = oldN;
            if (newN < n) n = newN;

            for (Int_t j = 0; j < oldN; ++j) {
                double oldVal = oldLeaf->GetValue(j);
                updateRange(oldVal, infos[il].oldMin, infos[il].oldMax);
            }

            for (Int_t j = 0; j < newN; ++j) {
                double newVal = newLeaf->GetValue(j);
                updateRange(newVal, infos[il].newMin, infos[il].newMax);
            }

            for (Int_t j = 0; j < n; ++j) {
                double oldVal = oldLeaf->GetValue(j);
                double newVal = newLeaf->GetValue(j);
                double diff = newVal - oldVal;
                double rel = relDiffValue(oldVal, newVal);

                updateRange(diff, infos[il].diffMin, infos[il].diffMax);
                updateRange(rel, infos[il].relMin, infos[il].relMax);

                infos[il].valuesCompared++;
                if (diff != 0.0) infos[il].valueDiffsNonzero++;
            }
        }
    }

    TFile* outFile = new TFile(outFileName, "RECREATE");
    if (!outFile || outFile->IsZombie()) {
        printf("HIST_RESULT: ERROR_OPEN_OUTPUT\n");
        return;
    }

    // Create histograms.
    for (size_t il = 0; il < infos.size(); ++il) {
        fixRange(infos[il].oldMin, infos[il].oldMax);
        fixRange(infos[il].newMin, infos[il].newMax);
        fixRange(infos[il].diffMin, infos[il].diffMax);
        fixRange(infos[il].relMin, infos[il].relMax);

        string base = safeName(infos[il].key);

        char name[1024];
        char title[2048];

        sprintf(name, "hOld_%03d_%s", (int)il, base.c_str());
        sprintf(title, "OLD values: %s", infos[il].key.c_str());
        infos[il].hOld = new TH1D(name, title, nBins, infos[il].oldMin, infos[il].oldMax);

        sprintf(name, "hNew_%03d_%s", (int)il, base.c_str());
        sprintf(title, "NEW values: %s", infos[il].key.c_str());
        infos[il].hNew = new TH1D(name, title, nBins, infos[il].newMin, infos[il].newMax);

        sprintf(name, "hDiff_%03d_%s", (int)il, base.c_str());
        sprintf(title, "NEW - OLD: %s", infos[il].key.c_str());
        infos[il].hDiff = new TH1D(name, title, nBins, infos[il].diffMin, infos[il].diffMax);

        sprintf(name, "hRelDiff_%03d_%s", (int)il, base.c_str());
        sprintf(title, "Relative difference: %s", infos[il].key.c_str());
        infos[il].hRelDiff = new TH1D(name, title, nBins, infos[il].relMin, infos[il].relMax);

        int maxN = infos[il].maxOldN;
        if (infos[il].maxNewN > maxN) maxN = infos[il].maxNewN;
        if (maxN < 1) maxN = 1;

        sprintf(name, "hOldN_%03d_%s", (int)il, base.c_str());
        sprintf(title, "OLD Ndata per entry: %s", infos[il].key.c_str());
        infos[il].hOldN = new TH1D(name, title, maxN + 1, -0.5, maxN + 0.5);

        sprintf(name, "hNewN_%03d_%s", (int)il, base.c_str());
        sprintf(title, "NEW Ndata per entry: %s", infos[il].key.c_str());
        infos[il].hNewN = new TH1D(name, title, maxN + 1, -0.5, maxN + 0.5);
    }

    // Second pass: fill histograms.
    printf("Second pass: filling histograms...\n");

    for (Long64_t entry = 0; entry < nEntries; ++entry) {
        oldTree->GetEntry(entry);
        newTree->GetEntry(entry);

        for (size_t il = 0; il < infos.size(); ++il) {
            TLeaf* oldLeaf = infos[il].oldLeaf;
            TLeaf* newLeaf = infos[il].newLeaf;

            Int_t oldN = oldLeaf->GetNdata();
            Int_t newN = newLeaf->GetNdata();

            infos[il].hOldN->Fill(oldN);
            infos[il].hNewN->Fill(newN);

            Int_t n = oldN;
            if (newN < n) n = newN;

            for (Int_t j = 0; j < oldN; ++j) {
                infos[il].hOld->Fill(oldLeaf->GetValue(j));
            }

            for (Int_t j = 0; j < newN; ++j) {
                infos[il].hNew->Fill(newLeaf->GetValue(j));
            }

            for (Int_t j = 0; j < n; ++j) {
                double oldVal = oldLeaf->GetValue(j);
                double newVal = newLeaf->GetValue(j);
                double diff = newVal - oldVal;
                double rel = relDiffValue(oldVal, newVal);

                infos[il].hDiff->Fill(diff);
                infos[il].hRelDiff->Fill(rel);
            }
        }
    }

    printf("\nHistogram summary:\n");
    printf("HIST_SUMMARY_BEGIN\n");
    printf("%-45s %12s %12s %12s %12s %12s\n",
           "leaf", "values", "nonzeroDiff", "lenMis", "maxOldN", "maxNewN");

    for (size_t il = 0; il < infos.size(); ++il) {
        printf("%-45s %12.0f %12.0f %12.0f %12d %12d\n",
               infos[il].key.c_str(),
               (double)infos[il].valuesCompared,
               (double)infos[il].valueDiffsNonzero,
               (double)infos[il].lengthMismatches,
               infos[il].maxOldN,
               infos[il].maxNewN);
    }

    printf("HIST_SUMMARY_END\n");

    outFile->Write();
    outFile->Close();

    oldFile->Close();
    newFile->Close();

    printf("Wrote histogram file: %s\n", outFileName);
    printf("HIST_RESULT: OK\n");
}
