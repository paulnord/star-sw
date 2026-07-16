// compare_tree_event_by_event.C
//
// Event-by-event comparison of two ROOT TTrees.
// Designed for ROOT 5 / root4star / CINT friendliness.
//
// Compares:
//   - both files open
//   - both have a TTree named "tree" or first available TTree
//   - entry counts
//   - branch lists
//   - numeric leaves, entry by entry
//   - fixed and variable-size numeric leaves, using TLeaf::GetNdata()
//
// Skips:
//   - non-numeric leaves such as TString/object-only blobs
//
// Usage:
//   root4star -b -q 'macros/compare_tree_event_by_event.C("old.root","new.root")'
//
// Optional:
//   root4star -b -q 'macros/compare_tree_event_by_event.C("old.root","new.root",1e-9,1e-6,100,-1)'
//     absTol     = 1e-9 default
//     relTol     = 1e-6 default
//     maxDiffs   = 100 default
//     maxEntries = -1 means all entries

#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <TKey.h>
#include <TObjArray.h>
#include <TSystem.h>
#include <TObject.h>

#include <iostream>
#include <iomanip>
#include <vector>
#include <string>
#include <cmath>
#include <cstdio>
#include <cstring>

using std::cout;
using std::cerr;
using std::endl;
using std::vector;
using std::string;


static TTree* getTreeFromFile(TFile* f) {
    if (!f || f->IsZombie()) return 0;

    TTree* t = 0;
    f->GetObject("tree", t);
    if (t) return t;

    // Fallback: find the first TTree in the file.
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

    // ROOT sometimes reports lowercase primitive names.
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

static TLeaf* findMatchingLeaf(TTree* tree, TLeaf* oldLeaf) {
    if (!tree || !oldLeaf) return 0;

    const char* oldBranchName = "";
    if (oldLeaf->GetBranch()) oldBranchName = oldLeaf->GetBranch()->GetName();

    const char* oldLeafName = oldLeaf->GetName();

    // First try exact branch lookup, then leaf inside that branch.
    TBranch* b = tree->GetBranch(oldBranchName);
    if (b) {
        TLeaf* l = b->GetLeaf(oldLeafName);
        if (l) return l;
    }

    // Fallback: scan all leaves looking for the same branch name and leaf name.
    TObjArray* leaves = tree->GetListOfLeaves();
    if (!leaves) return 0;

    for (Int_t i = 0; i < leaves->GetEntries(); ++i) {
        TLeaf* l = (TLeaf*)leaves->At(i);
        if (!l) continue;

        const char* branchName = "";
        if (l->GetBranch()) branchName = l->GetBranch()->GetName();

        if (strcmp(branchName, oldBranchName) == 0 &&
            strcmp(l->GetName(), oldLeafName) == 0) {
            return l;
        }
    }

    return 0;
}

static bool closeEnough(double a, double b, double absTol, double relTol) {
    double diff = fabs(a - b);
    if (diff <= absTol) return true;

    double scale = fabs(a);
    if (fabs(b) > scale) scale = fabs(b);
    if (scale < 1.0) scale = 1.0;

    return diff <= relTol * scale;
}

// ROOT 5 / CINT-friendly branch-list helpers.
// Avoid std::set iterators here; CINT was choking on them.
static vector<string> branchVector(TTree* t) {
    vector<string> out;
    if (!t) return out;

    TObjArray* branches = t->GetListOfBranches();
    if (!branches) return out;

    for (Int_t i = 0; i < branches->GetEntries(); ++i) {
        TObject* obj = branches->At(i);
        if (obj) out.push_back(string(obj->GetName()));
    }

    return out;
}

static bool vectorContains(const vector<string>& v, const string& s) {
    for (size_t i = 0; i < v.size(); ++i) {
        if (v[i] == s) return true;
    }
    return false;
}

static void printBranchSummary(TTree* oldTree, TTree* newTree) {
    vector<string> oldBranches = branchVector(oldTree);
    vector<string> newBranches = branchVector(newTree);

    printf("OLD branch count: %d\n", (int)oldBranches.size());
    printf("NEW branch count: %d\n", (int)newBranches.size());

    bool anyDiff = false;

    for (size_t i = 0; i < oldBranches.size(); ++i) {
        if (!vectorContains(newBranches, oldBranches[i])) {
            if (!anyDiff) printf("Branch differences:\n");
            anyDiff = true;
            printf("  Only in OLD: %s\n", oldBranches[i].c_str());
        }
    }

    for (size_t i = 0; i < newBranches.size(); ++i) {
        if (!vectorContains(oldBranches, newBranches[i])) {
            if (!anyDiff) printf("Branch differences:\n");
            anyDiff = true;
            printf("  Only in NEW: %s\n", newBranches[i].c_str());
        }
    }

    if (!anyDiff) {
        printf("Branch list: MATCH\n");
    } else {
        printf("Branch list: DIFFER\n");
    }
}

void compare_tree_event_by_event(
    const char* oldFileName,
    const char* newFileName,
    double absTol = 1e-9,
    double relTol = 1e-6,
    int maxDiffs = 100,
    Long64_t maxEntries = -1
) {
    gSystem->AddDynamicPath(".sl73_x8664_gcc485/lib");

    //printf("Load St_base: %d\n", gSystem->Load("St_base.so"));
    //printf("Load StChain: %d\n", gSystem->Load("StChain.so"));

    //printf("Load StEvent: %d\n", gSystem->Load("StEvent.so"));
    //printf("Load StMuDSTMaker: %d\n", gSystem->Load("StMuDSTMaker.so"));

    printf("Load containers: %d\n",
           gSystem->Load("StEEmcPoolEEmcTreeContainers.so"));

    //printf("Load A2E maker: %d\n",
           //gSystem->Load("StEEmcA2EMaker.so"));

    //printf("Load trigger utilities: %d\n",
           //gSystem->Load("StTriggerUtilities.so"));

    //printf("Load tree maker: %d\n",
           //gSystem->Load("StEEmcTreeMaker.so"));

    printf("Dictionary StEvtHddr:    %s\n", gROOT->GetClass("StEvtHddr")    ? "FOUND" : "MISSING");
    printf("Dictionary StSpinInfo_t: %s\n", gROOT->GetClass("StSpinInfo_t") ? "FOUND" : "MISSING");
    printf("Dictionary TrigSet:      %s\n", gROOT->GetClass("TrigSet")      ? "FOUND" : "MISSING");
    printf("Dictionary EEmcEnergy_t: %s\n", gROOT->GetClass("EEmcEnergy_t") ? "FOUND" : "MISSING");
    printf("============================================================\n");
    printf("Event-by-event ROOT tree comparison\n");
    printf("OLD: %s\n", oldFileName);
    printf("NEW: %s\n", newFileName);
    printf("absTol = %.3g   relTol = %.3g   maxDiffs = %d   maxEntries = %.0f\n",
           absTol, relTol, maxDiffs, (double)maxEntries);
    printf("============================================================\n");

    FileStat_t oldStat;
    FileStat_t newStat;
    bool oldStatOK = (gSystem->GetPathInfo(oldFileName, oldStat) == 0);
    bool newStatOK = (gSystem->GetPathInfo(newFileName, newStat) == 0);

    if (oldStatOK) printf("OLD size: %.0f bytes\n", (double)oldStat.fSize);
    else           printf("OLD size: unavailable\n");

    if (newStatOK) printf("NEW size: %.0f bytes\n", (double)newStat.fSize);
    else           printf("NEW size: unavailable\n");

    if (oldStatOK && newStatOK) {
        double sizeDiff = (double)newStat.fSize - (double)oldStat.fSize;
        printf("Size difference NEW-OLD: %.0f bytes\n", sizeDiff);
    }

    TFile* oldFile = TFile::Open(oldFileName);
    TFile* newFile = TFile::Open(newFileName);

    if (!oldFile || oldFile->IsZombie()) {
        printf("EVENT_COMPARE_RESULT: ERROR_OPEN_OLD\n");
        cerr << "ERROR: Could not open OLD file as a valid ROOT file." << endl;
        return;
    }

    if (!newFile || newFile->IsZombie()) {
        printf("EVENT_COMPARE_RESULT: ERROR_OPEN_NEW\n");
        cerr << "ERROR: Could not open NEW file as a valid ROOT file." << endl;
        return;
    }

    TTree* oldTree = getTreeFromFile(oldFile);
    TTree* newTree = getTreeFromFile(newFile);

    if (!oldTree) {
        printf("EVENT_COMPARE_RESULT: ERROR_NO_TREE_OLD\n");
        cerr << "ERROR: Could not find TTree in OLD file." << endl;
        oldFile->ls();
        return;
    }

    if (!newTree) {
        printf("EVENT_COMPARE_RESULT: ERROR_NO_TREE_NEW\n");
        cerr << "ERROR: Could not find TTree in NEW file." << endl;
        newFile->ls();
        return;
    }

    printf("\nTree names:\n");
    printf("OLD tree: %s\n", oldTree->GetName());
    printf("NEW tree: %s\n", newTree->GetName());

    Long64_t oldEntries = oldTree->GetEntries();
    Long64_t newEntries = newTree->GetEntries();

    printf("\nEntries:\n");
    printf("OLD entries: %.0f\n", (double)oldEntries);
    printf("NEW entries: %.0f\n", (double)newEntries);

    if (oldEntries == newEntries) {
        printf("Entry count: MATCH\n");
    } else {
        printf("Entry count: DIFFER\n");
    }

    printBranchSummary(oldTree, newTree);

    Long64_t nEntries = oldEntries;
    if (newEntries < nEntries) nEntries = newEntries;
    if (maxEntries >= 0 && maxEntries < nEntries) nEntries = maxEntries;

    printf("\nEntries to compare event-by-event: %.0f\n", (double)nEntries);

    // Build list of old numeric leaves and their matching new leaves.
    vector<TLeaf*> oldLeaves;
    vector<TLeaf*> newLeaves;
    vector<string> keys;

    TObjArray* leaves = oldTree->GetListOfLeaves();
    if (!leaves) {
        printf("EVENT_COMPARE_RESULT: ERROR_NO_LEAVES_OLD\n");
        return;
    }

    int skippedNonNumeric = 0;
    int missingInNew = 0;
    int typeMismatch = 0;

    for (Int_t i = 0; i < leaves->GetEntries(); ++i) {
        TLeaf* oldLeaf = (TLeaf*)leaves->At(i);
        if (!oldLeaf) continue;

        if (!isNumericLeaf(oldLeaf)) {
            skippedNonNumeric++;
            continue;
        }

        TLeaf* newLeaf = findMatchingLeaf(newTree, oldLeaf);

        if (!newLeaf) {
            missingInNew++;
            printf("MISSING LEAF IN NEW: %s\n", leafKey(oldLeaf).c_str());
            continue;
        }

        if (!isNumericLeaf(newLeaf)) {
            typeMismatch++;
            printf("TYPE MISMATCH / NEW NONNUMERIC: %s oldType=%s newType=%s\n",
                   leafKey(oldLeaf).c_str(),
                   oldLeaf->GetTypeName(),
                   newLeaf->GetTypeName());
            continue;
        }

        string oldType = oldLeaf->GetTypeName();
        string newType = newLeaf->GetTypeName();

        if (oldType != newType) {
            typeMismatch++;
            printf("TYPE MISMATCH: %s oldType=%s newType=%s\n",
                   leafKey(oldLeaf).c_str(),
                   oldType.c_str(),
                   newType.c_str());
            // Still compare numerically below, since ROOT may report equivalent aliases.
        }

        oldLeaves.push_back(oldLeaf);
        newLeaves.push_back(newLeaf);
        keys.push_back(leafKey(oldLeaf));
    }

    printf("\nLeaf comparison setup:\n");
    printf("Numeric leaves compared: %d\n", (int)oldLeaves.size());
    printf("Skipped nonnumeric leaves: %d\n", skippedNonNumeric);
    printf("Missing numeric leaves in NEW: %d\n", missingInNew);
    printf("Type mismatches: %d\n", typeMismatch);

    Long64_t totalValuesCompared = 0;
    Long64_t totalLeafLengthMismatches = 0;
    Long64_t totalValueDiffs = 0;
    int printedDiffs = 0;

    printf("\nStarting event-by-event numeric comparison...\n");

    for (Long64_t entry = 0; entry < nEntries; ++entry) {
        oldTree->GetEntry(entry);
        newTree->GetEntry(entry);

        for (size_t il = 0; il < oldLeaves.size(); ++il) {
            TLeaf* oldLeaf = oldLeaves[il];
            TLeaf* newLeaf = newLeaves[il];

            Int_t oldN = oldLeaf->GetNdata();
            Int_t newN = newLeaf->GetNdata();

            if (oldN != newN) {
                totalLeafLengthMismatches++;
                totalValueDiffs++;

                if (printedDiffs < maxDiffs) {
                    printf("DIFF leaf length entry=%.0f leaf=%s oldN=%d newN=%d\n",
                           (double)entry,
                           keys[il].c_str(),
                           oldN,
                           newN);
                    printedDiffs++;
                }

                continue;
            }

            for (Int_t j = 0; j < oldN; ++j) {
                double oldVal = oldLeaf->GetValue(j);
                double newVal = newLeaf->GetValue(j);

                totalValuesCompared++;

                if (!closeEnough(oldVal, newVal, absTol, relTol)) {
                    totalValueDiffs++;

                    if (printedDiffs < maxDiffs) {
                        printf("DIFF value entry=%.0f leaf=%s index=%d old=%.17g new=%.17g diff=%.17g\n",
                               (double)entry,
                               keys[il].c_str(),
                               j,
                               oldVal,
                               newVal,
                               newVal - oldVal);
                        printedDiffs++;
                    }
                }
            }
        }
    }

    printf("\nEvent-by-event comparison summary:\n");
    printf("Entries compared: %.0f\n", (double)nEntries);
    printf("Numeric leaves compared: %d\n", (int)oldLeaves.size());
    printf("Total numeric values compared: %.0f\n", (double)totalValuesCompared);
    printf("Leaf length mismatches: %.0f\n", (double)totalLeafLengthMismatches);
    printf("Value differences beyond tolerance: %.0f\n", (double)totalValueDiffs);
    printf("Printed differences: %d\n", printedDiffs);

    if (oldEntries != newEntries) {
        printf("EVENT_COMPARE_RESULT: DIFFER_ENTRY_COUNT\n");
    } else if (missingInNew != 0 || typeMismatch != 0) {
        printf("EVENT_COMPARE_RESULT: DIFFER_LEAF_SETUP\n");
    } else if (totalValueDiffs != 0) {
        printf("EVENT_COMPARE_RESULT: DIFFER_VALUES\n");
    } else {
        printf("EVENT_COMPARE_RESULT: MATCH\n");
    }

    oldFile->Close();
    newFile->Close();

    printf("Done.\n");
}
