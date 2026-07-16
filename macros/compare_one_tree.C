i// compare_one_tree.C
//
// Compare two EEMC tree ROOT files at a practical validation level:
//   - Can both files open?
//   - Do both contain TTree "tree"?
//   - Do entry counts match?
//   - Do branch lists match?
//   - Print selected branch/leaf values for first few entries.
//
// Usage:
//   root4star -b -q 'macros/compare_one_tree.C("old.root","new.root")'

#include <TFile.h>
#include <TTree.h>
#include <TBranch.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TSystem.h>
#include <TKey.h>

#include <iostream>
#include <iomanip>
#include <set>
#include <string>
#include <vector>

using std::cout;
using std::cerr;
using std::endl;
using std::set;
using std::string;
using std::vector;

static TTree* getTree(TFile* f) {
    if (!f || f->IsZombie()) return 0;

    TTree* t = 0;
    f->GetObject("tree", t);
    if (t) return t;

    // Fallback: find first TTree in file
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

static set<string> branchSet(TTree* t) {
    set<string> out;
    if (!t) return out;

    TObjArray* branches = t->GetListOfBranches();
    if (!branches) return out;

    for (Int_t i = 0; i < branches->GetEntries(); ++i) {
        TObject* obj = branches->At(i);
        if (obj) out.insert(obj->GetName());
    }

    return out;
}

static void printBranchDiff(TTree* oldTree, TTree* newTree) {
    set<string> oldBranches = branchSet(oldTree);
    set<string> newBranches = branchSet(newTree);

    cout << "Old branch count: " << oldBranches.size() << endl;
    cout << "New branch count: " << newBranches.size() << endl;

    bool anyDiff = false;

    for (set<string>::const_iterator it = oldBranches.begin(); it != oldBranches.end(); ++it) {
        if (newBranches.count(*it) == 0) {
            if (!anyDiff) cout << "Branch differences:" << endl;
            anyDiff = true;
            cout << "  Only in OLD: " << *it << endl;
        }
    }

    for (set<string>::const_iterator it = newBranches.begin(); it != newBranches.end(); ++it) {
        if (oldBranches.count(*it) == 0) {
            if (!anyDiff) cout << "Branch differences:" << endl;
            anyDiff = true;
            cout << "  Only in NEW: " << *it << endl;
        }
    }

    if (!anyDiff) {
        cout << "Branch list: MATCH" << endl;
    }
}

static void scanIfLeafExists(TTree* t, const char* label, const char* expr, const char* cut = "", Long64_t n = 5) {
    if (!t) return;

    // ROOT will complain if missing; reduce damage by checking branch-ish prefix.
    // This is intentionally loose because expressions can be nested leaves.
    cout << endl;
    cout << label << ": Scan(" << expr << ")" << endl;
    t->SetScanField(0);
    t->Scan(expr, cut, "", n);
}

static void selectedScans(TTree* oldTree, TTree* newTree) {
    cout << endl;
    cout << "Selected value scans, first few entries" << endl;
    cout << "---------------------------------------" << endl;

    // These expressions are deliberately attempted one by one.
    // Missing leaves produce ROOT messages, but the macro continues.

    const char* exprs[] = {
        "evtHddr.mEventNumber",
        "evtHddr.mRunNumber",
        "mBunchCrossing48bit",
        "eemcEnergy.nTowers",
        "pi0.M",
        "pi0.Pt()",
        "pi0.Eta()",
        0
    };

    for (int i = 0; exprs[i] != 0; ++i) {
        cout << endl;
        cout << "OLD file expression: " << exprs[i] << endl;
        oldTree->SetScanField(0);
        oldTree->Scan(exprs[i], "", "", 5);

        cout << "NEW file expression: " << exprs[i] << endl;
        newTree->SetScanField(0);
        newTree->Scan(exprs[i], "", "", 5);
    }
}

void compare_one_tree(const char* oldFileName, const char* newFileName) {
    cout << "============================================================" << endl;
    cout << "Comparing ROOT trees" << endl;
    cout << "OLD: " << oldFileName << endl;
    cout << "NEW: " << newFileName << endl;
    cout << "============================================================" << endl;


    // Better size check using FileStat_t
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
        cerr << "ERROR: Could not open OLD file as a valid ROOT file." << endl;
        return;
    }

    if (!newFile || newFile->IsZombie()) {
        cerr << "ERROR: Could not open NEW file as a valid ROOT file." << endl;
        return;
    }

    TTree* oldTree = getTree(oldFile);
    TTree* newTree = getTree(newFile);

    if (!oldTree) {
        cerr << "ERROR: Could not find TTree in OLD file." << endl;
        oldFile->ls();
        return;
    }

    if (!newTree) {
        cerr << "ERROR: Could not find TTree in NEW file." << endl;
        newFile->ls();
        return;
    }

    cout << endl;
    cout << "Tree names:" << endl;
    cout << "OLD tree: " << oldTree->GetName() << endl;
    cout << "NEW tree: " << newTree->GetName() << endl;

    Long64_t oldEntries = oldTree->GetEntries();
    Long64_t newEntries = newTree->GetEntries();

    cout << endl;
    cout << "Entries:" << endl;
    cout << "OLD entries: " << oldEntries << endl;
    cout << "NEW entries: " << newEntries << endl;

    if (oldEntries == newEntries) {
        cout << "Entry count: MATCH" << endl;
    } else {
        cout << "Entry count: DIFFER" << endl;
    }

    cout << endl;
    printBranchDiff(oldTree, newTree);

    cout << endl;
    cout << "OLD tree Print():" << endl;
    oldTree->Print();

    cout << endl;
    cout << "NEW tree Print():" << endl;
    newTree->Print();

    selectedScans(oldTree, newTree);

    oldFile->Close();
    newFile->Close();

    cout << endl;
    cout << "Done comparing:" << endl;
    cout << oldFileName << endl;
    cout << newFileName << endl;
}
