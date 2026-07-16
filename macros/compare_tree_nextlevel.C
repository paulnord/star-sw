// compare_tree_nextlevel.C
//
// Next-level validation comparison for EEMC tree files.
// ROOT 5 / CINT friendly.
//
// Philosophy:
//   - Structural comparison for all files.
//   - Part1: conservative scalar-only comparison by default.
//            Skip trigger internals, variable-length leaves, fixed arrays.
//   - Part2/Part3: full numeric leaf comparison, including array elements,
//                  with per-leaf summaries.
//
// Usage:
//   root4star -b -q 'macros/compare_tree_nextlevel.C("old.root","new.root")'
//
// Optional:
//   root4star -b -q 'macros/compare_tree_nextlevel.C("old.root","new.root",1e-9,1e-6,100,-1)'
//
// Parameters:
//   absTol     absolute tolerance
//   relTol     relative tolerance
//   maxDiffs   max detailed DIFF lines to print
//   maxEntries -1 means all entries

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

struct LeafStats {
    string key;
    string typeName;

    Long64_t valuesCompared;
    Long64_t valueDiffs;
    Long64_t lengthMismatches;

    double maxAbsDiff;
    double maxRelDiff;
    double oldAtMaxAbs;
    double newAtMaxAbs;

    Long64_t firstDiffEntry;
    int firstDiffIndex;

    Long64_t firstLengthMismatchEntry;
    int oldNAtFirstLengthMismatch;
    int newNAtFirstLengthMismatch;

    LeafStats() {
        key = "";
        typeName = "";
        valuesCompared = 0;
        valueDiffs = 0;
        lengthMismatches = 0;
        maxAbsDiff = 0.0;
        maxRelDiff = 0.0;
        oldAtMaxAbs = 0.0;
        newAtMaxAbs = 0.0;
        firstDiffEntry = -1;
        firstDiffIndex = -1;
        firstLengthMismatchEntry = -1;
        oldNAtFirstLengthMismatch = -1;
        newNAtFirstLengthMismatch = -1;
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

static bool closeEnough(double a, double b, double absTol, double relTol) {
    double diff = fabs(a - b);
    if (diff <= absTol) return true;

    double scale = fabs(a);
    if (fabs(b) > scale) scale = fabs(b);
    if (scale < 1.0) scale = 1.0;

    return diff <= relTol * scale;
}

static double relDiffValue(double a, double b) {
    double scale = fabs(a);
    if (fabs(b) > scale) scale = fabs(b);
    if (scale < 1.0) scale = 1.0;
    return fabs(a - b) / scale;
}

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

static bool vectorContainsString(const vector<string>& v, const string& s) {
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
        if (!vectorContainsString(newBranches, oldBranches[i])) {
            if (!anyDiff) printf("Branch differences:\n");
            anyDiff = true;
            printf("  Only in OLD: %s\n", oldBranches[i].c_str());
        }
    }

    for (size_t i = 0; i < newBranches.size(); ++i) {
        if (!vectorContainsString(oldBranches, newBranches[i])) {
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

static bool looksLikePart1(const char* filename) {
    string s = filename;
    return s.find("Part1") != string::npos;
}

static bool looksLikePart2(const char* filename) {
    string s = filename;
    return s.find("Part2") != string::npos;
}

static bool looksLikePart3(const char* filename) {
    string s = filename;
    return s.find("Part3") != string::npos;
}

static bool shouldSkipPart1Leaf(TLeaf* leaf, string key) {
    if (!leaf) return true;

    // Trigger containers were confusing ROOT/CINT and duplicated leaf names.
    if (key.find("nTrigs") != string::npos) return true;
    if (key.find("mTrigArray") != string::npos) return true;
    if (key.find("hardwareTriggers") != string::npos) return true;
    if (key.find("softwareTriggers") != string::npos) return true;

    // Variable-length leaves need custom object-aware comparison.
    if (leaf->GetLeafCount() != 0) return true;

    // Fixed arrays can be enabled later. For Part1, first pass is scalar anchors only.
    if (leaf->GetLen() != 1) return true;

    return false;
}

static TLeaf* findMatchingLeafByIndexAndName(TTree* newTree, TLeaf* oldLeaf, Int_t oldLeafIndex) {
    if (!newTree || !oldLeaf) return 0;

    TObjArray* newLeaves = newTree->GetListOfLeaves();
    if (!newLeaves) return 0;

    // First try same index and same visible leaf name/type.
    if (oldLeafIndex >= 0 && oldLeafIndex < newLeaves->GetEntries()) {
        TLeaf* candidate = (TLeaf*)newLeaves->At(oldLeafIndex);
        if (candidate) {
            if (strcmp(candidate->GetName(), oldLeaf->GetName()) == 0 &&
                strcmp(candidate->GetTypeName(), oldLeaf->GetTypeName()) == 0) {
                return candidate;
            }
        }
    }

    // Fallback: branch+leaf name matching.
    const char* oldBranchName = "";
    if (oldLeaf->GetBranch()) oldBranchName = oldLeaf->GetBranch()->GetName();

    const char* oldLeafName = oldLeaf->GetName();

    TBranch* b = newTree->GetBranch(oldBranchName);
    if (b) {
        TLeaf* l = b->GetLeaf(oldLeafName);
        if (l) return l;
    }

    // Fallback 2: scan for same leaf key.
    string oldKey = leafKey(oldLeaf);

    for (Int_t i = 0; i < newLeaves->GetEntries(); ++i) {
        TLeaf* l = (TLeaf*)newLeaves->At(i);
        if (!l) continue;
        if (leafKey(l) == oldKey) return l;
    }

    return 0;
}

static void printLeafSummary(vector<LeafStats>& stats) {
    printf("\nPer-leaf comparison summary:\n");
    printf("LEAF_SUMMARY_BEGIN\n");
    printf("%-45s %12s %12s %12s %14s %14s %12s %12s %12s\n",
           "leaf",
           "values",
           "diffs",
           "lenMis",
           "maxAbsDiff",
           "maxRelDiff",
           "firstDiff",
           "firstIdx",
           "firstLenMis");

    for (size_t i = 0; i < stats.size(); ++i) {
        LeafStats& s = stats[i];

        if (s.valueDiffs == 0 && s.lengthMismatches == 0) continue;

        printf("%-45s %12.0f %12.0f %12.0f %14.6g %14.6g %12.0f %12d %12.0f\n",
               s.key.c_str(),
               (double)s.valuesCompared,
               (double)s.valueDiffs,
               (double)s.lengthMismatches,
               s.maxAbsDiff,
               s.maxRelDiff,
               (double)s.firstDiffEntry,
               s.firstDiffIndex,
               (double)s.firstLengthMismatchEntry);
    }

    printf("LEAF_SUMMARY_END\n");
}

void compare_tree_nextlevel(
    const char* oldFileName,
    const char* newFileName,
    double absTol = 1e-9,
    double relTol = 1e-6,
    int maxDiffs = 1000,
    Long64_t maxEntries = -1
) {
    printf("============================================================\n");
    printf("Next-level ROOT tree validation comparison\n");
    printf("OLD: %s\n", oldFileName);
    printf("NEW: %s\n", newFileName);
    printf("absTol = %.3g   relTol = %.3g   maxDiffs = %d   maxEntries = %.0f\n",
           absTol, relTol, maxDiffs, (double)maxEntries);

    bool isPart1 = looksLikePart1(oldFileName) || looksLikePart1(newFileName);
    bool isPart2 = looksLikePart2(oldFileName) || looksLikePart2(newFileName);
    bool isPart3 = looksLikePart3(oldFileName) || looksLikePart3(newFileName);

    printf("File type guess: Part1=%d Part2=%d Part3=%d\n",
           isPart1 ? 1 : 0, isPart2 ? 1 : 0, isPart3 ? 1 : 0);
    printf("============================================================\n");

    // Lightweight dictionary load only.
    // Do not load StEEmcTreeMaker/StEvent/MuDST chain here.
    gSystem->AddDynamicPath(".sl73_x8664_gcc485/lib");
    int loadContainers = gSystem->Load("StEEmcPoolEEmcTreeContainers.so");
    printf("Load StEEmcPoolEEmcTreeContainers.so returned %d\n", loadContainers);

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
        printf("NEXT_COMPARE_RESULT: ERROR_OPEN_OLD\n");
        cerr << "ERROR: Could not open OLD file as valid ROOT file." << endl;
        return;
    }

    if (!newFile || newFile->IsZombie()) {
        printf("NEXT_COMPARE_RESULT: ERROR_OPEN_NEW\n");
        cerr << "ERROR: Could not open NEW file as valid ROOT file." << endl;
        return;
    }

    TTree* oldTree = getTreeFromFile(oldFile);
    TTree* newTree = getTreeFromFile(newFile);

    if (!oldTree) {
        printf("NEXT_COMPARE_RESULT: ERROR_NO_TREE_OLD\n");
        cerr << "ERROR: Could not find TTree in OLD file." << endl;
        oldFile->ls();
        return;
    }

    if (!newTree) {
        printf("NEXT_COMPARE_RESULT: ERROR_NO_TREE_NEW\n");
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

    bool entryCountMatch = (oldEntries == newEntries);

    if (entryCountMatch) printf("Entry count: MATCH\n");
    else                 printf("Entry count: DIFFER\n");

    printBranchSummary(oldTree, newTree);

    Long64_t nEntries = oldEntries;
    if (newEntries < nEntries) nEntries = newEntries;
    if (maxEntries >= 0 && maxEntries < nEntries) nEntries = maxEntries;

    printf("\nEntries to compare: %.0f\n", (double)nEntries);

    vector<TLeaf*> oldLeaves;
    vector<TLeaf*> newLeaves;
    vector<LeafStats> stats;

    TObjArray* leaves = oldTree->GetListOfLeaves();
    if (!leaves) {
        printf("NEXT_COMPARE_RESULT: ERROR_NO_LEAVES_OLD\n");
        return;
    }

    int skippedNonNumeric = 0;
    int skippedPart1Unsafe = 0;
    int skippedVariableLength = 0;
    int skippedFixedArray = 0;
    int missingInNew = 0;
    int typeMismatch = 0;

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
            if (oldLeaf->GetLeafCount() != 0) skippedVariableLength++;
            if (oldLeaf->GetLen() != 1) skippedFixedArray++;
            continue;
        }

        TLeaf* newLeaf = findMatchingLeafByIndexAndName(newTree, oldLeaf, i);

        if (!newLeaf) {
            missingInNew++;
            printf("MISSING LEAF IN NEW: %s\n", key.c_str());
            continue;
        }

        if (!isNumericLeaf(newLeaf)) {
            typeMismatch++;
            printf("TYPE MISMATCH / NEW NONNUMERIC: %s oldType=%s newType=%s\n",
                   key.c_str(),
                   oldLeaf->GetTypeName(),
                   newLeaf->GetTypeName());
            continue;
        }

        string oldType = oldLeaf->GetTypeName();
        string newType = newLeaf->GetTypeName();

        if (oldType != newType) {
            typeMismatch++;
            printf("TYPE MISMATCH: %s oldType=%s newType=%s\n",
                   key.c_str(),
                   oldType.c_str(),
                   newType.c_str());
            // Still compare numerically.
        }

        oldLeaves.push_back(oldLeaf);
        newLeaves.push_back(newLeaf);

        LeafStats st;
        st.key = key;
        st.typeName = oldType;
        stats.push_back(st);
    }

    printf("\nLeaf comparison setup:\n");
    printf("Numeric leaves selected: %d\n", (int)oldLeaves.size());
    printf("Skipped nonnumeric leaves: %d\n", skippedNonNumeric);
    printf("Skipped Part1 unsafe leaves: %d\n", skippedPart1Unsafe);
    printf("Skipped variable-length leaves in Part1: %d\n", skippedVariableLength);
    printf("Skipped fixed-array leaves in Part1: %d\n", skippedFixedArray);
    printf("Missing numeric leaves in NEW: %d\n", missingInNew);
    printf("Type mismatches: %d\n", typeMismatch);

    Long64_t totalValuesCompared = 0;
    Long64_t totalLeafLengthMismatches = 0;
    Long64_t totalValueDiffs = 0;
    int printedDiffs = 0;

    printf("\nStarting numeric comparison...\n");

    for (Long64_t entry = 0; entry < nEntries; ++entry) {
        oldTree->GetEntry(entry);
        newTree->GetEntry(entry);

        for (size_t il = 0; il < oldLeaves.size(); ++il) {
            TLeaf* oldLeaf = oldLeaves[il];
            TLeaf* newLeaf = newLeaves[il];

            Int_t oldN = oldLeaf->GetNdata();
            Int_t newN = newLeaf->GetNdata();

            if (oldN != newN) {
                stats[il].lengthMismatches++;
                totalLeafLengthMismatches++;

                if (stats[il].firstLengthMismatchEntry < 0) {
                    stats[il].firstLengthMismatchEntry = entry;
                    stats[il].oldNAtFirstLengthMismatch = oldN;
                    stats[il].newNAtFirstLengthMismatch = newN;
                }

                if (printedDiffs < maxDiffs) {
                    printf("DIFF leaf length entry=%.0f leaf=%s oldN=%d newN=%d\n",
                           (double)entry,
                           stats[il].key.c_str(),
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
                stats[il].valuesCompared++;

                if (!closeEnough(oldVal, newVal, absTol, relTol)) {
                    double adiff = fabs(newVal - oldVal);
                    double rdiff = relDiffValue(oldVal, newVal);

                    totalValueDiffs++;
                    stats[il].valueDiffs++;

                    if (adiff > stats[il].maxAbsDiff) {
                        stats[il].maxAbsDiff = adiff;
                        stats[il].maxRelDiff = rdiff;
                        stats[il].oldAtMaxAbs = oldVal;
                        stats[il].newAtMaxAbs = newVal;
                    }

                    if (rdiff > stats[il].maxRelDiff) {
                        stats[il].maxRelDiff = rdiff;
                    }

                    if (stats[il].firstDiffEntry < 0) {
                        stats[il].firstDiffEntry = entry;
                        stats[il].firstDiffIndex = j;
                    }

                    if (printedDiffs < maxDiffs) {
                        printf("DIFF value entry=%.0f leaf=%s index=%d old=%.17g new=%.17g diff=%.17g rel=%.17g\n",
                               (double)entry,
                               stats[il].key.c_str(),
                               j,
                               oldVal,
                               newVal,
                               newVal - oldVal,
                               rdiff);
                        printedDiffs++;
                    }
                }
            }
        }
    }

    printf("\nNext-level comparison summary:\n");
    printf("Entries compared: %.0f\n", (double)nEntries);
    printf("Numeric leaves selected: %d\n", (int)oldLeaves.size());
    printf("Total numeric values compared: %.0f\n", (double)totalValuesCompared);
    printf("Leaf length mismatches: %.0f\n", (double)totalLeafLengthMismatches);
    printf("Value differences beyond tolerance: %.0f\n", (double)totalValueDiffs);
    printf("Printed differences: %d\n", printedDiffs);

    printLeafSummary(stats);

    if (!entryCountMatch) {
        printf("NEXT_COMPARE_RESULT: DIFFER_ENTRY_COUNT\n");
    } else if (missingInNew != 0 || typeMismatch != 0) {
        printf("NEXT_COMPARE_RESULT: DIFFER_LEAF_SETUP\n");
    } else if (totalLeafLengthMismatches != 0 || totalValueDiffs != 0) {
        printf("NEXT_COMPARE_RESULT: DIFFER_VALUES\n");
    } else {
        printf("NEXT_COMPARE_RESULT: MATCH\n");
    }

    oldFile->Close();
    newFile->Close();

    printf("Done.\n");
}
