// trim_gemc.C
// Make a trimmed copy of a GEMC output file: keep only the events that have
// at least one hit in the GEMs (solid_gem tree), and drop all the others.
//
// GEMC writes one tree per bank (header, generated, flux, solid_gem, ...),
// and entry i of every tree is the same event. This macro copies every tree,
// keeping the same entries in all of them, so the trees stay in step and the
// digitizer can read the trimmed file just like the original one.
//
// The thrown-event count in the file name (e.g. 9.181e9) is NOT changed:
// it is still the number of beam electrons simulated, and the rate scripts
// (gem_strip_rate.C) need that number, not the number of events kept.
//
// prescale = N keeps only every Nth event of the input (entries 0, N, 2N, ...),
// i.e. 1/N of the sample. Then the file stands for 1/N of the thrown
// electrons, so divide the thrown-event count in the output name by N
// (e.g. 9.181e9 / 8 = 1.147625e9).
//
// Usage (plain root is enough):
//   root -l -b -q 'trim_gemc.C("in.root")'                 // writes in_trim.root
//   root -l -b -q 'trim_gemc.C("in.root", "out.root")'
//   root -l -b -q 'trim_gemc.C("in.root", "out.root", 8)'  // keep 1/8 of the events

#include <TFile.h>
#include <TKey.h>
#include <TString.h>
#include <TTree.h>

#include <cstdio>
#include <vector>

void trim_gemc(const char* inName, const char* outName = nullptr,
               int prescale = 1, const char* hitTree = "solid_gem")
{
  TFile* fin = TFile::Open(inName);
  if (!fin || fin->IsZombie()) { Error("trim_gemc", "Cannot open %s", inName); return; }

  TTree* gem = (TTree*)fin->Get(hitTree);
  if (!gem) { Error("trim_gemc", "No %s tree in %s", hitTree, inName); return; }

  // 1. Find the events that have GEM hits (the "id" vector is not empty).
  std::vector<double>* id = nullptr;
  gem->SetBranchStatus("*", 0);
  gem->SetBranchStatus("id", 1);
  gem->SetBranchAddress("id", &id);
  const Long64_t nAll = gem->GetEntries();
  std::vector<Long64_t> keep;
  if (prescale < 1) prescale = 1;
  for (Long64_t i = 0; i < nAll; i += prescale) {
    gem->GetEntry(i);
    if (id && !id->empty()) keep.push_back(i);
  }
  gem->ResetBranchAddresses();
  gem->SetBranchStatus("*", 1);
  printf("%s: %lld events, keeping 1/%d of them, %zu with hits in %s\n",
         inName, nAll, prescale, keep.size(), hitTree);

  // 2. Copy every tree, keeping only those entries.
  TString out = outName ? TString(outName) : TString(inName);
  if (!outName) { out.ReplaceAll(".root", ""); out += "_trim.root"; }
  TFile* fout = TFile::Open(out, "RECREATE");
  if (!fout || fout->IsZombie()) { Error("trim_gemc", "Cannot create %s", out.Data()); return; }

  TIter next(fin->GetListOfKeys());
  TString done = ";";
  while (TKey* key = (TKey*)next()) {
    if (done.Contains(TString(";") + key->GetName() + ";")) continue;  // skip older cycles
    done += TString(key->GetName()) + ";";
    TObject* obj = key->ReadObj();
    fout->cd();
    if (TTree* t = dynamic_cast<TTree*>(obj)) {
      if (t->GetEntries() != nAll) {
        // Not an event tree (e.g. run info): copy it whole.
        t->CloneTree(-1, "fast")->Write();
        printf("  %-12s copied whole (%lld entries)\n", t->GetName(), t->GetEntries());
        continue;
      }
      TTree* c = t->CloneTree(0);
      for (Long64_t i : keep) { t->GetEntry(i); c->Fill(); }
      c->Write();
      printf("  %-12s %lld -> %lld entries\n", t->GetName(), t->GetEntries(), c->GetEntries());
    } else {
      obj->Write(key->GetName());
    }
  }
  fout->Close();
  fin->Close();
  printf("Wrote %s\n", out.Data());
}
