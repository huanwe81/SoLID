// local_to_lab.C
// Convert the GEM hit entry/exit points of a GEMC file from local (layer)
// coordinates to lab coordinates, which is what libsolgem expects.
//
// Some GEMC files store lxin/lyin/lzin and lxout/lyout/lzout of the solid_gem
// tree relative to the centre of each detector layer; others store them in the
// lab frame. This macro writes a copy of the file with those six branches in
// the lab frame [mm]. All other branches and trees are copied unchanged, and
// the input file is not modified.
//
// Method, for GEMs tilted by theta on the -x side of the beam (phi = 180 deg):
//   u = lx,  v = ly,  w = lz + (distance of the layer centre from the target)
//   x = u*cos(theta) - w*sin(theta)
//   y = v
//   z = u*sin(theta) + w*cos(theta)
// The distance of the front copper layer (id%100 == 5) is measured from the
// lab positions x/y/z that are already in the file. The other layers are at
// fixed depths behind it (layerDepth below).
//
// Check: the middle of each converted step is compared with the lab x/y/z.
//
// GEMC detector id = 1000000 + n*100000 + sec*1000 + layer, n = GEM number.
//
// Usage (plain root is enough):
//   root -l -b -q 'local_to_lab.C("in.root")'                  // writes in_lab.root
//   root -l -b -q 'local_to_lab.C("in.root", "out.root", 18)'  // theta in deg

#include <TError.h>
#include <TFile.h>
#include <TKey.h>
#include <TMath.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

void local_to_lab(const char* inName, const char* outName = nullptr,
                  double theta_deg = 18.0)
{
  // Depth of each layer centre behind the front copper layer centre [mm]
  const std::map<int, double> layerDepth = {
    {5, 0.0}, {6, 1.5025}, {7, 3.005}, {9, 3.06}, {10, 4.0625}, {11, 5.065}, {19, 9.1875}};
  const double c = std::cos(theta_deg * TMath::DegToRad());
  const double s = std::sin(theta_deg * TMath::DegToRad());

  TString out = outName ? TString(outName) : TString(inName);
  if (!outName) { out.ReplaceAll(".root", ""); out += "_lab.root"; }
  if (out == inName) { Error("local_to_lab", "Output must differ from input"); return; }

  TFile* fin = TFile::Open(inName);
  if (!fin || fin->IsZombie()) { Error("local_to_lab", "Cannot open %s", inName); return; }
  TTree* t = (TTree*)fin->Get("solid_gem");
  if (!t) { Error("local_to_lab", "No solid_gem tree in %s", inName); return; }

  const int nb = 10;
  const char* name[nb] = {"id", "x", "y", "z", "lxin", "lyin", "lzin", "lxout", "lyout", "lzout"};
  std::vector<double>* b[nb] = {nullptr};
  for (int i = 0; i < nb; ++i)
    if (t->SetBranchAddress(name[i], &b[i]) < 0) {
      Error("local_to_lab", "Cannot read branch %s", name[i]);
      return;
    }
  const Long64_t nEvents = t->GetEntries();

  // 1. Distance of each GEM's front layer from the target, from the lab x/y/z.
  struct Stat { double n = 0, sum = 0, min = 1e30, max = -1e30; };
  std::map<int, Stat> front;
  for (Long64_t e = 0; e < nEvents; ++e) {
    t->GetEntry(e);
    for (size_t i = 0; i < b[0]->size(); ++i) {
      const long id = std::lround(b[0]->at(i));
      if (!layerDepth.count(id % 100)) {
        Error("local_to_lab", "Unknown layer in detector id %ld", id);
        return;
      }
      // Local z cannot exceed half a layer; lab z is about 20 m.
      if (std::fabs(b[6]->at(i)) > 100 || std::fabs(b[9]->at(i)) > 100) {
        Error("local_to_lab", "%s already has lab coordinates; nothing to convert", inName);
        return;
      }
      if (id % 100 != 5) continue;
      // Lab depth of the hit minus its depth inside the layer = layer centre
      const double w = -b[1]->at(i) * s + b[3]->at(i) * c - (b[6]->at(i) + b[9]->at(i)) / 2;
      Stat& q = front[(id / 100000) % 10];
      q.n += 1;
      q.sum += w;
      q.min = std::min(q.min, w);
      q.max = std::max(q.max, w);
    }
  }
  for (auto& kv : front) {
    const Stat& q = kv.second;
    printf("GEM %d: front layer at %.4f mm from the target (%.0f hits)\n", kv.first, q.sum / q.n, q.n);
    if (q.max - q.min > 0.05) {
      Error("local_to_lab", "GEM %d front layer is not flat at theta = %g deg (spread %.3f mm); wrong angle?",
            kv.first, theta_deg, q.max - q.min);
      return;
    }
  }

  // 2. Copy every tree, converting the six branches of solid_gem.
  TFile* fout = TFile::Open(out, "RECREATE");
  if (!fout || fout->IsZombie()) { Error("local_to_lab", "Cannot create %s", out.Data()); return; }

  double maxAcross = 0, maxDepth = 0, sum = 0;
  Long64_t nHits = 0;
  TIter next(fin->GetListOfKeys());
  TString done = ";";
  while (TKey* key = (TKey*)next()) {
    if (done.Contains(TString(";") + key->GetName() + ";")) continue;  // skip older cycles
    done += TString(key->GetName()) + ";";
    if (TString(key->GetName()) == "solid_gem") {
      fout->cd();
      TTree* o = t->CloneTree(0);  // shares the branch addresses set above
      for (Long64_t e = 0; e < nEvents; ++e) {
        t->GetEntry(e);
        for (size_t i = 0; i < b[0]->size(); ++i) {
          const long id = std::lround(b[0]->at(i));
          const int gem = (id / 100000) % 10;
          if (!front.count(gem)) {
            Error("local_to_lab", "No front-layer hits for GEM %d; cannot place it", gem);
            fout->Close();
            return;
          }
          const double w0 = front[gem].sum / front[gem].n + layerDepth.at(id % 100);
          for (int k = 4; k <= 7; k += 3) {  // entry point, then exit point
            const double u = b[k]->at(i), w = b[k + 2]->at(i) + w0;
            b[k]->at(i) = u * c - w * s;
            b[k + 2]->at(i) = u * s + w * c;
          }
          // Compare the middle of the step with the lab position in the file
          const double dx = (b[4]->at(i) + b[7]->at(i)) / 2 - b[1]->at(i);
          const double dy = (b[5]->at(i) + b[8]->at(i)) / 2 - b[2]->at(i);
          const double dz = (b[6]->at(i) + b[9]->at(i)) / 2 - b[3]->at(i);
          const double du = dx * c + dz * s, dw = -dx * s + dz * c;
          maxAcross = std::max(maxAcross, std::hypot(du, dy));
          maxDepth = std::max(maxDepth, std::fabs(dw));
          sum += std::sqrt(dx * dx + dy * dy + dz * dz);
          ++nHits;
        }
        o->Fill();
      }
      o->Write();
      printf("solid_gem: converted %lld hits in %lld events\n", nHits, nEvents);
      continue;
    }
    TObject* obj = key->ReadObj();
    fout->cd();
    if (TTree* other = dynamic_cast<TTree*>(obj)) other->CloneTree(-1, "fast")->Write();
    else obj->Write(key->GetName());
  }
  if (nHits)
    printf("Step middle vs lab x/y/z: mean distance %.4f mm, max %.3f mm across, %.3f mm in depth\n",
           sum / nHits, maxAcross, maxDepth);
  fout->Close();
  fin->Close();
  printf("Wrote %s\n", out.Data());
}
