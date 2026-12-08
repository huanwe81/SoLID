// gem_geometry.C
// Measure each GEM's position and tilt from the GEMC solid_gem hits, and
// print the matching r / theta / phi lines for db_gemc.dat.
//
// Method (same as done by hand for the 82 deg file):
//   1. Take the entry points (lxin, lyin, lzin) of all hits in the front
//      copper layer (id%100 == frontID) of each GEM. They lie on one plane.
//   2. Fit that plane: its normal gives theta/phi, and the distance of the
//      plane from the target (along the normal) is d.
//   3. Chamber center: r = d - entrance_ref  (entrance_ref = -4.687 mm in
//      db_ratedig.dat, i.e. the front layer is 4.687 mm before the center).
//   4. Check: the strip layer (id%100 == stripID) should sit zrout = 9.19 mm
//      behind the front layer.
//
// GEMC detector id = 1000000 + n*100000 + sec*1000 + layer, n = GEM number.
//
// Usage (plain root is enough):
//   root -l -b -q 'gem_geometry.C("myfile.root")'
//   root -l -b -q 'gem_geometry.C("myfile.root", 5000000)'   // read more entries

#include <TError.h>
#include <TFile.h>
#include <TMath.h>
#include <TMatrixD.h>
#include <TMatrixDSym.h>
#include <TMatrixDSymEigen.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <TVector3.h>
#include <TVectorD.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <vector>

void gem_geometry(const char* file, Long64_t maxEntries = 2000000,
                  int frontID = 5, int stripID = 19, double entranceRef_mm = -4.687)
{
  TFile* f = TFile::Open(file);
  if (!f || f->IsZombie()) {
    Error("gem_geometry", "Cannot open %s", file);
    return;
  }
  TTree* t = (TTree*)f->Get("solid_gem");
  if (!t) {
    Error("gem_geometry", "No solid_gem tree in %s", file);
    return;
  }

  TTreeReader r(t);
  TTreeReaderValue<std::vector<double>> id(r, "id");
  TTreeReaderValue<std::vector<double>> x(r, "lxin");
  TTreeReaderValue<std::vector<double>> y(r, "lyin");
  TTreeReaderValue<std::vector<double>> z(r, "lzin");

  std::map<int, std::vector<TVector3>> front, strip;  // keyed by GEM number n
  Long64_t nread = 0;
  while (nread < maxEntries && r.Next()) {
    ++nread;
    for (size_t i = 0; i < id->size(); ++i) {
      const long det = std::lround(id->at(i));
      const int layer = det % 100;
      const int gem = (det / 100000) % 10;
      const TVector3 p(x->at(i), y->at(i), z->at(i));
      if (layer == frontID) front[gem].push_back(p);
      else if (layer == stripID) strip[gem].push_back(p);
    }
  }
  if (r.GetEntryStatus() != TTreeReader::kEntryValid &&
      r.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
    Error("gem_geometry", "Tree reading stopped with status %d", r.GetEntryStatus());
    return;
  }
  printf("Read %lld entries of solid_gem from %s\n\n", nread, file);
  if (front.empty()) {
    Error("gem_geometry", "No hits with id%%100 == %d found; read more entries?", frontID);
    return;
  }

  for (auto& kv : front) {
    const int gem = kv.first;
    const std::vector<TVector3>& pts = kv.second;
    const double N = pts.size();
    printf("=== GEM %d: %zu front-layer hits\n", gem, pts.size());
    if (pts.size() < 3) {
      printf("    too few hits to fit a plane, skipped\n\n");
      continue;
    }

    // Plane fit: normal = eigenvector of the smallest covariance eigenvalue.
    TVector3 m(0, 0, 0);
    for (const TVector3& p : pts) m += p;
    m *= 1.0 / N;
    TMatrixDSym c(3);
    for (const TVector3& p : pts) {
      const TVector3 d = p - m;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) c(i, j) += d[i] * d[j] / N;
    }
    TMatrixDSymEigen eig(c);
    const TVectorD ev = eig.GetEigenValues();   // sorted largest first
    const TMatrixD V = eig.GetEigenVectors();
    TVector3 n(V(0, 2), V(1, 2), V(2, 2));
    if (n.Dot(m) < 0) n = -n;                    // point away from the target

    const double d5 = n.Dot(m);                  // target -> front layer [mm]
    double res2 = 0;
    for (const TVector3& p : pts) res2 += std::pow(n.Dot(p) - d5, 2);
    const double rms = std::sqrt(res2 / N);

    double gap = -1;                             // front layer -> strip layer [mm]
    if (!strip[gem].empty()) {
      double s = 0;
      for (const TVector3& p : strip[gem]) s += n.Dot(p) - d5;
      gap = s / strip[gem].size();
    }

    const double rcenter = (d5 - entranceRef_mm) * 1e-3;  // [m]
    const double theta = n.Theta() * TMath::RadToDeg();
    const double phi = n.Phi() * TMath::RadToDeg();
    const double offset = (m - d5 * n).Mag();    // hit centroid off the normal line [mm]

    printf("    plane normal: theta = %.3f deg, phi = %.3f deg\n", theta, phi);
    printf("    front layer distance d = %.3f mm, plane-fit rms = %.4f mm\n", d5, rms);
    printf("    hit spread in plane: %.1f x %.1f mm (rms)\n", std::sqrt(ev[0]), std::sqrt(ev[1]));
    if (gap >= 0)
      printf("    strip layer is %.3f mm behind front layer (expect zrout = 9.19)\n", gap);
    printf("    hit centroid is %.1f mm from the normal line through the target\n", offset);
    if (std::sqrt(ev[1]) < 1.0)
      printf("    WARNING: hits almost on a line, tilt is unreliable; read more entries\n");
    if (rms > 0.05)
      printf("    WARNING: hits do not lie on one plane (wrong frontID?)\n");
    printf("  db_gemc.dat:\n");
    printf("    gemc.gem%d.r = %.4f\n", gem, rcenter);
    printf("    gemc.gem%d.theta = %.1f\n", gem, theta);
    printf("    gemc.gem%d.phi = %.1f\n\n", gem, phi);
  }
}
