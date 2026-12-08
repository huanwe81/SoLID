#include <TChain.h>
#include <TError.h>
#include <TSystem.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <algorithm>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>

// Diagnostic for strip_by_gem.C: shows what the GEM cluster branches really
// contain, to find out why only GEM10_Y gets filled.
//   root -l -b -q 'check_gem_clusters.C("beamtest_hallc_3625_0.root")'
void check_gem_clusters(const char* input, int nPrint = 5)
{
  if (gSystem->AccessPathName(input, kReadPermission)) {
    Error("check_gem_clusters", "Cannot read input file %s", input);
    return;
  }

  TChain ch("EvTree");
  ch.Add(input);

  printf("\n=== Branch types (GEM_*, trigger_type) ===\n");
  ch.Print("GEM*");
  ch.Print("trigger_type");

  TTreeReader r(&ch);
  TTreeReaderValue<int> trig(r, "trigger_type");
  TTreeReaderValue<int> nCl(r, "GEM_nCluster");
  TTreeReaderArray<int> plane(r, "GEM_planeID");
  TTreeReaderArray<int> size(r, "GEM_size");
  TTreeReaderArray<int> axis(r, "GEM_axis");
  TTreeReaderValue<std::vector<int>> strip(r, "GEM_stripNo");

  std::map<int, long> trigCount;
  std::map<std::pair<int, int>, long> clusters;  // (planeID, axis) -> clusters
  std::map<std::pair<int, int>, long> filled;    // (planeID, axis) -> strips strip_by_gem would fill
  long nEv = 0, nArrayMismatch = 0, nSumMismatch = 0, nDropped = 0;
  int printed = 0;

  while (r.Next()) {
    trigCount[*trig]++;
    if (*trig != 253) continue;
    nEv++;

    const std::vector<int>& strips = *strip;
    const int n = *nCl;
    const int nP = plane.GetSize(), nA = axis.GetSize(), nS = size.GetSize();
    if (nP != n || nA != n || nS != n) nArrayMismatch++;
    const int nSafe = std::min({n, nP, nA, nS});

    long sumSize = 0;
    for (int c = 0; c < nSafe; c++) sumSize += size[c];
    if (sumSize != (long)strips.size()) nSumMismatch++;

    if (printed < nPrint) {
      printf("\n--- event %lld: nCluster=%d  planeID[%d] axis[%d] size[%d]  "
             "stripNo[%zu]  sum(size)=%ld\n",
             r.GetCurrentEntry(), n, nP, nA, nS, strips.size(), sumSize);
      for (int c = 0; c < nSafe; c++)
        printf("  cluster %2d: planeID=%d axis=%d size=%d\n", c, plane[c], axis[c], size[c]);
      printf("  stripNo:");
      for (size_t i = 0; i < strips.size() && i < 40; i++) printf(" %d", strips[i]);
      if (strips.size() > 40) printf(" ...");
      printf("\n");
      printed++;
    }

    // Same offset bookkeeping as strip_by_gem.C.
    int k = 0;
    for (int c = 0; c < nSafe; c++) {
      const std::pair<int, int> key(plane[c], axis[c]);
      clusters[key]++;
      for (int s = 0; s < size[c]; s++) {
        if (k + s < (int)strips.size()) filled[key]++;
        else nDropped++;
      }
      k += size[c];
    }
  }

  printf("\n=== trigger_type counts ===\n");
  for (auto& t : trigCount) printf("  %5d : %ld\n", t.first, t.second);

  printf("\n=== trigger 253 events: %ld ===\n", nEv);
  printf("  events where planeID/axis/size length != GEM_nCluster : %ld\n", nArrayMismatch);
  printf("  events where sum(GEM_size) != GEM_stripNo length      : %ld\n", nSumMismatch);
  printf("  strips dropped by the 'k + s >= strips.size()' break  : %ld\n", nDropped);

  printf("\n  planeID axis   clusters   strips filled\n");
  for (auto& c : clusters)
    printf("  %7d %4d %10ld %15ld\n", c.first.first, c.first.second, c.second, filled[c.first]);
}
