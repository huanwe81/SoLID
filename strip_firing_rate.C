#include <TCanvas.h>
#include <TChain.h>
#include <TError.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TList.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTreeReader.h>
#include <TTreeReaderArray.h>
#include <TTreeReaderValue.h>

#include <cctype>
#include <iostream>
#include <limits>
#include <memory>
#include <vector>

// Strip counts and firing rate for every GEM plane, separately for
// X hits (GEM_axis == 0) and Y hits (GEM_axis == 1), in a single pass.
// Also fills a Y-strip vs X-strip rate map per GEM: every X strip fired in an
// event is paired with every Y strip fired in the same GEM in that event.
//
// Normalisation: the GEMs are read out only for a short window after each trigger, so
//     rate = counts / (number of triggers x readout window)
// This is the hit rate only for a random or pulser trigger. The run time and trigger
// rate are printed for information (trigger_time, 250 MHz clock); they are not used.
//
// Usage (from the shell; keep the single quotes):
//   root -l -b -q 'strip_firing_rate.C("beamtest_hallc_4770")'
//       -> reads beamtest_hallc_4770_*.root (_0, _1, _2, ...), saves to beamtest_hallc_4770/
//   root -l -b -q 'strip_firing_rate.C("out.6001.root", "18deg Run 6001")'
//   root -l -b -q 'strip_firing_rate.C("beamtest_hallc_4770_*.root", "18deg Run 4770")'
//   root -l -b -q 'strip_firing_rate.C("beamtest_hallc_4770", "", 253, "", 250)'
//       -> 250 ns readout window
//   root -l -b -q 'strip_firing_rate.C("beamtest_hallc_4770", "", 253, "", 150, 75)'
//       -> strips above 75 ADC, saves to beamtest_hallc_4770_adc75/
//
//   files    : a run prefix such as "beamtest_hallc_4770" (reads every
//              beamtest_hallc_4770_*.root), one ROOT file, or a wildcard pattern
//   runLabel : text put in every plot title (defaults to the run prefix or file name)
//   trigger  : trigger_type to keep (default 253)
//   outDir   : folder for the PNGs (default: made from runLabel,
//              e.g. "18deg Run 4770" -> "18deg_Run4770"); created if missing
//   windowNs : GEM readout window in ns = number of samples x sample period
//              (default 150 = 6 x 25 ns: GEM_stripTs0 to GEM_stripTs5 in the beam-test files)
//   adcCut   : keep only strips whose largest ADC sample (GEM_stripAdc) is above this
//              (default -1: no cut); use the same cut in gem_strip_rate.C to compare
void strip_firing_rate(const char* files = "beamtest_hallc_4770",
                       const char* runLabel = "",
                       int trigger = 253,
                       const char* outDir = "",
                       double windowNs = 150,
                       double adcCut = -1)
{
  constexpr double clockHz = 250e6;  // trigger_time ticks per second

  if (windowNs <= 0) {
    Error("strip_firing_rate", "The readout window must be above 0 ns (got %g).", windowNs);
    return;
  }

  // A bare run prefix ("beamtest_hallc_4770": no ".root", no wildcard) means
  // all of that run's files: beamtest_hallc_4770_*.root.
  TString input(files);
  TString pattern = input;
  if (!input.EndsWith(".root") && !input.Contains("*") && !input.Contains("?")) {
    while (input.EndsWith("_")) input.Remove(input.Length() - 1);
    pattern = input + "_*.root";
  }

  const TString label = (runLabel && runLabel[0]) ? TString(runLabel) : input;

  // Output folder: "18deg Run 4770" -> "18deg_Run4770".
  TString dir = (outDir && outDir[0]) ? TString(outDir) : label;
  if (!(outDir && outDir[0])) {
    dir.ReplaceAll(".root", "");
    dir.ReplaceAll("Run ", "Run");
    for (Ssiz_t i = 0; i < dir.Length(); i++) {
      const char ch = dir[i];
      if (!(isalnum((unsigned char)ch) || ch == '_' || ch == '-' || ch == '.')) dir[i] = '_';
    }
    while (dir.Contains("__")) dir.ReplaceAll("__", "_");
    dir = dir.Strip(TString::kBoth, '_');
    if (dir.IsNull()) dir = "plots";
    if (adcCut > 0) dir += Form("_adc%g", adcCut);  // don't overwrite the plots without a cut
  }

  TChain ch("EvTree");
  ch.Add(pattern);
  if (ch.GetNtrees() == 0 || ch.GetEntries() <= 0) {
    Error("strip_firing_rate", "No events found in \"%s\".", pattern.Data());
    return;
  }
  ch.GetListOfFiles()->Print();

  TTreeReader r(&ch);
  TTreeReaderValue<int> trig(r, "trigger_type");
  TTreeReaderValue<ULong64_t> trigTime(r, "trigger_time");
  TTreeReaderValue<int> nCl(r, "GEM_nCluster");
  TTreeReaderArray<int> plane(r, "GEM_planeID");
  TTreeReaderArray<int> size(r, "GEM_size");
  TTreeReaderArray<int> axis(r, "GEM_axis");
  TTreeReaderValue<std::vector<int>> strip(r, "GEM_stripNo");
  // Same order as GEM_stripNo. Read only if needed, so files without it still work with no cut.
  std::unique_ptr<TTreeReaderValue<std::vector<float>>> stripAdc;
  if (adcCut > 0) stripAdc.reset(new TTreeReaderValue<std::vector<float>>(r, "GEM_stripAdc"));

  const int nGem = 4;
  const int nAxis = 2;
  const char* name[nGem] = {"GEM00", "GEM01", "GEM10", "GEM11"};  // planeID 0..3
  const char* view[nAxis] = {"X", "Y"};                           // GEM_axis 0, 1

  // h[planeID][axis]
  TH1D* h[nGem][nAxis];
  for (int g = 0; g < nGem; g++) {
    for (int a = 0; a < nAxis; a++) {
      const TString histName = TString::Format("%s_%s", name[g], view[a]);
      const TString title = TString::Format("%s: %s (%s);strip number;counts", label.Data(), name[g], view[a]);
      h[g][a] = new TH1D(histName.Data(), title.Data(), 256, -0.5, 255.5);
    }
  }

  // h2[planeID]: Y strip vs X strip
  TH2D* h2[nGem];
  for (int g = 0; g < nGem; g++) {
    const TString histName = TString::Format("%s_YvsX", name[g]);
    const TString title = TString::Format("%s: %s;X strip number;Y strip number;rate (kHz)", label.Data(), name[g]);
    h2[g] = new TH2D(histName.Data(), title.Data(), 256, -0.5, 255.5, 256, -0.5, 255.5);
    h2[g]->SetStats(0);
  }

  // Strips fired in the current event, per GEM and axis.
  std::vector<int> fired[nGem][nAxis];

  Long64_t nSelected = 0;
  Long64_t nSizeMismatch = 0;  // events where GEM_size does not add up to GEM_stripNo's length
  ULong64_t minTime = std::numeric_limits<ULong64_t>::max();
  ULong64_t maxTime = 0;

  while (r.Next()) {
    if (*trig != trigger) continue;

    nSelected++;
    if (*trigTime < minTime) minTime = *trigTime;
    if (*trigTime > maxTime) maxTime = *trigTime;

    // GEM_stripNo is one flat list for the whole event, stored cluster by cluster:
    // cluster c owns the next GEM_size[c] entries.
    size_t k = 0;
    for (int c = 0; c < *nCl; c++) {
      const int g = plane[c];
      const int a = axis[c];
      for (int s = 0; s < size[c]; s++, k++) {
        if (k >= strip->size()) break;
        if (stripAdc && (**stripAdc).at(k) <= adcCut) continue;
        if (g < 0 || g >= nGem || a < 0 || a >= nAxis) continue;
        h[g][a]->Fill((*strip)[k]);
        fired[g][a].push_back((*strip)[k]);
      }
    }
    if (k != strip->size() && nSizeMismatch++ < 5)
      Warning("strip_firing_rate", "Entry %lld: sum of GEM_size = %zu but GEM_stripNo has %zu strips.",
              r.GetCurrentEntry(), k, strip->size());

    // Y vs X: pair every X strip with every Y strip fired in the same GEM in this event
    for (int g = 0; g < nGem; g++) {
      for (int x : fired[g][0])
        for (int y : fired[g][1]) h2[g]->Fill(x, y);
      fired[g][0].clear();
      fired[g][1].clear();
    }
  }

  if (r.GetEntryStatus() != TTreeReader::kEntryBeyondEnd) {
    Error("strip_firing_rate", "Tree reading stopped with status %d.", r.GetEntryStatus());
    return;
  }
  
  if (nSelected == 0) {
    Error("strip_firing_rate", "No trigger_type == %d events found.", trigger);
    return;
  }

  const double elapsedSec = double(maxTime - minTime) / clockHz;
  const double liveSec = nSelected * windowNs * 1e-9;  // total time the GEMs were read out
  std::cout << "Matching events   = " << nSelected << '\n'
            << "Min trigger_time  = " << minTime / clockHz << " s\n"
            << "Max trigger_time  = " << maxTime / clockHz << " s\n"
            << "Elapsed time      = " << elapsedSec << " s\n";
  if (elapsedSec > 0)
    std::cout << "Trigger rate      = " << nSelected / elapsedSec << " Hz\n";
  if (adcCut > 0) std::cout << "ADC cut           = largest sample > " << adcCut << '\n';
  std::cout << "Readout window    = " << windowNs << " ns\n"
            << "Total readout time = " << liveSec << " s (triggers x window, used for the rates)\n";

  // Create the output folder only now, so a failed run leaves no empty folder.
  if (gSystem->AccessPathName(dir) && gSystem->mkdir(dir, true) != 0) {
    Error("strip_firing_rate", "Could not create output folder \"%s\".", dir.Data());
    return;
  }
  std::cout << "Saving plots to " << dir << "/\n";

  // --- Raw counts: one 2x2 canvas per axis ---
  for (int a = 0; a < nAxis; a++) {
    TCanvas* cv = new TCanvas(Form("cv_counts_%s", view[a]), Form("%s strip counts (%s)", label.Data(), view[a]), 1200, 800);
    cv->Divide(2, 2);
    for (int g = 0; g < nGem; g++) {
      cv->cd(g + 1);
      h[g][a]->DrawCopy("HIST");  // copy, so the later rate scaling doesn't change this canvas
    }
    cv->SaveAs(Form("%s/strip_counts_same_run_%s.png", dir.Data(), view[a]));
  }

  // --- Convert to rate (kHz): counts / (triggers x readout window) / 1000 ---
  for (int g = 0; g < nGem; g++) {
    for (int a = 0; a < nAxis; a++) {
      std::cout << name[g] << " " << view[a] << " entries = " << h[g][a]->GetEntries() << '\n';
      h[g][a]->Scale(1.0 / liveSec / 1e3);
      h[g][a]->GetYaxis()->SetTitle("rate (kHz)");
    }
  }

  // --- Firing rate: one 2x2 canvas per axis ---
  for (int a = 0; a < nAxis; a++) {
    TCanvas* cv = new TCanvas(Form("cv_rate_%s", view[a]), Form("%s strip firing rate (%s)", label.Data(), view[a]), 1200, 800);
    cv->Divide(2, 2);
    for (int g = 0; g < nGem; g++) {
      cv->cd(g + 1);
      h[g][a]->Draw("HIST");
    }
    cv->SaveAs(Form("%s/strip_firing_rate_%s.png", dir.Data(), view[a]));
  }

  // --- Y vs X rate map per GEM, colour = rate in kHz (rainbow: blue low, red high) ---
  gStyle->SetPalette(kRainBow);
  gStyle->SetNumberContours(255);
  TCanvas* cv2 = new TCanvas("cv_rate_YvsX", Form("%s strip firing rate (Y vs X)", label.Data()), 1200, 1000);
  cv2->Divide(2, 2);
  for (int g = 0; g < nGem; g++) {
    h2[g]->Scale(1.0 / liveSec / 1e3);
    cv2->cd(g + 1);
    gPad->SetRightMargin(0.15);  // room for the colour scale
    h2[g]->Draw("COLZ");
  }
  cv2->SaveAs(Form("%s/strip_firing_rate_YvsX.png", dir.Data()));
}
