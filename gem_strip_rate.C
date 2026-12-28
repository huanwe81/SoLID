// Strip rates for a digitized simulation file.
//
// Normalisation: the simulation throws nEvents beam electrons. At beam current I
// they correspond to a beam time  T = nEvents * e / I, so every simulated hit is
// worth  I / e / nEvents  Hz:
//     rate (Hz) = counts * (I in A) / 1.6e-19 / nEvents
//
// current_uA and nEvents default to the values written in the file name
// (e.g. "..._4.4715e12_80uA_..." -> nEvents = 4.4715e12, I = 80 uA).
// Pass them explicitly to override.
//
// adcCut keeps only strips whose largest ADC sample is above it (default: no cut).
// To compare with beam data, use the same cut in strip_firing_rate.C.
//
// Usage:
//   root -l -b -q 'gem_strip_rate.C("file_digitized.root")'
//   root -l -b -q 'gem_strip_rate.C("file_digitized.root", 80, 4.4715e12)'
//   root -l -b -q 'gem_strip_rate.C("file_digitized.root", -1, -1, 4, 75)'
//       -> strips above 75 ADC, saved as file_digitized_adc75_striprate.png etc.
void gem_strip_rate(
    const char* fileName   = "HallC_beamtest_BeamOnTarget_4.4715e12_80uA_newCh_82deg_digitized.root",
    double      current_uA = -1,           // beam current in uA   (-1: read from file name)
    double      nEvents    = -1,           // number of thrown events (-1: read from file name)
    int         nPlanes    = 4,            // fPlane 0,1,2,3 = GEM 00, 01, 10, 11
    double      adcCut     = -1)           // keep strips with largest ADC sample > adcCut (-1: no cut)
{
  const double e = 1.6e-19;                // C

  TFile* f = TFile::Open(fileName);
  if (!f || f->IsZombie()) { Error("gem_strip_rate", "Cannot open %s", fileName); return; }
  TTree* digtree = (TTree*)f->Get("digtree");
  if (!digtree) { Error("gem_strip_rate", "No digtree in %s", fileName); return; }

  // Read the current and thrown-event count from the file name if not given
  TString base = gSystem->BaseName(fileName);
  if (current_uA <= 0) {
    TObjArray* m = TPRegexp("([0-9]+(\\.[0-9]+)?)uA").MatchS(base);
    if (m->GetEntriesFast() > 1) current_uA = ((TObjString*)m->At(1))->GetString().Atof();
    delete m;
  }
  if (nEvents <= 0) {
    TObjArray* m = TPRegexp("([0-9]+(\\.[0-9]+)?[eE][0-9]+)").MatchS(base);
    if (m->GetEntriesFast() > 1) nEvents = ((TObjString*)m->At(1))->GetString().Atof();
    delete m;
  }
  if (current_uA <= 0 || nEvents <= 0) {
    Error("gem_strip_rate", "Could not read the current (%g uA) or number of events (%g) from \"%s\"; "
          "pass them as arguments, e.g. gem_strip_rate(\"%s\", 80, 4.4715e12)",
          current_uA, nEvents, base.Data(), fileName);
    return;
  }

  const double weight = current_uA * 1e-6 / e / nEvents;                  // Hz per simulated hit
  const double T      = 1.0 / weight;                                     // equivalent beam time (s)
  cout << "Current = " << current_uA << " uA,  thrown events = " << nEvents
       << ",  digtree entries = " << digtree->GetEntries() << endl;
  cout << "Rate per hit = I/e/N = " << weight << " Hz  (equivalent beam time T = " << T << " s)" << endl;

  // Largest sample > adcCut is the same as any of the 10 samples > adcCut
  TString adcSel = "1";                                                   // no cut
  if (adcCut > 0) {
    adcSel = "(";
    for (int s = 0; s < 10; s++) adcSel += Form("%sfGEMStrips.fADC[][%d]>%g", s ? "||" : "", s, adcCut);
    adcSel += ")";
    cout << "ADC cut: largest sample > " << adcCut << endl;
  }

  const char* axis[2] = {"X", "Y"};          // fProj = 0 -> X, fProj = 1 -> Y

  TCanvas* c = new TCanvas("c", "fStrip rate", 1000, 400 * nPlanes);
  c->Divide(2, nPlanes);

  for (int plane = 0; plane < nPlanes; plane++) {
    for (int proj = 0; proj < 2; proj++) {
      c->cd(2 * plane + proj + 1);
      gPad->SetLeftMargin(0.16);                                          // room for the y-axis title next to 5-digit labels

      TString gem  = Form("%d%d", plane / 2, plane % 2);                  // 0,1,2,3 -> 00,01,10,11
      TString name = Form("h_GEM%s_%s", gem.Data(), axis[proj]);
      TString sel  = Form("fGEMStrips.fPlane==%d && fGEMStrips.fProj==%d && ", plane, proj) + adcSel;

      // 256 bins, one per strip, centred on strip numbers 0..255
      TH1D* h = new TH1D(name, "", 256, -0.5, 255.5);
      h->Sumw2();                                                         // keep sqrt(N) errors through the scaling
      digtree->Draw("fGEMStrips.fStrip>>" + name, sel, "goff");
      h->Scale(weight * 1e-3);                                            // kHz per strip = counts * I/e/N / 1000, error = sqrt(counts) * I/e/N / 1000
      h->SetTitle(Form("GEM %s, %s hits (%d entries);fGEMStrips.fStrip;Rate per strip (kHz)",
                       gem.Data(), axis[proj], (int)h->GetEntries()));
      h->SetStats(0);
      h->GetYaxis()->SetTitleSize(0.045);
      h->GetYaxis()->SetTitleOffset(1.3);                                 // push the title left of the tick labels
      h->GetYaxis()->CenterTitle();

      // Uncertainty: shaded box per strip spanning rate +- sqrt(counts) * I/e/N / 1000 (kHz)
      TH1D* band = (TH1D*)h->Clone(name + "_band");
      band->SetFillColorAlpha(kAzure + 1, 0.35);
      band->SetLineColor(kAzure + 1);
      band->SetMarkerSize(0);
      band->SetMinimum(0);
      band->Draw("E2");

      // Bin value: marker only, no error bar
      h->SetMarkerColor(kBlue + 2);
      h->SetMarkerStyle(20);
      h->SetMarkerSize(0.45);
      h->Draw("HIST P SAME");

      TLegend* leg = new TLegend(0.60, 0.76, 0.89, 0.89);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->AddEntry(h,    "strip rate", "p");
      leg->AddEntry(band, "stat. uncertainty", "f");
      leg->Draw();
      gPad->RedrawAxis();
    }
  }
  TString out = gSystem->BaseName(fileName);
  if (adcCut > 0) out.ReplaceAll(".root", Form("_adc%g.root", adcCut));   // don't overwrite the plots without a cut
  out.ReplaceAll(".root", "_striprate.png");
  c->SaveAs(out);

  // ---------------------------------------------------------------------------
  // Y strip vs X strip count map per GEM, colour = number of (X, Y) pairs.
  // Every X strip fired in an event is paired with every Y strip fired in the
  // same GEM in that event, so each bin counts that (X, Y) coincidence.
  // ---------------------------------------------------------------------------
  TH2D* h2[16];
  for (int plane = 0; plane < nPlanes; plane++) {
    TString gem = Form("%d%d", plane / 2, plane % 2);
    h2[plane] = new TH2D(Form("h_GEM%s_YvsX", gem.Data()),
                         Form("GEM %s;X strip;Y strip;Counts", gem.Data()),
                         256, -0.5, 255.5, 256, -0.5, 255.5);
    h2[plane]->SetStats(0);
  }

  // Pull every strip hit out of the tree as flat arrays, tagged with its event number
  digtree->SetEstimate(digtree->Draw("fGEMStrips.fStrip", adcSel, "goff") + 1);  // room for every strip hit
  Long64_t nHits = digtree->Draw("Entry$:fGEMStrips.fPlane:fGEMStrips.fProj:fGEMStrips.fStrip", adcSel, "goff");
  double* vEvt   = digtree->GetVal(0);
  double* vPlane = digtree->GetVal(1);
  double* vProj  = digtree->GetVal(2);
  double* vStrip = digtree->GetVal(3);

  std::vector<int> fired[16][2];                                          // strips fired in the current event
  Long64_t nEvX[16] = {0}, nEvY[16] = {0}, nEvXY[16] = {0};               // events with X strips, Y strips, both
  for (Long64_t i = 0; i <= nHits; i++) {
    // End of an event (or of the data): fill all X-Y pairs, then reset
    if (i == nHits || (i > 0 && vEvt[i] != vEvt[i - 1])) {
      for (int plane = 0; plane < nPlanes; plane++) {
        if (!fired[plane][0].empty()) nEvX[plane]++;
        if (!fired[plane][1].empty()) nEvY[plane]++;
        if (!fired[plane][0].empty() && !fired[plane][1].empty()) nEvXY[plane]++;
        for (int x : fired[plane][0])
          for (int y : fired[plane][1]) h2[plane]->Fill(x, y);
        fired[plane][0].clear();
        fired[plane][1].clear();
      }
      if (i == nHits) break;
    }
    int plane = (int)vPlane[i], proj = (int)vProj[i];
    if (plane < 0 || plane >= nPlanes || proj < 0 || proj > 1) continue;
    fired[plane][proj].push_back((int)vStrip[i]);
  }

  // Only events with both X and Y strips in the same GEM can fill the map
  cout << "Strip hits read = " << nHits << endl;
  for (int plane = 0; plane < nPlanes; plane++)
    cout << Form("GEM %d%d: events with X strips = %lld, with Y strips = %lld, with both = %lld, map entries = %.0f",
                 plane / 2, plane % 2, nEvX[plane], nEvY[plane], nEvXY[plane], h2[plane]->GetEntries()) << endl;

  gStyle->SetPalette(kRainBow);                                          // blue = low, red = high
  gStyle->SetNumberContours(255);
  int nRows = (nPlanes + 1) / 2;
  TCanvas* c2 = new TCanvas("c2", "Y vs X strip counts", 1200, 500 * nRows);
  c2->Divide(2, nRows);
  for (int plane = 0; plane < nPlanes; plane++) {
    c2->cd(plane + 1);
    gPad->SetRightMargin(0.16);                                           // room for the colour scale
    h2[plane]->GetZaxis()->SetTitleOffset(1.3);
    h2[plane]->Draw("COLZ");
  }
  TString out2 = out;
  out2.ReplaceAll("_striprate.png", "_stripcounts_YvsX.png");
  c2->SaveAs(out2);
}
