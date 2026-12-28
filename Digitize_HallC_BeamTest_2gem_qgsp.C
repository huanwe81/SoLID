// SoLID tracking simulations: digitize (simulate detector response of) MC raw data
//
// Run with 'analyzer' (not 'root') from the folder containing db_generalinfo.dat,
// db_gemc.dat and db_ratedig.dat. The output is written to that folder too.
//
// Arguments, in order:
//   filename     input simulation file, without ".root"
//   outfile      start of the output name; NULL: use filename -> <filename>_digitized.root
//   backgr_file  background file to mix in (looked up in backgr_dir); NULL: none
//   bgratio      fraction of the full background to add; 0: no background
//   nevents      maximum number of events; set it high (e.g. 1000000000) to read the whole file
//   startevent   where to start; 0: beginning of the file
//   interactive  true: print each event and step through them
//   data_dir     folder containing the input file; default: current directory
// Only used when bgratio > 0:
//   beam_current_uA  beam current in uA
//   bg_thrown        number of electrons thrown to make the background file; required
//   backgr_dir       folder containing the background file
//
// Background events added to each signal event:
//   (electrons in time_window at beam_current_uA) * (entries in backgr_file / bg_thrown) * bgratio
//
// Usage:
//   analyzer -l -b -q 'Digitize_HallC_BeamTest_2gem_qgsp.C("sim", NULL, NULL, 0, 1000000000, 0, false, "/path/to/simulation")'
//   With background:
//   analyzer -l -b -q 'Digitize_HallC_BeamTest_2gem_qgsp.C("sim", NULL, "background.root", 1, 1000000000, 0, false, ".", 60, 1.147625e9, "/path/to/background")'
#include <vector>

R__LOAD_LIBRARY(libsolgem.so)   // load before ROOT reads the TSol... classes below

void Digitize_HallC_BeamTest_2gem_qgsp( const char *filename = NULL,
					const char* outfile = NULL, 
					const char *backgr_file = NULL,
					double bgratio = 0,
      int nevents = 10000, int startevent = 0, bool interactive = false,
      const char *data_dir = ".",   // folder containing the input file
      double beam_current_uA = 60,  // beam current in uA
      double bg_thrown = 0,         // electrons thrown to make the background file
      const char *backgr_dir = "/cache/halla/solid/sim/solid_gemc/SIDIS_He3_JLAB_VERSION_2.5/pass3" )
{
  cout << endl << "** This gets called with 'analyzer' and not 'root' **" << endl;
  cout << "** If you're getting missing symbol errors, this is likely the cause **" << endl << endl;
  if( data_dir == NULL || data_dir[0] == '\0' )
    data_dir = ".";
  const char* name_suffix = "digitized.root"; 
  
  const int mindata = startevent;
  const int maxdata = startevent+nevents;

  const int mark_interval = 100;
  const double e_charge = 1.60217662e-19; //couloumbs
  const double time_window = 275.0e-9; //275 ns
  
  
  // Number of background events to add to each signal event
  int nbacktoadd = 0;
  if( bgratio > 0 ) {
    if( backgr_file == NULL || bg_thrown <= 0 ) {
      cerr << "Error: bgratio > 0 needs backgr_file and bg_thrown" << endl;
      gSystem->Exit(1);
    }
    TFile* fb = TFile::Open(Form("%s/%s", backgr_dir, backgr_file));
    TTree* tb = (fb && !fb->IsZombie()) ? (TTree*)fb->Get("solid_gem") : 0;
    if( !tb || tb->GetEntries() == 0 ) {
      cerr << "Error: no solid_gem events in background file " << backgr_dir << "/" << backgr_file << endl;
      gSystem->Exit(1);
    }
    double electrons = beam_current_uA*1e-6 / e_charge * time_window;
    nbacktoadd = TMath::Nint(electrons * tb->GetEntries() / bg_thrown * bgratio);
    delete fb;
  }


  TRandom3* fileRNG = new TRandom3();
  fileRNG->SetSeed(0);
  
  if(filename == NULL){
    filename = "disrate";
  }

  TSolDBManager* manager = TSolDBManager::GetInstance();
  manager->LoadGeneralInfo("db_generalinfo.dat");
  manager->LoadGeoInfo("db_gemc.dat");

  string fnam = data_dir;
  fnam += "/";
  fnam += filename;
  if( fnam.substr(fnam.length()-5,5) != ".root" )//using root file for the input, for now
    fnam += ".root";
  if( gSystem->AccessPathName(fnam.c_str(),kReadPermission) ) {
    cout << "Error: Can't read input file " << fnam << endl;
    return;
  }
  cout << "Using file " << fnam << endl;

  TSolGEMChamber *ddy;
  TSolSpec *dds;
  TSolSimGEMDigitization *ddd;

  dds = new TSolSpec ("gemc", "SOLiD spectrometer");
  if( dds->Init(TDatime()) )
    return;
    
  for( int i = 0; i < manager->GetNTracker()*manager->GetNSector(); i++ ){
    ddy = new TSolGEMChamber (Form("gem%d", i+1),"GEM chamber");
    ddy->SetApparatus(dds);
    if( ddy->Init(TDatime()) )
      return;
    dds->AddGEM (ddy);
  }

  ddd = new TSolSimGEMDigitization (*dds, "ratedig");
  ddd->SetMapSector(manager->DoMapSector());

  ddd->Print();

  // Signal data file
  TSolROOTFile* f = new TSolROOTFile(fnam.c_str(), 0);
  f->UseNewVersion();
  cout<<fnam.c_str()<<endl;
  cout << "ROOT file name = " << f->GetFileName() << endl;

  int res = f->Open();

  if( res != 1 ){
    cout << "Error " << res << " when opening ROOT file" << endl;
    return;
  }

 
  // Background data, will modify this later
  vector<string> backgr_files;
  // void* dirp = gSystem->OpenDirectory(backgr_dir);
  // if( !dirp ) {
  //   cerr << "Error: Can't open background run directory " << backgr_dir << endl;
  //   return;
  // }
  // cout << "Scanning for background files in " << backgr_dir << " " << flush;
  if (backgr_file != NULL) {
    string fnam = backgr_dir;
    fnam.append("/");
    fnam.append(backgr_file);
    backgr_files.push_back(fnam);
    cout << "Using background file: " << fnam << endl;
  }


  
  // const char* dir_item;
  // while( (dir_item = gSystem->GetDirEntry(dirp)) ) {
  //   if(!strncmp("out.",dir_item,4) && 
  //       !strncmp(".root",dir_item+strlen(dir_item)-5,5) ) {
  //     fnam = backgr_dir;
  //     fnam.append("/");
  //     fnam.append(dir_item);
  //     backgr_files.push_back(fnam);
  //     cout << "." << flush;
  //  }
  // }
  cout << endl << "Found " << backgr_files.size() << " background runs" << endl;
  //  gSystem->FreeDirectory(dirp);

  TSolROOTFile* fback = 0;
  ////////////////////////////////////////////////////////////////

  TSolGEMData *gd, *gb;
  gd = new TSolGEMData();
  gb = new TSolGEMData();

  const char* ofname = Form("%s_%s", (outfile != 0) ? outfile : filename, name_suffix);
  cout << "Writing digitized output to " << ofname << endl;
  ddd->InitTree (*dds, ofname);

  cout << "Digitizing events " << mindata << "-" << maxdata
       << " (nevents = " << maxdata-mindata << ")" << endl;
  cout << "Background ratio = " << 100*bgratio << "% ("
       << nbacktoadd/1e3 << "k bg/signal events)" << endl;

  int ndata = 0, nwritten = 0, c = 0;
  bool success = false; // true once the open background file has given an event

  if( nbacktoadd > 0 ) {
    if( manager->DoMapSector() )
      nbacktoadd /= manager->GetNSector();
  }

  
  while( ndata < maxdata && f->ReadNextEvent() ){
    ndata++;
    if( ndata <= mindata )
      continue;
    if( interactive || ndata % mark_interval == 0 ){
      cout << "Event " << ndata << endl;
    }
    f->GetGEMData(gd);
    bool pass = true;
    for (unsigned int ii=0; ii<f->GetNSignal(); ii++){
      //condition for event selection, basically the EC trigger
      if (f->GetSigECBit(ii) != 1) pass = false;
    }
    //if (!pass) continue;
    //cout<<f->GetSigR(0)<<" "<<f->GetSigECEDep(0)<<" "<<f->GetSigECBit(0)<<endl;
    ddd->SetTreeEvent(*gd,*f,nwritten+1);
    ddd->Digitize(*gd, *dds);
    // Add background events
    int nbackadded = 0;
    while( nbackadded < nbacktoadd ) { 
      if( !fback ) {		       
        int backidx = /*rand()*/ fileRNG->Integer(backgr_files.size()-1) % backgr_files.size();
        fback = new TSolROOTFile(backgr_files[backidx].c_str(), backidx+1);
        fback->UseNewVersion();
        cout<<"using bg file: "<<backgr_files[backidx]<<endl;
        fback->Open();
        success = false;
      }

      if( fback->ReadNextEvent() == 0 ) {
        fback->Close();
        delete fback; fback = 0;
	//        success = false;
        if( success )  // Prevent infinite loop with bad input
          continue;
        cerr << "Error reading background ROOT file " << endl;
        return;
      }
      success = true;
      fback->GetGEMData(gb);

      ddd->AdditiveDigitize(*gb,*dds);
      nbackadded++;
      
    }

    if( ddd->GetEvent()->GetNclust() > 0 ) {
      nwritten++;
      ddd->FillTree(*dds);
    }
    
     if( interactive ) {
      ddd->GetEvent()->Print("all");
      // Enter -1 to quit or # of events to process until next stop
      if( c == 0 )
        cin >> c;
      if( c < 0 )
        break;
      --c;
    }
  }
  
  cout << "Read " << ndata << " events, " << nwritten << " written" << endl;

  ddd->WriteTree();
  ddd->CloseTree();

  if( fback ) fback->Close();
  f->Close();

  delete gb;
  delete gd;

  exit(0);


}












