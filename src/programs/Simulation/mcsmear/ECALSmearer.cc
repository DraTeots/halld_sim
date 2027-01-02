
#include <TRandom2.h>
#include "ECALSmearer.h"
#include "DANA/DEvent.h"
#include <fstream>


//-----------
// ecal_config_t  (constructor)
//-----------
ecal_config_t::ecal_config_t(const std::shared_ptr<const JEvent>& event, const DECALGeometry *ecalGeom) {

  // Default Parameters

        ECAL_EN_SCALE  =  1.0962;
 	
	// Measured energy resolution
	ECAL_EN_P0     =  3.08e-2;
	ECAL_EN_P1     =  1.e-2;
	ECAL_EN_P2     =  0.7e-2;	

	// Energy deposition in Geant
	ECAL_EN_GP0     =  1.71216e-2;
	ECAL_EN_GP1     =  1.e-2;
	ECAL_EN_GP2     =  0.0;		
	
	// Time smearing factor
	ECAL_TSIGMA     =  0.4;
	      
	// Single block energy threshold (applied after smearing)
	ECAL_ADC_THRESHOLD = 107;

	// Baseline fluctuation
	PED_SIGMA  = 0;

	ADC_EN_SCALE = 0.5447e-3;

       	INT_OVER_PEAK = 5.18;
	
        // Get values from CCDB

        cout << "Get ECAL/mc_energy parameters from CCDB ..." << endl;
	
	map<string, double> ecalparms;
	
	if(DEvent::GetCalib(event, "ECAL/mc_energy", ecalparms)) { 
	  jerr << "Problem loading ECAL/mc_energy from CCDB!" << endl;
	} else {
	  ECAL_EN_SCALE   = ecalparms["ECAL_EN_SCALE"]; 

	  ECAL_EN_P0    =  ecalparms["ECAL_EN_P0"]; 
	  ECAL_EN_P1    =  ecalparms["ECAL_EN_P1"]; 
	  ECAL_EN_P2    =  ecalparms["ECAL_EN_P2"]; 
	  
	  ECAL_EN_GP0   =  ecalparms["ECAL_EN_GP0"]; 
	  ECAL_EN_GP1   =  ecalparms["ECAL_EN_GP1"]; 
	  ECAL_EN_GP2   =  ecalparms["ECAL_EN_GP2"]; 
        }

	cout << "Get ECAL/mc_time parameters from CCDB ..." << endl;
	map<string, double> ecaltime;
	
	if(DEvent::GetCalib(event, "ECAL/mc_time", ecaltime)) {
	  jerr << "Problem loading ECAL/mc_time from CCDB!" << endl;
	} else {
	  ECAL_TSIGMA = ecaltime["ECAL_TSIGMA"];
	}
	
	cout << "Get ECAL/digi_scales parameters from CCDB ..." << endl;	
	map<string,double> scale_factors;
	
	if (DEvent::GetCalib(event, "/ECAL/digi_scales", scale_factors))
	  jout << "Error loading /ECAL/digi_scales !" << endl;
	if (scale_factors.find("ADC_EN_SCALE") != scale_factors.end())
	  ADC_EN_SCALE = scale_factors["ADC_EN_SCALE"];
	else
	  jerr << "Unable to get ADC_EN_SCALE from /ECAL/digi_scales !" << endl;
	
	cout << "Get ECAL/mc_parms from CCDB ..." << endl;	
	map<string, double> mcparms;

	if(DEvent::GetCalib(event, "ECAL/mc_parms", mcparms)) { 
	  jerr << "Problem loading ECAL/mc_parms from CCDB!" << endl;
	} else {
	  ECAL_ADC_THRESHOLD  = mcparms["THRESHOLD"]; 
	  INT_OVER_PEAK       = mcparms["INTEGRAL_PEAK"]; 
	  PED_SIGMA           = mcparms["PED_SIGMA"]; 
        }       
	
        int max_chan = DECALGeometry::kECALMaxChannels;

	cout << "Get ECAL/gains from CCDB ..." << endl;
	vector<double> ecal_gains_ch;
	
	if (DEvent::GetCalib(event, "/ECAL/gains", ecal_gains_ch)){
	  jout << "DECALHit_factory: Error loading /ECAL/gains !" << endl;
	  for (int ch = 0; ch < max_chan; ch ++) GAINS.push_back(1.);
	}
	else {
	  for (int ch = 0; ch < static_cast<int>(ecal_gains_ch.size()); ch++) {
	    GAINS.push_back(ecal_gains_ch[ch]);
	  }
	}
	
	cout << "Get ECAL/pedestals from CCDB ..." << endl;	
	vector<double> ecal_pedestals_ch;
	
	if (DEvent::GetCalib(event, "/ECAL/pedestals", ecal_pedestals_ch)){
	  jout << "DECALHit_factory: Error loading /ECAL/pedestals !" << endl;
	  for (int ch = 0; ch < max_chan; ch ++) PEDESTALS.push_back(100.);
	}
	else {
	  for (int ch = 0; ch < static_cast<int>(ecal_pedestals_ch.size()); ch++) {
	    PEDESTALS.push_back(ecal_pedestals_ch[ch]);
	  }
	}

	cout << "Get ECAL/bad_block from CCDB ..." << endl;
	vector<double> ecal_bad_blocks_ch;
	
	if (DEvent::GetCalib(event, "/ECAL/bad_block", ecal_bad_blocks_ch)){
	  jout << "DECALHit_factory: Error loading /ECAL/bad_block !" << endl;
	  for (int ch = 0; ch < max_chan; ch ++) BAD_BLOCKS.push_back(0.);
	}
	else {
	  for (int ch = 0; ch < static_cast<int>(ecal_bad_blocks_ch.size()); ch++) {
	    BAD_BLOCKS.push_back(ecal_bad_blocks_ch[ch]);
	  }
	}	

	// Lines of the table: row*60+column, delay (ns), pedestal (counts), energy per count (MeV)
	string block_table = "";
	event->GetJApplication()->SetDefaultParameter("ECAL:MC_BLOCK_TABLE", block_table, "table of the crystal blocks of a real run");
	if (block_table != "") {
	  ifstream table(block_table.c_str());
	  BLOCK_DELAY.assign(max_chan, 0.);
	  BLOCK_PEDESTAL.assign(max_chan, 0.);
	  BLOCK_MEV.assign(max_chan, 0.);
	  int key, lines = 0;
	  double delay, pedestal, mev;
	  vector<bool> seen(max_chan, false);
	  while (table >> key >> delay >> pedestal >> mev) {
	    // The lead glass surrounds 40 x 40 crystals; channel() does not check its arguments
	    int ch = (key >= 0 && key/60 < 40 && key%60 < 40) ? ecalGeom->channel(key/60, key%60) : -1;
	    if (ch < 0 || ch >= max_chan || seen[ch]) {
	      jerr << "ECAL:MC_BLOCK_TABLE " << block_table << ": block " << key << (ch < 0 || ch >= max_chan ? " does not exist" : " is given twice") << endl;
	      exit(-1);
	    }
	    seen[ch] = true;
	    BLOCK_DELAY.at(ch) = delay;
	    BLOCK_PEDESTAL.at(ch) = pedestal;
	    BLOCK_MEV.at(ch) = mev;
	    lines++;
	  }
	  if (lines != 1600) {
	    jerr << "ECAL:MC_BLOCK_TABLE " << block_table << " holds " << lines << " blocks, expected 1600" << endl;
	    exit(-1);
	  }
	  jout << "ECAL:MC_BLOCK_TABLE " << block_table << " read, " << lines << " blocks" << endl;
	}
	// The table serves the clock shift and the readout threshold. This switch takes out the shift alone, for a reconstruction that corrects it in real data
	event->GetJApplication()->SetDefaultParameter("ECAL:MC_CLOCK_SHIFT", CLOCK_SHIFT, "shift of the crystal hit time by its place in the 4 ns sample, 0 = off");
	if (block_table != "") jout << "ECAL:MC_CLOCK_SHIFT " << CLOCK_SHIFT << endl;
	else jout << "ECAL:MC_BLOCK_TABLE not given: no shift by the sampling clock, wider time spread, old readout threshold" << endl;

	// Lines of the table: row*60+column, delay (ns) of the second pulse. Blocks that are not in the table have none.
	string echo_table = "";
	event->GetJApplication()->SetDefaultParameter("ECAL:MC_ECHO_TABLE", echo_table, "delay of the second pulse of the outer crystals");
	if (echo_table != "") {
	  if (BLOCK_MEV.empty()) { jerr << "ECAL:MC_ECHO_TABLE needs ECAL:MC_BLOCK_TABLE" << endl; exit(-1); }
	  ifstream table(echo_table.c_str());
	  ECHO_DELAY.assign(max_chan, 0.);
	  int key, lines = 0;
	  double delay;
	  while (table >> key >> delay) {
	    int ch = (key >= 0 && key/60 < 40 && key%60 < 40) ? ecalGeom->channel(key/60, key%60) : -1;
	    if (ch < 0 || ch >= max_chan || ECHO_DELAY[ch] != 0. || !(delay > 100. && delay < 300.)) {
	      jerr << "ECAL:MC_ECHO_TABLE " << echo_table << ": block " << key << " does not exist, is given twice or has a wrong delay" << endl;
	      exit(-1);
	    }
	    ECHO_DELAY.at(ch) = delay;
	    lines++;
	  }
	  if (lines != 1200) { jerr << "ECAL:MC_ECHO_TABLE " << echo_table << " holds " << lines << " blocks, expected 1200" << endl; exit(-1); }
	  jout << "ECAL:MC_ECHO_TABLE " << echo_table << " read, " << lines << " blocks" << endl;
	}

	// The reconstruction of real data subtracts a fixed pedestal from the pulse integral. The real pedestal of a block differs from it, which
	// adds the same energy to every hit of the block; the gain of the block was set with that energy in it and takes part of it out again.
	// Lines of the table: row*60+column, energy added to a hit (MeV), factor on the sum
	string pedestal_table = "";
	event->GetJApplication()->SetDefaultParameter("ECAL:MC_PEDESTAL_TABLE", pedestal_table, "energy left in the crystal hits by the pedestal of a real run");
	if (pedestal_table != "") {
	  ifstream table(pedestal_table.c_str());
	  BLOCK_ADD.assign(max_chan, 0.);
	  BLOCK_FACTOR.assign(max_chan, 0.);
	  int key, lines = 0;
	  double add, factor;
	  while (table >> key >> add >> factor) {
	    int ch = (key >= 0 && key/60 < 40 && key%60 < 40) ? ecalGeom->channel(key/60, key%60) : -1;
	    if (ch < 0 || ch >= max_chan || BLOCK_FACTOR[ch] != 0. || !(factor > 0.5 && factor < 2.) || !(fabs(add) < 100.)) {
	      jerr << "ECAL:MC_PEDESTAL_TABLE " << pedestal_table << ": block " << key << " does not exist, is given twice or has a wrong value" << endl;
	      exit(-1);
	    }
	    BLOCK_ADD.at(ch) = 1.e-3*add;
	    BLOCK_FACTOR.at(ch) = factor;
	    lines++;
	  }
	  if (lines != 1600) {
	    jerr << "ECAL:MC_PEDESTAL_TABLE " << pedestal_table << " holds " << lines << " blocks, expected 1600" << endl;
	    exit(-1);
	  }
	  jout << "ECAL:MC_PEDESTAL_TABLE " << pedestal_table << " read, " << lines << " blocks" << endl;
	}
	// This switch takes out the pedestal energy alone. The readout threshold keeps the real pedestals of ECAL:MC_BLOCK_TABLE
	event->GetJApplication()->SetDefaultParameter("ECAL:MC_PEDESTAL_SHIFT", PEDESTAL_SHIFT, "energy left in the crystal hits by the pedestals of ECAL:MC_PEDESTAL_TABLE, 0 = off");
	if (pedestal_table != "") jout << "ECAL:MC_PEDESTAL_SHIFT " << PEDESTAL_SHIFT << endl;
	
}



//-----------
// ECALPulseTimeSigma
//-----------
// Time spread (ns) of one crystal pulse by its height above pedestal in ADC counts, measured on real data of 2025-01 from pairs of blocks
// of one shower. clock_apart: with the shift of the sampling clock (below) taken off, for use together with it; else with the shift inside.
// Straight lines in log-log between the points, constant above, at most 1.5 times the first point below. 0.030 is a choice in 0.00 to 0.03.
static double ECALPulseTimeSigma(double counts, bool clock_apart) {
  static const int n = 8;
  static const double x[n] = {14., 25., 44., 80., 141., 257., 455., 1100.};
  static const double y_apart[n] = {0.807, 0.529, 0.330, 0.235, 0.170, 0.110, 0.077, 0.030};
  static const double y_inside[n] = {0.913, 0.611, 0.384, 0.280, 0.225, 0.180, 0.161, 0.160};
  const double *y = clock_apart ? y_apart : y_inside;
  if (counts >= x[n-1]) return y[n-1];
  int i = 0;
  while (i < n-2 && counts > x[i+1]) i++;
  double lx = log(std::max(counts, 1.)/x[i])/log(x[i+1]/x[i]);
  return std::min(y[i]*pow(y[i+1]/y[i], lx), 1.5*y[0]);
}

//-----------
// ECALClockShift
//-----------
// The converter samples a crystal pulse every 4 ns; the time found at half height is shifted (ns) by the place of the pulse between two
// samples. Measured on real data of 2025-01, the same curve in 49 runs and at every height. Points at 0.0625 + 0.125*i ns.
static double ECALClockShift(double phase) {
  static const int n = 32;
  static const double y[n] = {
    0.1545, 0.2045, 0.2383, 0.2546, 0.2571, 0.2529, 0.2338, 0.2107,
    0.1794, 0.1456, 0.1072, 0.0683, 0.0306, -0.0054, -0.0285, -0.0550,
    -0.0813, -0.1088, -0.1382, -0.1611, -0.1830, -0.2019, -0.2145, -0.2234,
    -0.2244, -0.2164, -0.1981, -0.1720, -0.1309, -0.0766, -0.0055, 0.0880};
  double x = (phase/4. - floor(phase/4.))*n - 0.5;
  int i = (int)floor(x);
  double f = x - i;
  return (1. - f)*y[(i + n) % n] + f*y[(i + 1) % n];
}

// Random numbers of a generator of its own, so that every other smeared quantity keeps its random numbers; seeded from the state of
// gDRandom when the crystals are reached: it depends on the draws of the detectors smeared before them.
static TRandom2 ECALEventRandom(UInt_t salt) {
  UInt_t a, b, c;
  gDRandom.GetSeeds(a, b, c);
  return TRandom2((a ^ (b*2654435761u) ^ (c*40503u) ^ salt) | 1u);
}

//-----------
// ECALEcho
//-----------
// A large pulse in the outer crystals comes back about 182 ns later with 2.3% of its energy. Share of pulses with a RECORDED second pulse
// by the energy of the first, measured on real data of 2025-01: the readout threshold is already in it, so the energy is drawn until it
// passes the threshold of the block, and no second decision is taken. Returns the energy, 0 for no second pulse.
static double ECALEcho(double E, double threshold, TRandom2 &rnd) {
  static const int n = 6;
  static const double Emin[n] = {0.6, 1., 1.5, 2., 3., 5.};
  static const double share[n] = {0.17, 0.82, 0.95, 0.68, 0.61, 0.52};
  int i = n - 1;
  while (i >= 0 && E < Emin[i]) i--;
  if (i < 0 || rnd.Rndm() >= share[i]) return 0.;
  for (int k = 0; k < 1000; k++) {
    double e = E*rnd.Gaus(0.0227, 0.0045);
    if (e > threshold) return e;
  }
  return threshold;
}

//-----------
// SmearEvent
//-----------
void ECALSmearer::SmearEvent(hddm_s::HDDM *record){

  // Place of the event in the 4 ns clock: even, one number for all blocks
  double event_phase = 4.*ECALEventRandom(0xC10Cu).Rndm();
  TRandom2 echo_random = ECALEventRandom(0xEC47u);

  hddm_s::EcalBlockList blocks = record->getEcalBlocks();   
  hddm_s::EcalBlockList::iterator iter;
  for (iter = blocks.begin(); iter != blocks.end(); ++iter) {
    iter->deleteEcalHits();
    hddm_s::EcalTruthHitList thits = iter->getEcalTruthHits();   
    hddm_s::EcalTruthHitList::iterator titer;
    for (titer = thits.begin(); titer != thits.end(); ++titer) {
      
      // A.S.  new calibration of the ECAL
      double E = titer->getE();
      double t = titer->getT();

      int column=iter->getColumn();
      int row=iter->getRow();
      
      int chan = ecalGeom->channel(row, column);

      double en_scale_cor = ecal_config->ECAL_EN_SCALE;
      
      E *= en_scale_cor;
      
      if(config->SMEAR_HITS) {
	
	// Expected detector resolution
	double de_e_expect  =   pow(ecal_config->ECAL_EN_P0/sqrt(E),2) + 
	  pow(ecal_config->ECAL_EN_P1/E,2) + ecal_config->ECAL_EN_P2*ecal_config->ECAL_EN_P2; 
	
	// Subtract intrinsic Geant resolution
	double de_e_geant   =   pow(ecal_config->ECAL_EN_GP0/sqrt(E),2) + pow(ecal_config->ECAL_EN_GP1/E,2);
	
	double sig_res = 0;
	
	if((de_e_expect - de_e_geant) > 0)
	  sig_res      =   sqrt(de_e_expect - de_e_geant);
	
	if(sig_res > 0) 
	  E *= (1. + gDRandom.SampleGaussian(sig_res));
	
	// Time spread by the height of the pulse, in counts of the real block when the block table is given (as in the readout threshold below)
	double GeV_per_count = !ecal_config->BLOCK_MEV.empty() ? 1.e-3*ecal_config->BLOCK_MEV.at(chan) : ecal_config->ADC_EN_SCALE*ecal_config->INT_OVER_PEAK*en_scale_cor*ecal_config->GAINS.at(chan);
	double tsigma = (GeV_per_count > 0) ? ECALPulseTimeSigma(E/GeV_per_count, !ecal_config->BLOCK_DELAY.empty()) : ecal_config->ECAL_TSIGMA;
	double shift = (ecal_config->BLOCK_DELAY.empty() || !ecal_config->CLOCK_SHIFT) ? 0. : ECALClockShift(t + ecal_config->BLOCK_DELAY.at(chan) + event_phase);
	t += gDRandom.SampleGaussian(tsigma) + shift;
      }
      
      
      // A.S.  Calculate energy threshold
      int bad_block           =   ecal_config->BAD_BLOCKS.at(chan);
      double adc_threshold    =   ecal_config->ECAL_ADC_THRESHOLD;
      double pedestal         =   ecal_config->PEDESTALS.at(chan);
      double pedestal_sigma   =   ecal_config->PED_SIGMA;
      double gain             =   ecal_config->GAINS.at(chan);
      double adc_en_scale     =   ecal_config->ADC_EN_SCALE;
      double intOverPeak      =   ecal_config->INT_OVER_PEAK;
      double pedestal_fluct   =   gDRandom.SampleGaussian(pedestal_sigma);
      
      double threshold = adc_en_scale*intOverPeak*en_scale_cor*gain*(adc_threshold - pedestal + pedestal_fluct);
      
      double baseline_shift = adc_threshold - pedestal;

      // The readout records a pulse whose highest sample, pedestal included, reaches 107 whole counts; 107 itself is recorded for half of
      // the pulses. The noise is the scatter between height and energy of real pulses near the threshold.
      if (!ecal_config->BLOCK_MEV.empty()) {
	const double recorded_peak = 107.0, noise = 1.7;
	double fluct = (pedestal_sigma > 0) ? pedestal_fluct/pedestal_sigma*noise : 0.;   // no draw of its own: the other random numbers stay
	threshold = 1.e-3*ecal_config->BLOCK_MEV.at(chan)*(recorded_peak - ecal_config->BLOCK_PEDESTAL.at(chan) - fluct);
      }
      
      if(bad_block > 0) continue;       // Bad block

      // Check the energy threshold. Do not produce hits if the baseline is above the threshold. 
      if ((E > threshold) && (baseline_shift > 0)) {    // Check block threshold and baseline
	hddm_s::EcalHitList hits = iter->addEcalHits();
	// After the readout decision: the pedestal is in the recorded integral, the threshold acts on the pulse itself
	hits().setE(ecal_config->RecordedEnergy(E, chan));
	hits().setT(t);
	if (config->SMEAR_HITS && !ecal_config->ECHO_DELAY.empty() && ecal_config->ECHO_DELAY.at(chan) > 0.) {
	  double e_echo = ECALEcho(E, threshold, echo_random);
	  if (e_echo > 0.) {
	    hddm_s::EcalHitList echo = iter->addEcalHits();
	    echo().setE(ecal_config->RecordedEnergy(e_echo, chan));
	    echo().setT(t + echo_random.Gaus(ecal_config->ECHO_DELAY.at(chan), 1.));
	  }
	}
	
      }
    }
    
    if (config->DROP_TRUTH_HITS)
      iter->deleteEcalTruthHits();
  }
  if (config->DROP_TRUTH_HITS) {
    hddm_s::CrystalEcalList ecals = record->getCrystalEcals();   
    if (ecals.size() > 0)
      ecals().deleteEcalTruthShowers();
  }
  
}
