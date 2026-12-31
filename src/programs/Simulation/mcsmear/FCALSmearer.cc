#include "FCALSmearer.h"
#include "aa_sim2data.h"
#include <TRandom2.h>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <map>

//-----------
// fcal_config_t  (constructor)
//-----------
fcal_config_t::fcal_config_t(const std::shared_ptr<const JEvent>& event, const DFCALGeometry *fcalGeom, mcsmear_config_t *in_config) 
{
	// default values
	FCAL_PHOT_STAT_COEF     = 0.0; // 0.05;
	FCAL_BLOCK_THRESHOLD    = 0.0; // 20.0*k_MeV;
	FCAL_TSIGMA             = 0.0; // 400 ps 
	FCAL_STEP_AHEAD         = 0;
	event->GetJApplication()->SetDefaultParameter("FCAL:MC_STEP_AHEAD", FCAL_STEP_AHEAD, "early pulse ahead of large lead glass pulses, 0 = off, 1 = energy kept by shower energy, 2 = energy kept by one factor");
	std::cout << "early glass pulse " << (FCAL_STEP_AHEAD ? "on" : "off") << ", mode " << FCAL_STEP_AHEAD << std::endl;
	FCAL_PED_RMS            = 0.0; // 3.0
	FCAL_MC_ESCALE          = 0.0; // 1.54
	FCAL_ADC_ASCALE         = 0.0; // 2.7E-4 
	FCAL_INTEGRAL_PEAK      = 0.0; // 5.7
	FCAL_THRESHOLD          = 0.0; // 108
	FCAL_THRESHOLD_SCALING  = 0.0; // (110/108)
	FCAL_ENERGY_WIDTH_FLOOR = 0.0; // 0.03
	FCAL_ENERGY_RANGE       = 8.0; // 8 GeV for E_{e^-} = 12GeV

	FCAL_TIME_A = 0.0;   // 5.550
  	FCAL_TIME_B = 0.0;   // 0.5
  	FCAL_TIME_C = 0.0;   // 4.2722e+04
  	FCAL_TIME_D = 0.0;   // -4.32
  	FCAL_TIME_E = 0.0;   // 0.014
	
    FCAL_ADD_LIGHTGUIDE_HITS = in_config->FCAL_ADD_LIGHTGUIDE_HITS;
    FCAL_LIGHTGUIDE_SCALE_FACTOR = in_config->FCAL_LIGHTGUIDE_SCALE_FACTOR;

	// Get values from CCDB
	cout << "Get PHOTON_BEAM/endpoint_energy from CCDB ..." << endl;
	map<string, float> beam_parms;
	if (DEvent::GetCalib(event, "PHOTON_BEAM/endpoint_energy", beam_parms)) {
	  jerr << "Problem loading PHOTON_BEAM/endpoint_energy from CCDB!" << endl;
	} else {
	  double endpoint_energy = beam_parms["PHOTON_BEAM_ENDPOINT_ENERGY"];
	  if (endpoint_energy > 12) FCAL_ENERGY_RANGE = 8. / 12. * endpoint_energy;
	}
	
	cout << "Get FCAL/fcal_mc_timing_parms parameters from CCDB..." << endl;
        map<string, double> fcaltimingparms;
        if(DEvent::GetCalib(event, "FCAL/fcal_mc_timing_parms", fcaltimingparms)) {
          jerr << "Problem loading FCAL/fcal_mc_timing_parms from CCDB!" << endl;
        } else {
        FCAL_TIME_A   = fcaltimingparms["FCAL_TIME_A"];
        FCAL_TIME_B   = fcaltimingparms["FCAL_TIME_B"];
        FCAL_TIME_C   = fcaltimingparms["FCAL_TIME_C"];
        FCAL_TIME_D   = fcaltimingparms["FCAL_TIME_D"];
        FCAL_TIME_E   = fcaltimingparms["FCAL_TIME_E"];
        }
	
	cout << "Get FCAL/fcal_parms parameters from CCDB..." << endl;
	map<string, double> fcalparms;
	if(DEvent::GetCalib(event, "FCAL/fcal_parms", fcalparms)) { 
	  jerr << "Problem loading FCAL/fcal_parms from CCDB!" << endl;
	} else {
	  FCAL_PHOT_STAT_COEF   = fcalparms["FCAL_PHOT_STAT_COEF"]; 
	  FCAL_BLOCK_THRESHOLD  = fcalparms["FCAL_BLOCK_THRESHOLD"];
	}
	
	cout<<"get FCAL/gains from calibDB"<<endl;
    vector <double> FCAL_GAINS_TEMP;
    if(DEvent::GetCalib(event, "FCAL/gains", FCAL_GAINS_TEMP)) {
    	jerr << "Problem loading FCAL/gains from CCDB!" << endl;
    } else {
    	for (unsigned int i = 0; i < FCAL_GAINS_TEMP.size(); i++) {
       		FCAL_GAINS.push_back(FCAL_GAINS_TEMP.at(i));
    	}
    }
     
   cout<<"get FCAL/pedestals from calibDB"<<endl;
   vector <double> FCAL_PEDS_TEMP;
   if(DEvent::GetCalib(event, "FCAL/pedestals", FCAL_PEDS_TEMP)) {
      jerr << "Problem loading FCAL/pedestals from CCDB!" << endl;
   } else {
       for (unsigned int i = 0; i < FCAL_PEDS_TEMP.size(); i++) {
         FCAL_PEDS.push_back(FCAL_PEDS_TEMP.at(i));
      }
   }
   
   cout<<"get FCAL/MC/pedestal_rms from calibDB"<<endl;
   double FCAL_PED_RMS_TEMP;
   if(DEvent::GetCalib(event, "FCAL/MC/pedestal_rms", FCAL_PED_RMS_TEMP)) {
      jerr << "Problem loading FCAL/MC/pedestal_rms from CCDB!" << endl;
   } else {
      FCAL_PED_RMS = FCAL_PED_RMS_TEMP;
   }
	
   cout<<"get FCAL/MC/integral_peak_ratio from calibDB"<<endl;
   double FCAL_INT_PEAK_TEMP;
   if(DEvent::GetCalib(event, "FCAL/MC/integral_peak_ratio", FCAL_INT_PEAK_TEMP)) {
      jerr << "Problem loading FCAL/MC/integral_peak_ratio from CCDB!" << endl;
   } else {
      FCAL_INTEGRAL_PEAK = FCAL_INT_PEAK_TEMP;
   }
   
   cout<<"get FCAL/MC/threshold from calibDB"<<endl;
   double FCAL_THRESHOLD_TEMP;
   if(DEvent::GetCalib(event, "FCAL/MC/threshold", FCAL_THRESHOLD_TEMP)) {
      jerr << "Problem loading FCAL/MC/threshold from CCDB!" << endl;
   } else {
      FCAL_THRESHOLD = FCAL_THRESHOLD_TEMP;
   }
   
   cout<<"get FCAL/MC/threhsold_scaling from calibDB"<<endl;
   double FCAL_THRESHOLD_SCALING_TEMP;
   if(DEvent::GetCalib(event, "FCAL/MC/threshold_scaling", FCAL_THRESHOLD_SCALING_TEMP)) {
       jerr << "Problem loading FCAL/MC/threshold_scaling from CCDB!" << endl;
   } else {
       FCAL_THRESHOLD_SCALING = FCAL_THRESHOLD_SCALING_TEMP;
   }

   cout<<"get FCAL/MC/mc_escale from calibDB"<<endl;
   double FCAL_MC_ESCALE_TEMP;
   if(DEvent::GetCalib(event, "FCAL/MC/mc_escale", FCAL_MC_ESCALE_TEMP)) {
        jerr << "Problem loading FCAL/MC/mc_escale from CCDB!" << endl;
   } else {
        FCAL_MC_ESCALE = FCAL_MC_ESCALE_TEMP;
   }

    cout<<"get FCAL/MC/energy_width_floor from calibDB"<<endl;
    double FCAL_ENERGY_WIDTH_FLOOR_TEMP;
    if(DEvent::GetCalib(event, "FCAL/MC/energy_width_floor", FCAL_ENERGY_WIDTH_FLOOR_TEMP)) {
        jerr << "Problem loading FCAL/MC/energy_width_floor from CCDB!" << endl;
    } else {
        FCAL_ENERGY_WIDTH_FLOOR = FCAL_ENERGY_WIDTH_FLOOR_TEMP;
    }

    cout<<"get FCAL/digi_scales parameters from calibDB"<<endl;
    map<string, double> fcaldigiscales;
    if(DEvent::GetCalib(event, "FCAL/MC/digi_scales", fcaldigiscales)) {
    	jerr << "Problem loading FCAL/MC/digi_scales from CCDB!" << endl;
    } else {
        FCAL_ADC_ASCALE = fcaldigiscales["FCAL_ADC_ASCALE"];
    }

    cout<<"get FCAL/mc_timing_smear parameters from calibDB"<<endl;
    map<string, double> fcalmctimingsmear;
    if(DEvent::GetCalib(event, "FCAL/mc_timing_smear", fcalmctimingsmear)) {
    	jerr << "Problem loading FCAL/mc_timing_smear from CCDB!" << endl;
    } else {
        FCAL_TSIGMA = fcalmctimingsmear["FCAL_TSIGMA"];
    }

	// allow for setting this value on the command line - presumably
	// the user will set it to some non-zero value
	// this should override the CCDB setting
	if(FCAL_LIGHTGUIDE_SCALE_FACTOR < 0.) {  
		cout<<"get FCAL/fcal_lightguide_scale_factor parameters from calibDB"<<endl;
		map<string, double> fcallightguidescale;
		if(DEvent::GetCalib(event, "FCAL/fcal_lightguide_scale_factor", fcallightguidescale)) {
			jerr << "Problem loading FCAL/fcal_lightguide_scale_factor from CCDB!" << endl;
		} else {
			FCAL_LIGHTGUIDE_SCALE_FACTOR = fcallightguidescale["factor"];
		}
	}

    // initialize 2D matrix of efficiencies, indexed by (row,column)
    vector< vector<double > > new_block_efficiencies(DFCALGeometry::kBlocksTall, 
						     vector<double>(DFCALGeometry::kBlocksWide));
    block_efficiencies = new_block_efficiencies;
    
    // load efficiencies from CCDB and fill 
    vector<double> raw_table;

    if(DEvent::GetCalib(event, "FCAL/block_mc_efficiency", raw_table)) {
      jerr << "Problem loading FCAL/block_mc_efficiency from CCDB!" << endl;
    } else {
      int num_channels=fcalGeom->numChannels();
      for (int channel=0; channel < num_channels; channel++) {
	int row = fcalGeom->row(channel);
	int col = fcalGeom->column(channel);
	block_efficiencies[row][col] = raw_table[channel];
      }
    }


    //   7/27/2020 A.S.  Exclude run-by-run determined bad channels listed in the /FCAL/block_quality table for PrimEx runs, 
    //                     to make simulation consistent with reconstruction
    //   Channels efficiency (FCAL/block_mc_efficiency) can be applied after excluding bad channels
   

    int primex_run = 0;

    if (DEvent::GetCalib(event, "/PHOTON_BEAM/pair_spectrometer/experiment", primex_run))
      jerr << "Problem loading /PHOTON_BEAM/pair_spectrometer/experment/run from CCDB!" << endl;


    if(primex_run == 1){
      
      vector< double > raw_block_qualities;    // we should change this to an int?
      
      int BAD_CH = 1;
      
      
      if (DEvent::GetCalib(event, "/FCAL/block_quality", raw_block_qualities))
	jout << "/FCAL/block_quality not used for this run" << endl;
      else {
	
	for (int channel=0; channel < static_cast<int>(raw_block_qualities.size()); channel++) {
	  int row = fcalGeom->row(channel);
	  int col = fcalGeom->column(channel);
	  // Exclude bad channels
	  if(raw_block_qualities[channel] == BAD_CH)
	    block_efficiencies[row][col] = -1.;  
	}
	
      }
    } 
                  
}
	
// Random numbers of the added pulses. A generator of its own, so that every other smeared quantity keeps its random numbers;
// seeded from the state of gDRandom at the start of the event, which is stored with the event.
static TRandom2 FCALExtraPulseRandom(UInt_t salt) {
  UInt_t a, b, c;
  gDRandom.GetSeeds(a, b, c);
  return TRandom2((a ^ (b*2654435761u) ^ (c*40503u) ^ salt) | 1u);
}

//-----------
// FCALStepAhead
//-----------
// A small step ahead of a large pulse is recorded as a pulse of its own. Share, time before the pulse (ns) and fraction of its
// energy (16, 50, 84% points) by the energy of the pulse, measured on real data of 2025-01. Returns false when there is no step.
static bool FCALStepAhead(double E, TRandom2 &rnd, double &dt, double &fraction) {
  static const int n = 5;
  static const double Emin[n] = {0.2, 0.3, 0.6, 1., 2.};
  static const double share[n] = {0.190, 0.249, 0.127, 0.011, 0.};
  static const double time[n][3] = {{-9.3, -8.5, -7.7}, {-10.3, -9.4, -8.5}, {-11.1, -10.2, -9.4}, {-11.4, -10.6, -9.5}, {0., 0., 0.}};
  static const double frac[n][3] = {{0.099, 0.122, 0.152}, {0.065, 0.096, 0.121}, {0.041, 0.052, 0.075}, {0.032, 0.042, 0.056}, {0., 0., 0.}};
  int i = n - 1;
  while (i >= 0 && E < Emin[i]) i--;
  if (i < 0 || rnd.Rndm() >= share[i]) return false;
  double u = rnd.Gaus(), v = rnd.Gaus();
  dt = time[i][1] + u*(u < 0 ? time[i][1] - time[i][0] : time[i][2] - time[i][1]);
  fraction = frac[i][1] + v*(v < 0 ? frac[i][1] - frac[i][0] : frac[i][2] - frac[i][1]);
  return fraction > 0;
}

//-----------
// FCALStepScale
//-----------
// The gains and the energy curve of the real blocks were set with the early pulse inside the shower, so pulse and early pulse
// together must keep the shower energy. Energy that the early pulses add to a shower, by shower energy, from simulation with and
// without them (wave 2, idea 02): 1.37, 0.71, 0.36, 0.27% at 0.72, 1.42, 2.8, 5.6 GeV. Shower energy = largest 5x5 sum around the block.
static double FCALStepScale(const std::map<long, double> &e, long key) {
  static const int n = 4;
  static const double x[n] = {0.72, 1.42, 2.8, 5.6}, g[n] = {0.0137, 0.0071, 0.0036, 0.0027};
  long r = key/1000, c = key%1000; double S = 0;
  for (long a = -2; a <= 2; a++) for (long b = -2; b <= 2; b++) {
    if (r+a < 0 || c+b < 0 || !e.count((r+a)*1000 + c+b)) continue;
    double s = 0;
    for (long d = -2; d <= 2; d++) for (long f = -2; f <= 2; f++) {
      if (r+a+d < 0 || c+b+f < 0) continue;
      std::map<long, double>::const_iterator it = e.find((r+a+d)*1000 + c+b+f);
      if (it != e.end()) s += it->second;
    }
    S = std::max(S, s);
  }
  if (S <= x[0]) return 1./(1. + g[0]);
  if (S >= x[n-1]) return 1./(1. + g[n-1]);
  int i = 0;
  while (S > x[i+1]) i++;
  return 1./(1. + g[i] + (g[i+1] - g[i])*log(S/x[i])/log(x[i+1]/x[i]));
}

//-----------
// SmearEvent
//-----------
void FCALSmearer::SmearEvent(hddm_s::HDDM *record)
{

   /// Smear the FCAL hits using the nominal resolution of the individual blocks.
   /// The way this works is a little funny and warrants a little explanation.
   /// The information coming from hdgeant is truth information indexed by 
   /// row and column, but containing energy deposited and time. The mcsmear
   /// program will copy the truth information from the fcalTruthHit element
   /// to a new fcalHit element, smearing the values with the appropriate detector
   /// resolution.
   ///
   /// To access the "truth" values in DANA, get the DFCALHit objects using the
   /// "TRUTH" tag.

   //if (!fcalGeom)
   //   fcalGeom = new DFCALGeometry();

   hddm_s::FcalBlockList blocks = record->getFcalBlocks();
   hddm_s::FcalBlockList::iterator iter;
   // All-AI AA-D-207: factor per block from the simulated energies of the event (lead glass only, not the insert)
   std::map<long, double> aaFactor, aaE;
   const bool step_on = fcal_config->FCAL_STEP_AHEAD != 0;
   TRandom2 extra = FCALExtraPulseRandom(0x5E72u);
   if (aa_s2d::on() || step_on) {
      for (iter = blocks.begin(); iter != blocks.end(); ++iter) {
         int row = iter->getRow(), column = iter->getColumn();
         if (!fcalGeom->isBlockActive(row, column) || !(row < DFCALGeometry::kBlocksTall && column < DFCALGeometry::kBlocksWide)) continue;
         hddm_s::FcalTruthHitList thits = iter->getFcalTruthHits();
         for (hddm_s::FcalTruthHitList::iterator titer = thits.begin(); titer != thits.end(); ++titer) {
            double E = titer->getE();
            if (fcal_config->FCAL_ADD_LIGHTGUIDE_HITS) {
               hddm_s::FcalTruthLightGuideList lghits = titer->getFcalTruthLightGuides();
               for (hddm_s::FcalTruthLightGuideList::iterator lgiter = lghits.begin(); lgiter != lghits.end(); lgiter++) E += lgiter->getDE() * fcal_config->FCAL_LIGHTGUIDE_SCALE_FACTOR;
            }
            aaE[row * 1000L + column] += E * fcal_config->FCAL_MC_ESCALE;
         }
      }
      if (aa_s2d::on()) aa_s2d::factors(aaE, aa_s2d::fcal(), aaFactor);
   }
   for (iter = blocks.begin(); iter != blocks.end(); ++iter) {
      iter->deleteFcalHits();
      hddm_s::FcalTruthHitList thits = iter->getFcalTruthHits();
      hddm_s::FcalTruthHitList::iterator titer;
      for (titer = thits.begin(); titer != thits.end(); ++titer) {
	int row=iter->getRow();
	int column=iter->getColumn();

         // Simulation simulates a grid of blocks for simplicity. 
         // Do not bother smearing inactive blocks. They will be
         // discarded in DEventSourceHDDM.cc while being read in
         // anyway.
         if (!fcalGeom->isBlockActive(row, column))
            continue;

	 double E = titer->getE();
	 double Ethreshold=fcal_config->FCAL_BLOCK_THRESHOLD;
	 double sigEfloor=fcal_config->FCAL_ENERGY_WIDTH_FLOOR;
	 double sigEstat=fcal_config->FCAL_PHOT_STAT_COEF;
	 double Erange = fcal_config->FCAL_ENERGY_RANGE;
 	 double adcCounts = 0;
	        
	 if (row<DFCALGeometry::kBlocksTall&&column<DFCALGeometry::kBlocksWide){
	   // correct simulation efficiencies 
	   if (config->APPLY_EFFICIENCY_CORRECTIONS
	       && !gDRandom.DecideToAcceptHit(fcal_config->GetEfficiencyCorrectionFactor(row, column))) {
	     continue;
	   }
	 
	   // Get gain constant per block	      
	   int channelnum = fcalGeom->channel(row, column); 
	   double FCAL_gain = fcal_config->FCAL_GAINS.at(channelnum);      
	   double pedestal_rms = fcal_config->FCAL_PED_RMS;
	   double integral_peak = fcal_config->FCAL_INTEGRAL_PEAK;
	   double MeV_FADC = fcal_config->FCAL_ADC_ASCALE;
	   double pedestal = fcal_config->FCAL_PEDS.at(channelnum);
	   double threshold = fcal_config->FCAL_THRESHOLD;
	   double threshold_scaling = fcal_config->FCAL_THRESHOLD_SCALING;
	   Ethreshold=FCAL_gain*integral_peak*MeV_FADC*(threshold*threshold_scaling - pedestal+gDRandom.SampleGaussian(pedestal_rms));
	   Erange *= FCAL_gain;
	   
	   if(fcal_config->FCAL_ADD_LIGHTGUIDE_HITS) {
	     hddm_s::FcalTruthLightGuideList lghits = titer->getFcalTruthLightGuides();
	     hddm_s::FcalTruthLightGuideList::iterator lgiter;
	     for (lgiter = lghits.begin(); lgiter != lghits.end(); lgiter++) {
             E += lgiter->getDE() * fcal_config->FCAL_LIGHTGUIDE_SCALE_FACTOR;
	     }
	   }
	   // Apply constant scale factor to MC energy. 06/22/2016 A. Subedi
	   E *= fcal_config->FCAL_MC_ESCALE;
	   if (aa_s2d::on()) { std::map<long, double>::iterator aaIt = aaFactor.find(row * 1000L + column); if (aaIt != aaFactor.end()) E *= aaIt->second; }
	   adcCounts += E/(FCAL_gain*integral_peak*MeV_FADC);
	 }
	 else { // deal with insert
	   sigEfloor=fcal_config->INSERT_ENERGY_WIDTH_FLOOR;
	   sigEstat=fcal_config->INSERT_PHOT_STAT_COEF;
	 }
         
         double t = titer->getT(); 

         if(config->SMEAR_HITS) {
	   // Smear the timing and energy of the hit
	double tSigma = 0.;
    	if(fcal_config->FCAL_NEW_TIME_SMEAR){
      	  tSigma = fcal_config->FCAL_TIME_A/pow(adcCounts,fcal_config->FCAL_TIME_B)
         + fcal_config->FCAL_TIME_C*pow(adcCounts,fcal_config->FCAL_TIME_D) + fcal_config->FCAL_TIME_E;
    	}
    	else {
      	  tSigma = fcal_config->FCAL_TSIGMA;
    	}
    	t += gDRandom.SampleGaussian(tSigma);   
	   
	   // Energy width has stochastic and floor terms
	   double sigma = sqrt( pow(sigEstat,2)/titer->getE() 
			     + pow(sigEfloor,2));
	   E *= (1.0 + gDRandom.SampleGaussian(sigma));
	 }
	 	 
	 if (aa_s2d::on() && row < DFCALGeometry::kBlocksTall && column < DFCALGeometry::kBlocksWide) t += aa_s2d::tshift(aa_s2d::fcal(), E);
	 if (step_on && config->SMEAR_HITS && row < DFCALGeometry::kBlocksTall && column < DFCALGeometry::kBlocksWide) {
	   // 1: scale by the shower energy, for the energy tables as they are. 2: one number, the form in which the tables of
	   // idea w3-07 were set again (run w2-05).
	   E *= fcal_config->FCAL_STEP_AHEAD == 2 ? 1/1.0065 : FCALStepScale(aaE, row * 1000L + column);
	   double dt_step, f_step;
	   if (FCALStepAhead(E, extra, dt_step, f_step)) {
	     hddm_s::FcalHitList step = iter->addFcalHits();
	     step().setE(E*f_step);
	     step().setT(t + dt_step);
	   }
	 }
	 if (E > Erange)
	   E = Erange;
         
	 // Apply a single block threshold and energy range 
         // Scale threshold by gains
	 // Scale range by gains
	 if (E >= Ethreshold){
	   hddm_s::FcalHitList hits = iter->addFcalHits();
	   hits().setE(E);
	   hits().setT(t);
	 }
      }
      

      if (config->DROP_TRUTH_HITS)
         iter->deleteFcalTruthHits();
   }
   if (config->DROP_TRUTH_HITS) {
      hddm_s::ForwardEMcalList fcals = record->getForwardEMcals();
      if (fcals.size() > 0)
         fcals().deleteFcalTruthShowers();
   }
}
