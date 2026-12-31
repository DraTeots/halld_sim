// Smearing class for compton calorimeter (ECAL)

#ifndef _ECALSMEARER_H_
#define _ECALSMEARER_H_

#include "Smearer.h"

#include <ECAL/DECALGeometry.h>


class ecal_config_t 
{
  public:
  ecal_config_t(const std::shared_ptr<const JEvent>& event, const DECALGeometry *ecalGeom);

	double ECAL_EN_SCALE;
	
	double ECAL_EN_P0;
	double ECAL_EN_P1;
	double ECAL_EN_P2;	
	
	double ECAL_EN_GP0;
	double ECAL_EN_GP1;
	double ECAL_EN_GP2;

	
	// Time smearing factor
	double ECAL_TSIGMA;
	
	// Single block energy threshold (applied after smearing)

        double ADC_EN_SCALE;
        double INT_OVER_PEAK;
        double ECAL_ADC_THRESHOLD;

        vector<double> GAINS; 
        vector<double> PEDESTALS;
        vector<double> BAD_BLOCKS;

        double PED_SIGMA = 0;

	// Crystal blocks of a real run, by channel; empty without the table (parameter ECAL:MC_BLOCK_TABLE)
	vector<double> BLOCK_DELAY;      // cable and channel delay (ns)
	vector<double> BLOCK_PEDESTAL;   // mean pedestal (ADC counts)
	vector<double> BLOCK_MEV;        // energy per count of pulse height (MeV)
	vector<double> ECHO_DELAY;       // delay of the second pulse (ns), 0 = the block has none; empty without ECAL:MC_ECHO_TABLE
	int CLOCK_SHIFT = 1;             // 1 = shift the hit time by its place in the 4 ns sample (needs BLOCK_DELAY)
  
};


class ECALSmearer : public Smearer
{
  public:
        ECALSmearer(const std::shared_ptr<const JEvent>& event, mcsmear_config_t *in_config) : Smearer(event, in_config) {
	  event->GetSingle(ecalGeom);
	  ecal_config = new ecal_config_t(event,ecalGeom);
	}
        ~ECALSmearer() {
		delete ecal_config;
	}
  
	void SmearEvent(hddm_s::HDDM *record);
	
  private:
  	ecal_config_t  *ecal_config;
        const DECALGeometry *ecalGeom;
};


#endif // _ECALSMEARER_H_
