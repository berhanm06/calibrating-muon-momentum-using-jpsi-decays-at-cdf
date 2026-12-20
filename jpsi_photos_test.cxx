//HepMC header files
#include "HepMC/IO_GenEvent.h"

//PHOTOS header files
#include "Photos/Photos.h"
#include "Photos/PhotosHepMCEvent.h"
#include "Photos/Log.h"

using namespace std;
using namespace Photospp;

// elementary test of HepMC typically executed before
// detector simulation based on http://home.fnal.gov/~mrenna/HCPSS/HCPSShepmc.html
// similar test was performed in Fortran
// we perform it before and after Photos (for the first several events)

void photosrun(int i)
{
        HepMC::IO_GenEvent file("jpsi_decay_events_" + to_string(i) + ".dat",std::ios::in);

        Photos::initialize();
	Photos::iniInfo();
        Photos::setInfraredCutOff(0.001/200);
	
	// Output file
	ofstream outfile("jpsi_photos_decay_events_" + to_string(i) + ".txt");
	
        // Begin event loop. Generate event.
        while(true)
        {
                // Create event
                HepMC::GenEvent *HepMCEvt = new HepMC::GenEvent();
                file.fill_next_event(HepMCEvt);
                if(file.rdstate()) break;

                // Process by photos
                PhotosHepMCEvent evt(HepMCEvt);
                evt.process();

	        for ( HepMC::GenEvent::particle_const_iterator p = HepMCEvt->particles_begin(); p != HepMCEvt->particles_end(); ++p )
	        {
		  if ( ((*p)-> pdg_id() == 13) || ((*p) -> pdg_id() == -13))
		  {
		    HepMC::FourVector m = (*p)->momentum();
		    if (m.py() < 0)
		      outfile << atan2( m.py(), m.px() ) + 2 * 3.1415926535 << " ";
		    else
		      outfile << atan2( m.py(), m.px() ) <<  " ";
		    outfile << (-1 * ((*p) -> pdg_id()) * 0.00211593) / ( 13 * sqrt( pow(m.px(), 2) + pow(m.py(), 2) ) ) << " ";
		    outfile << m.pz() / sqrt(pow(m.px(), 2) + pow(m.py(), 2)) << " ";   
		  }
                }
		outfile << endl;
                //clean up
                delete HepMCEvt;
        }
}

int main()
{
	for(int num = 1; num <= 20; num++)
	photosrun(num);	
}
