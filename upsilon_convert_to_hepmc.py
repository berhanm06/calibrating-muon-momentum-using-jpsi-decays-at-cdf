import pyhepmc as hep
import numpy as np

# --- 1. Define your data ---
# Replace this with your actual loop or arrays of four-vectors: [px, py, pz, E]
for i in range(1, 21):
        with open(f"pythia_ups_{i}.txt") as f, open(f"/data/atlas/atlasdata2/hays/berhan/upsilon/imp_ups_{i}.txt", "w") as g:
                const = 0.00211593
                mu_mass = 0.105658
                events_data = []
     
                for line in f:
                        mu_data = []
        
                        # Making a list with all the data in each event (phi, c, cottheta for each muon)
                        for number in line.split():
                                mu_data.append(float(number))
        
                        # px = pTcosphi, py = pTsinphi, pz = pTcottheta, E = sqrt(p^2 + m^2)
                        pT_minus = - const / mu_data[7]
                        px_minus = pT_minus * np.cos(mu_data[6])
                        py_minus = pT_minus * np.sin(mu_data[6])
                        pz_minus = pT_minus * mu_data[8]
                        E_minus = np.sqrt(px_minus**2 + py_minus**2 + pz_minus**2 + mu_mass**2)
        
                        pT_plus =  const / mu_data[2]
                        px_plus = pT_plus * np.cos(mu_data[1])
                        py_plus = pT_plus * np.sin(mu_data[1])
                        pz_plus = pT_plus * mu_data[3]
                        E_plus = np.sqrt(px_plus**2 + py_plus**2 + pz_plus**2 + mu_mass**2)

                        # Passing on impact parameters into a new file we will use later
                        g.write(f"{mu_data[0]} {mu_data[4]} {mu_data[5]} {mu_data[9]}\n")

                        # 4-momentum conservation (px, py, pz, E)
                        mu_minus = [px_minus, py_minus, pz_minus, E_minus]
                        mu_plus = [px_plus, py_plus, pz_plus, E_plus]
                        upsilon = [mu_minus[i] + mu_plus[i] for i in range(len(mu_minus))]
        
                        events_data.append({"upsilon": upsilon, "mu_plus": mu_plus, "mu_minus": mu_minus})

        # --- 2. Write out to HepMC format ---
        # This opens a clean HepMC3 ASCII output file context
        with hep.open(f"/data/atlas/atlasdata2/hays/berhan/upsilon/upsilon_decay_events_{i}.dat", "w", format = "hepmc2") as f:
	        for i, data in enumerate(events_data):

		        # Instantiate a container for the event
		        evt = hep.GenEvent()
		        evt.event_number = i + 1

		        # Create a decay vertex (defaults to 0,0,0,0 space-time coordinate)
		        vertex = hep.GenVertex()

		        # Define particles: hep.GenParticle(four_vector, pid, status)
		        # PDG IDs: upsilon = 553, mu- = 13, mu+ = -13
		        # Status codes: 2 = decayed/intermediate, 1 = final-state stable
		        p_upsilon     = hep.GenParticle(data["upsilon"], pid=553, status=2)
		        p_mu_plus  = hep.GenParticle(data["mu_plus"], pid=-13, status=1)
		        p_mu_minus = hep.GenParticle(data["mu_minus"], pid=13, status=1)
		
		        # Define the topology (Incoming vs Outgoing particles)
		        vertex.add_particle_in(p_upsilon)
		        vertex.add_particle_out(p_mu_plus)
		        vertex.add_particle_out(p_mu_minus)
		
		        # Adding the vertex implicitly hooks all connected particles into the event structure
		        evt.add_vertex(vertex)

		        # Write to file
		        f.write(evt)
