#include "MaterialInteractions.hh"
#include "Foil.hh"
#include "SyncPart.hh"
#include "cross_sections.hh"
#include "numrecipes.hh"
#include "OrbitConst.hh"
#include "Random.hh"

#include <iostream>
#include <cmath>
#include <cfloat>
#include <cstdlib>

#include "ParticleInitialCoordinates.hh"

using namespace OrbitUtils;

Foil::Foil(double xmin, double xmax, double ymin, double ymax, double thick): CppPyWrapper(NULL)
{
	xmin_ = xmin;
	xmax_ = xmax;
	ymin_ = ymin;
	ymax_ = ymax;
	thick_ = thick;
	length_ = 0.0;
	ma_ = 0;
	nHits = 0;
	nLost = 0;
}

void Foil::traverseFoilSimpleScatter(Bunch* bunch){

	double BohrRadius=0.52917706e-8;  // hydrogenic Bohr radius in cm
	double hBar = 1.054571817e-27;    // Planck's constant in erg-sec
	double echarge = 4.80320425e-10;  // in esu or statcoulombs
	double nAvogadro = 6.0221408e23;
	double muScatter = 1.35;
	double emass = 9.1093837e-28;
	double pInj0;

	int foil_flag = 0;
	double length = thick_ / (1.0e3 * OrbitUtils::get_rho(ma_));
	double zrl = 0.0;
	double random1 = 0;

    // Momentum in g*cm/sec
	SyncPart* syncPart = bunch->getSyncPart();
	pInj0 = 1.6726e-22 * syncPart->getMass() / OrbitConst::mass_proton *
            syncPart->getBeta() * syncPart->getGamma() * OrbitConst::c;

    // Thomas-Fermi atom radius (cm):

    double TFRadius = muScatter *  BohrRadius * pow(OrbitUtils::get_z(ma_), -0.33333);

    // Minimum scattering angle:

    double thetaScatMin =  hBar / (pInj0 * TFRadius);

    // Theta max as per Jackson (13.102)

    double thetaScatMax = 274.0 * emass * 100.0 * OrbitConst::c /
	(pInj0 * pow(OrbitUtils::get_a(ma_), 0.33333));

    double pv = 1.e2 * pInj0 * syncPart->getBeta() * OrbitConst::c;
    double term = OrbitUtils::get_z(ma_) * echarge * echarge / pv;
    double sigmacoul = 4*OrbitConst::PI * term * term / (thetaScatMin * thetaScatMin);

    // Scattering area per area

    double nscatters = nAvogadro * (OrbitUtils::get_rho(ma_)/1000.0) /
	OrbitUtils::get_a(ma_) * length * sigmacoul;

    // Mean free path

    double lscatter = length/nscatters;
	bunch->compress();
	int nParts = bunch->getSize();
	double** part_coord_arr = bunch->coordArr();

	for(int ip = 0; ip < nParts; ip++){

		foil_flag = checkFoilFlag(part_coord_arr[ip][0], part_coord_arr[ip][2]);

		//If in the foil, tally the hit and start tracking
		if(foil_flag == 1) {
			nHits++;
			zrl = length;  // distance remaining in foil in cm//
			double thetaX = 0.;
			double thetaY = 0.;

			// Generate interaction points until particle exits foil

			while (zrl >= 0.0)
			{
				random1 = Random::ran1();
				zrl += lscatter * log(random1);
				if(zrl < 0.0) break; // exit foil

				// Generate random angles

				random1 = Random::ran1();
				double phi = 2*OrbitConst::PI * random1;
				random1 = Random::ran1();
				double theta = thetaScatMin * sqrt(random1 / (1. - random1));
				if(theta > 2.0 * thetaScatMax) theta = 2.0 * thetaScatMax;
				thetaX += theta * cos(phi);
				thetaY += theta * sin(phi);
				//cout << thetaX <<"\n";
			}
			part_coord_arr[ip][1] += thetaX;
			part_coord_arr[ip][3] += thetaY;
		}
	}

}

void Foil::traverseFoilCounter(Bunch* bunch)
{

    bunch->compress();

    const int nParts = bunch->getSize();
    double** coords = bunch->coordArr();
    int hitsThisPass = 0;

    #pragma omp parallel for reduction(+:hitsThisPass) schedule(static)
    for (int ip =0; ip < nParts; ++ip){
        //coordinate order: x, xp, y, yp, z, dE
        if (checkFoilFlag(coords[ip][0], coords[ip][2]) == 1){
            ++hitsThisPass;
            }
        }

    nHits += hitsThisPass;
}


void Foil::traverseFoilFullScatter(Bunch* bunch, Bunch* lostbunch){

	int j = 1, foil_flag = 0, lastArg, trackit;
	double nAvogadro = 6.022045e23;
	double random, choice, length, dlength, meanfreepath;
	double rl, zrl, stepsize, radlengthfac, directionfac;
	double t, dp_x=0.0, dp_y=0.0, thx = 0.0, thy = 0.0;

	SyncPart* syncPart = bunch->getSyncPart();

	double z = OrbitUtils::get_z(ma_);
	double a = OrbitUtils::get_a(ma_);
	double density = OrbitUtils::get_rho(ma_);
	double b_pN = 14.5 * pow(a, 0.6666667);
	double radlength = OrbitUtils::get_radlength(ma_);

	length = thick_ / (1.0e5 * density);
	length_ = length;
	dlength = length * 1.0e-4;

	bunch->compress();
	double m_size = 0.;
	int nParts = bunch->getSize();
	double** part_coord_arr = bunch->coordArr();

	for(int ip = 0; ip < nParts; ip++){

		int step = 0;
		zrl = length;
		foil_flag = checkFoilFlag(part_coord_arr[ip][0], part_coord_arr[ip][2]);

		// Count each entering particle once, regardless of material steps.
		// Interpreting as one hit per particle not including interaction in the foil
		if(foil_flag == 1) {
			++nHits;
		}

		while(zrl > 0){
			// Track the particle while it remains inside the foil.
			if(foil_flag == 1) {
				directionfac = getDirection(part_coord_arr[ip], syncPart);
				rl = zrl * directionfac;

				double beta = Foil::getBeta(part_coord_arr[ip], syncPart);
				double p = Foil::getP(part_coord_arr[ip], syncPart);
				double theta = 0.0136 / (beta * p) / sqrt(radlengthfac);
				double pfac = Foil::getPFactor(part_coord_arr[ip], syncPart);
				double ecross = OrbitUtils::get_elastic_crosssection((syncPart->getEnergy() + part_coord_arr[ip][5]), ma_);
				double icross = OrbitUtils::get_inelastic_crosssection((syncPart->getEnergy() + part_coord_arr[ip][5]), ma_);

				double rcross = MaterialInteractions::ruthScattJackson(stepsize, z, a, density, beta, 0, pfac, thx, thy);
				double totcross = ecross + icross + rcross;
				meanfreepath = OrbitUtils::get_a(ma_) / ((nAvogadro * 1e3) * density  * (totcross * 1.0e-28));
				stepsize = -meanfreepath * log(Random::ran1());

				if(stepsize > rl){ //Take the step but no nuclear scattering event
					stepsize = rl + dlength;
					Foil::takeStep(bunch, lostbunch, part_coord_arr[ip], syncPart, z, a, density,
								   stepsize, zrl, rl, foil_flag, ip);

				}
				if(stepsize <= rl) { //Take the step and allow nuclear scatter
					Foil::takeStep(bunch, lostbunch, part_coord_arr[ip], syncPart, z, a, density, stepsize, zrl, rl, foil_flag, ip);

					//If it still exists after MCS and energy loss, nuclear scatter
					if(foil_flag==1 && zrl > 0){
						beta = Foil::getBeta(part_coord_arr[ip], syncPart);
						p = Foil::getP(part_coord_arr[ip], syncPart);
						theta = 0.0136 / (beta * p) / sqrt(radlengthfac);
						pfac = Foil::getPFactor(part_coord_arr[ip], syncPart);

						ecross = OrbitUtils::get_elastic_crosssection((syncPart->getEnergy() + part_coord_arr[ip][5]), ma_);
						icross = OrbitUtils::get_inelastic_crosssection((syncPart->getEnergy() + part_coord_arr[ip][5]), ma_);
						rcross = MaterialInteractions::ruthScattJackson(stepsize, z, a, density, beta, 0, pfac, thx, thy);

						totcross = ecross + icross + rcross;

						double e_frac = ecross/totcross;
						double i_frac = icross/totcross;
						double r_frac = rcross/totcross;

						choice = Random::ran1();

						// Nuclear Elastic Scattering
						if((choice >= 0.) && (choice <= e_frac))
						{
							if((syncPart->getEnergy() + part_coord_arr[ip][5]) <= 0.4)
							{
								t=MaterialInteractions::elastic_t(p, a);
							}
							if((syncPart->getEnergy() + part_coord_arr[ip][5]) > 0.4)
							{
								t=-log(Random::ran1())/b_pN;
							}

							MaterialInteractions::momentumKick(t, p, dp_x, dp_y);
							part_coord_arr[ip][1] += dp_x * pfac;
							part_coord_arr[ip][3] += dp_y * pfac;
						}

						// Rutherford Coulomb scattering
						if((choice > e_frac) && (choice <= (1 - i_frac)))
						{
							rcross = MaterialInteractions::ruthScattJackson(stepsize, z, a, density, beta, 1, pfac, thx, thy);

							double xpfac = part_coord_arr[ip][1] / pfac;
							double ypfac = part_coord_arr[ip][3] / pfac;

							double anglex = atan(xpfac) + thx;
							double angley = atan(ypfac) + thy;

							part_coord_arr[ip][1] = tan(anglex) * pfac;
							part_coord_arr[ip][3] = tan(angley) * pfac;
						}

						// Nuclear Inelastic absorption
						if( (choice > (1.-i_frac)) && (choice <= 1.))
						{
							loseParticle(bunch, lostbunch, ip, nLost, foil_flag, zrl);
						}

					}
				}
			}
			else{
				//Drift by the foil
				driftParticle(part_coord_arr[ip], syncPart, length);
				zrl = 0;
			}
		}
	}

	//Update synchronous particle, compress bunch
	bunch->compress();
	double newtime = syncPart->getTime() + length/( syncPart->getBeta()*OrbitConst::c );
	syncPart->setTime(newtime);
}

/**
 * @brief Test whether a transverse position lies within the foil bounds.
 *
 * @param[in] x Horizontal particle coordinate in meters.
 * @param[in] y Vertical particle coordinate in meters.
 * @retval 1 The position lies inside the rectangle or on its boundary.
 * @retval 0 The position lies outside the rectangle.
 */
int Foil::checkFoilFlag(double x, double y){

	double xtemp = x, ytemp = y;
	if((x >= xmin_) && (x <= xmax_) && (y >= ymin_) && (y <= ymax_)){
		return 1;
	}
	else {
		return 0;
	}

}

/**
 * @brief Drift one particle through a field-free length.
 *
 * Updates the transverse positions and longitudinal coordinate using the
 * transverse slopes and the energy offset from the synchronous particle.
 *
 * @param[in,out] arr Particle coordinates in the order (x, xp, y, yp, z, dE).
 * @param[in] syncpart Synchronous particle supplying reference kinematics.
 * @param[in] length Longitudinal drift length in meters.
 */
void Foil::driftParticle(double* arr, SyncPart* syncpart, double length)
{
    double KNL, phifac, dp_p;
    double gamma2i = 1.0 / (syncpart->getGamma() * syncpart->getGamma());
    double dp_p_coeff = 1.0 / (syncpart->getMomentum() * syncpart->getBeta());

    dp_p = arr[5] * dp_p_coeff;
    KNL  = 1.0 / (1.0 + dp_p);
    arr[0] += KNL * length * arr[1];
    arr[2] += KNL * length * arr[3];
    phifac = (arr[1] * arr[1] + arr[3] * arr[3] + dp_p * dp_p * gamma2i) / 2.0;
    phifac = (phifac * KNL - dp_p * gamma2i) * KNL;
    arr[4] -= length * phifac;
}


/**
 * @brief Compute the factor that converts longitudinal distance to path length.
 *
 * @param[in] coords Particle coordinates supplying @c xp, @c yp, and @c dE.
 * @param[in] syncpart Synchronous particle for the momentum normalization.
 * @return The dimensionless factor sqrt(1 + (xp/f)^2 + (yp/f)^2), where f is
 *         the ratio of particle momentum to synchronous momentum.
 */
double Foil::getDirection(double* coords, SyncPart* syncpart){

	double pfac = Foil::getPFactor(coords, syncpart);

	double xpfac = coords[1] / pfac;
	double ypfac = coords[3] / pfac;
	double directionfac = sqrt(1.0 + xpfac * xpfac + ypfac * ypfac);

	return directionfac;

}

/**
 * @brief Compute the ratio of particle momentum to synchronous momentum.
 *
 * @param[in] coords Particle coordinates supplying the kinetic energy offset @c dE.
 * @param[in] syncpart Synchronous particle supplying the mass and reference energy.
 * @return The dimensionless momentum ratio, equal to one plus the fractional
 *         momentum deviation from the synchronous particle.
 */
double Foil::getPFactor(double* coords, SyncPart* syncpart){

	double M = syncpart->getMass();
	double T = syncpart->getEnergy();
	double P_sync = syncpart->energyToMomentum(T);
	double T_part = T + coords[5];
	double E_part = T_part + M;
	double P_part = sqrt(E_part*E_part - M*M);
	double dp = (P_part - P_sync)/P_sync;
	double pfac = 1.0 + dp;

	return pfac;

}

/**
 * @brief Compute the particle's relativistic beta from its kinetic energy.
 *
 * @param[in] coords Particle coordinates supplying the kinetic energy offset @c dE.
 * @param[in] syncpart Synchronous particle supplying the mass and reference energy.
 * @return Particle speed divided by the speed of light.
 */
double Foil::getBeta(double* coords, SyncPart* syncpart){

	double T = syncpart->getEnergy();
	double M = syncpart->getMass();
	double T_part = T + coords[5];
	double E_part = T_part + M;
	double beta = sqrt((E_part*E_part - M * M))/E_part;

	return beta;

}

/**
 * @brief Compute the particle's momentum magnitude from its kinetic energy.
 *
 * @param[in] coords Particle coordinates supplying the kinetic energy offset @c dE.
 * @param[in] syncpart Synchronous particle supplying the mass and reference energy.
 * @return Momentum magnitude in GeV/c.
 */
double Foil::getP(double* coords, SyncPart* syncpart){

	double T = syncpart->getEnergy();
	double M = syncpart->getMass();
	double T_part = T + coords[5];
	double E_part = T_part + M;
	double p_part = sqrt((E_part*E_part - M * M));

	return p_part;

}

/**
 * @brief Advance a particle through one material step in the full model.
 *
 * Applies multiple Coulomb scattering and ionization energy loss. If the
 * kinetic energy falls below 20 MeV, the particle is transferred to the lost
 * bunch. Otherwise, the remaining distances and foil flag are updated from
 * the particle's new direction and position.
 *
 * @param[in,out] bunch Tracked bunch containing the particle.
 * @param[in,out] lostbunch Bunch that receives the particle if it is lost.
 * @param[in,out] coords Particle coordinates at index @p ip in @p bunch.
 * @param[in] syncpart Synchronous particle supplying reference kinematics.
 * @param[in] z Atomic number of the foil material.
 * @param[in] a Atomic weight of the foil material.
 * @param[in] density Mass density of the foil material in kg/m³.
 * @param[in] stepsize Distance traveled along the particle path in meters.
 * @param[in,out] zrl Remaining longitudinal distance to the downstream face in meters.
 * @param[out] rl Remaining distance along the particle path in meters, updated if it survives.
 * @param[out] foil_flag Set to 1 if the particle survives within the transverse
 *                      bounds and 0 otherwise.
 * @param[in] ip Index of the particle in @p bunch.
 */
void Foil::takeStep(Bunch* bunch, Bunch* lostbunch, double* coords, SyncPart* syncpart, double z, double a, double density, double stepsize, double& zrl, double& rl, int& foil_flag, int ip){

	double beta = Foil::getBeta(coords, syncpart);
	double p = Foil::getP(coords, syncpart);
	double pfac = Foil::getPFactor(coords, syncpart);

	MaterialInteractions::mcsJackson(stepsize, z, a, density, beta, pfac, coords[0], coords[2], coords[1], coords[3]);
	double dE = MaterialInteractions::ionEnergyLoss(beta, z, a);
	dE = -dE * density * stepsize; //Factors for units m->cm and MeV->GeV
	coords[5] += dE;

	if((coords[5] + syncpart->getEnergy()) < 0.02){
		Foil::loseParticle(bunch, lostbunch, ip, nLost, foil_flag, zrl);
	}
	else {
		double directionfac = Foil::getDirection(coords, syncpart);
		zrl -= stepsize / directionfac;
		rl = zrl * directionfac;
		foil_flag = checkFoilFlag(coords[0], coords[2]);
	}
}


/**
 * @brief Record the particle in the lost bunch and mark it for removal.
 *
 * Copies the current coordinates and, when present, the particle ID and
 * initial coordinates. Turn information is recorded when the source bunch
 * has both the initial-coordinate and turn-number particle attributes.
 *
 * @param[in,out] bunch Tracked bunch in which the particle is marked as lost.
 * @param[in,out] lostbunch Bunch to which the lost particle is appended.
 * @param[in] ip Index of the lost particle in @p bunch.
 * @param[in,out] nLost Loss counter, incremented by one.
 * @param[out] foil_flag Set to 0 to stop material tracking for this particle.
 * @param[out] zrl Set to -1 to terminate tracking of the lost particle.
 */
void Foil::loseParticle(Bunch* bunch, Bunch* lostbunch, int ip, int& nLost, int& foil_flag, double& zrl){

	double** coords = bunch->coordArr();
	lostbunch->addParticle(coords[ip][0], coords[ip][1], coords[ip][2], coords[ip][3], coords[ip][4], coords[ip][5]);
	int lost_part_ind = lostbunch->getSize() - 1;

	if (bunch->hasParticleAttributes("ParticleIdNumber") > 0) {
		if (lostbunch->hasParticleAttributes("ParticleIdNumber") <= 0) {
			std::map<std::string,double> part_attr_dict;
			lostbunch->addParticleAttributes("ParticleIdNumber",part_attr_dict);
		}
		lostbunch->getParticleAttributes("ParticleIdNumber")->attValue(lost_part_ind, 0) = bunch->getParticleAttributes("ParticleIdNumber")->attValue(ip,0);
	}

	if (bunch->hasParticleAttributes("ParticleInitialCoordinates") > 0) {
		if (lostbunch->hasParticleAttributes("ParticleInitialCoordinates") <= 0) {
			std::map<std::string,double> part_attr_dict;
			lostbunch->addParticleAttributes("ParticleInitialCoordinates",part_attr_dict);
		}
		ParticleInitialCoordinates* partAttr = (ParticleInitialCoordinates*) bunch->getParticleAttributes("ParticleInitialCoordinates");
		ParticleInitialCoordinates* partAttr_lost = (ParticleInitialCoordinates*) lostbunch->getParticleAttributes("ParticleInitialCoordinates");
		for(int j=0; j < 6; ++j){
			partAttr_lost->attValue(lost_part_ind,j) = partAttr->attValue(ip,j);
		}

		if (bunch->hasParticleAttributes("TurnNumber") > 0) {
			if (lostbunch->hasParticleAttributes("TurnNumber") <= 0) {
				std::map<std::string,double> part_attr_dict;
				lostbunch->addParticleAttributes("TurnNumber",part_attr_dict);
			}
			std::string attr_name_str("TurnNumber");
			double turn = 1.0*bunch->getBunchAttributeInt(attr_name_str);
			lostbunch->getParticleAttributes("TurnNumber")->attValue(lostbunch->getSize() - 1, 0) = turn;
		}
	}

	bunch->deleteParticleFast(ip);
	nLost++;
	foil_flag = 0;
	zrl = -1.;

}

int Foil::getnHits() const {
	return nHits;
}
