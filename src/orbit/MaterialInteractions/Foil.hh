#ifndef FOIL_H
#define FOIL_H

//pyORBIT utils
#include "CppPyWrapper.hh"
#include "Bunch.hh"

using namespace std;

/**
 * @brief Track a particle bunch through a rectangular carbon foil.
 *
 * A particle intersects the foil if its horizontal and vertical coordinates at
 * the start of traversal lie within the foil bounds, including the edges.
 * The bounds are in meters and the foil thickness is specified as an areal
 * density in micrograms per square centimeter (µg/cm²).
 *
 * Use traverseFoilFullScatter() to model scattering, energy loss, and particle
 * loss, traverseFoilSimpleScatter() to apply only angular kicks, or
 * traverseFoilCounter() to tally hits without tracking through material.
 * Each traversal adds one hit for every intersecting particle, including any
 * particle subsequently lost. Use getnHits() to read the cumulative count
 * for this foil on the current MPI rank.
 */
class Foil: public OrbitUtils::CppPyWrapper
{
public:

	/**
	 * @brief Construct a carbon foil with zero initial hits and losses.
	 *
	 * @param[in] xmin Inclusive lower horizontal bound in meters.
	 * @param[in] xmax Inclusive upper horizontal bound in meters.
	 * @param[in] ymin Inclusive lower vertical bound in meters.
	 * @param[in] ymax Inclusive upper vertical bound in meters.
	 * @param[in] thick Areal density of the foil in µg/cm².
	 */
	Foil(double xmin, double xmax, double ymin, double ymax, double thick);

	/**
	 * @brief Track the bunch through the foil with the full scattering model.
	 *
	 * The model advances particles in material steps with multiple Coulomb
	 * scattering and ionization energy loss. It also samples discrete nuclear
	 * elastic, nuclear inelastic, and Rutherford scattering events. An inelastic
	 * event or a drop in kinetic energy below 20 MeV removes the particle from
	 * @p bunch and appends it to @p lostbunch with its coordinates at loss.
	 *
	 * Particles that miss the foil drift by its physical length. The synchronous
	 * particle's clock advances by the time to travel that length at its speed.
	 *
	 * @param[in,out] bunch Bunch to track and remove lost particles from.
	 * @param[in,out] lostbunch Separate bunch to which lost particles are appended.
	 */
	void traverseFoilFullScatter(Bunch* bunch, Bunch* lostbunch);

	/**
	 * @brief Apply simplified multiple Coulomb scattering to foil hits.
	 *
	 * The model uses the synchronous particle's momentum and speed to sample
	 * Coulomb scattering along the foil. For each hit, it adds the accumulated
	 * angular kicks to the @c xp and @c yp coordinates. All particles are
	 * retained, and their other coordinates and the synchronous particle's
	 * time are preserved.
	 *
	 * @param[in,out] bunch Bunch whose intersecting particles receive kicks.
	 */
	void traverseFoilSimpleScatter(Bunch* bunch);

	/**
	 * @brief Count particles within the foil bounds without scattering.
	 *
	 * The count depends only on the particles' transverse positions and the
	 * foil bounds. Particle coordinates and synchronous time are preserved.
	 *
	 * @param[in,out] bunch Bunch to compact before counting its live particles.
	 */
	void traverseFoilCounter(Bunch* bunch);

	/**
	 * @brief Read the cumulative number of foil hits on the current MPI rank.
	 *
	 * The counter starts at zero and accumulates across calls to all three
	 * traversal methods. A particle can contribute another hit on a later pass.
	 *
	 * @return Number of hits recorded by this foil since construction.
	 */
	int getnHits() const;


private:

	int checkFoilFlag(double x, double y);

	double getDirection(double* coords, SyncPart* syncpart);

	double getPFactor(double* coords, SyncPart* syncpart);

	double getBeta(double* coords, SyncPart* syncpart);

	double getP(double* coords, SyncPart* syncpart);

	void takeStep(Bunch* bunch, Bunch* lostbunch, double* coords, SyncPart* syncpart, double z, double a, double density, double stepsize, double& zrl, double& rl, int& coll_flag, int ip);

	void loseParticle(Bunch* bunch, Bunch* lostbunch, int ip, int& nLost, int& coll_flag, double& zrl);

	void driftParticle(double* coords, SyncPart* syncpart, double length);

protected:

	int nHits; ///< Cumulative number of foil hits on this MPI rank.
	int nLost; ///< Cumulative number of particles lost in full scattering on this MPI rank.

	double xmin_, ///< Inclusive lower horizontal bound in meters.
	       xmax_, ///< Inclusive upper horizontal bound in meters.
	       ymin_, ///< Inclusive lower vertical bound in meters.
	       ymax_, ///< Inclusive upper vertical bound in meters.
	       thick_; ///< Foil areal density in µg/cm².
	int ma_; ///< Material table index, initialized to carbon (0).
	double length_; ///< Physical foil length in meters, computed during full scattering.

};

//end of FOIL_H ifdef
#endif
