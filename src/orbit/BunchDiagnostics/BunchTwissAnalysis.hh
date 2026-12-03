#ifndef BUNCH_TWISS_ANALYSIS_H
#define BUNCH_TWISS_ANALYSIS_H

//pyORBIT utils
#include "CppPyWrapper.hh"

#include "Bunch.hh"

#include <vector>


/**
 * @brief Compute bunch moments, RMS emittances, and Twiss parameters from a 6D beam distribution.
 *
 * Call analyzeBunch() before reading beam statistics, or computeBunchMoments()
 * to also compute transverse position moments. Coordinate indices 0 through 5
 * denote \f$(x,x',y,y',z,\Delta E)\f$; plane indices 0, 1, and 2 denote the
 * horizontal, vertical, and longitudinal planes, respectively. Effective quantities
 * include transverse dispersion; betatron quantities subtract its contribution.
 */

class BunchTwissAnalysis: public OrbitUtils::CppPyWrapper
{
	public:

		/** @brief Construct an empty bunch analysis. */
		BunchTwissAnalysis();

		/** @brief Destroy the analysis and its stored moments. */
		virtual ~BunchTwissAnalysis();

		/**
		 * @brief Compute the first and second moments of the bunch's six-dimensional phase-space distribution.
		 *
		 * Coordinate indices 0 through 5 correspond to \f$(x,x',y,y',z,\Delta E)\f$.
		 * Each particle contributes its `macrosize` attribute as its weight, or one
		 * if the attribute is absent. For nonzero total weight, getAverage() gives
		 * the weighted coordinate mean and getCorrelation() gives the weighted
		 * covariance, both normalized by the total weight. getGlobalCount() gives
		 * the number of analyzed macroparticles and getGlobalMacrosize() their
		 * total weight. Each call replaces these statistics and refreshes the
		 * synchronous-particle parameters used by the emittance and dispersion getters.
		 *
		 * @param[in,out] bunch Bunch to analyze. Compression removes particles marked
		 *     for deletion and can change particle indices.
		 * @pre All ranks in the bunch's MPI communicator must participate.
		 */
		void analyzeBunch(Bunch* bunch);

		/**
		 * @brief Return the covariance of two phase-space coordinates.
		 *
		 * \f$\langle (x-\langle x\rangle)(y-\langle y\rangle)\rangle
		 * = \langle x y\rangle - \langle x\rangle\langle y\rangle\f$
		 *
		 * @param ic First coordinate index (0 through 5), denoted by x in the formula.
		 * @param jc Second coordinate index (0 through 5), denoted by y in the formula.
		 * @return The weighted covariance, or zero if either index is out of range.
		 */
		double getCorrelation(int ic, int jc) const;

		/** @brief Return the weighted bunch centroid for coordinate @p ic (0 through 5). */
		double getAverage(int ic) const;

		/** @brief Return the number of analyzed macroparticles across all bunch ranks. */
		int getGlobalCount() const;

		/** @brief Return the sum of particle weights across all bunch ranks. */
		double getGlobalMacrosize() const;

		/** @brief Return the projected RMS emittance in plane @p ic (0, 1, or 2). */
		double getEffectiveEmittance(int ic) const;

		/** @brief Return the projected Twiss alpha in plane @p ic (0, 1, or 2). */
		double getEffectiveAlpha(int ic) const;

		/** @brief Return the projected Twiss beta in plane @p ic (0, 1, or 2). */
		double getEffectiveBeta(int ic) const;

		/** @brief Return the projected Twiss gamma in plane @p ic (0, 1, or 2). */
		double getEffectiveGamma(int ic) const;

		/** @brief Return the betatron RMS emittance for @p ic = 0 or 1, or longitudinal RMS emittance for 2. */
		double getEmittance(int ic) const;

		/** @brief Return the betatron emittance scaled by relativistic \f$\beta\gamma\f$
		 *         for @p ic = 0 or 1, or the unscaled longitudinal emittance for 2. */
		double getEmittanceNormalized(int ic) const;

		/** @brief Return the betatron Twiss alpha for @p ic = 0 or 1, or longitudinal Twiss alpha for 2. */
		double getAlpha(int ic) const;

		/** @brief Return the betatron Twiss beta for @p ic = 0 or 1, or longitudinal Twiss beta for 2. */
		double getBeta(int ic) const;

		/** @brief Return the betatron Twiss gamma for @p ic = 0 or 1, or longitudinal Twiss gamma for 2. */
		double getGamma(int ic) const;

		/** @brief Return the dispersion in the horizontal (@p ic = 0) or vertical (@p ic = 1) plane. */
		double getDispersion(int ic) const;

		/** @brief Return the dispersion slope in the horizontal (@p ic = 0) or vertical (@p ic = 1) plane. */
		double getDispersionDerivative(int ic) const;

		/**
		 * @brief Refresh the Twiss analysis and store the transverse position moments.
		 *
		 * Retrieve each moment with getBunchMoment(i, j), where i is the horizontal
		 * exponent and j the vertical exponent. The zeroth moment is 1. The first
		 * moments are the unscaled centroids of the selected horizontal coordinate
		 * \f$X\f$ and the vertical position \f$y\f$. For total degree two and above,
		 * the stored moment is
		 * \f[
		 *   M_{ij} = \left\langle
		 *     \left(\frac{X-\langle X\rangle}{s_x}\right)^i
		 *     \left(\frac{y-\langle y\rangle}{s_y}\right)^j
		 *   \right\rangle .
		 * \f]
		 * Averages use each particle's `macrosize` attribute as its weight, or unit
		 * weights if the attribute is absent.
		 *
		 * @param[in,out] bunch Bunch to analyze. The analysis compresses the bunch;
		 *     all ranks in its MPI communicator must participate.
		 * @param[in] order Nonnegative upper bound on the total degree \f$i+j\f$, inclusive.
		 * @param[in] dispersionflag If positive, use \f$X=x-D_x\Delta E/(E_0\beta_0^2)\f$,
		 *     where \f$D_x\f$ is the horizontal dispersion, \f$\Delta E\f$ is the particle's
		 *     energy deviation, and \f$E_0,\beta_0\f$ are the synchronous particle's total
		 *     energy and relative speed. Otherwise use \f$X=x\f$.
		 * @param[in] emitnormflag If positive, use \f$s_q=\sqrt{\beta_q\epsilon_q}\f$
		 *     in each plane \f$q=x,y\f$; otherwise use \f$s_q=\sqrt{\beta_q}\f$.
		 *     Here \f$\beta_q\f$ is the betatron Twiss beta and \f$\epsilon_q\f$
		 *     is the geometric betatron emittance in that plane.
		 */
		void computeBunchMoments(Bunch* bunch, int order, int dispersionflag, int emitnormflag);

		/** @brief Return the moment from computeBunchMoments() with horizontal exponent @p i
		 *         and vertical exponent @p j, or zero if that moment was not computed. */
		double getBunchMoment(int i, int j) const;

	private:

		/** Number of points accounted */
		int count;

		/** total macrosize accounted */
		double total_macrosize;

		/** array with average values for 6D coordinates */
		double avg_arr[6] = {};

		/** array with correlations between 6D coordinates.
		    It is a packed 1D array 6*6 = 36.
				To reach i,j = 0-5 coerrelation use [i+6*j]
		    It is excessive because <x*y> = <y*x> etc.*/
		double corr_arr[36] = {};

		/** Contiguous XY moments, indexed by j * (_order + 1) + i. */
		std::vector<double> momentXY;

		/** order for the moments **/
		int _order;

		/** bunch parameters */
		double bunch_momentum;
		double bunch_gamma;
		double bunch_beta;
	    double bunch_kinenergy;
		double bunch_mass;

};

#endif
//endif for BUNCH_TWISS_ANALYSIS_H
