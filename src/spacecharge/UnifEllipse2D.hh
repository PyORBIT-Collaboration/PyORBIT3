#ifndef SC_UNIF_ELLIPSE_2D_HH
#define SC_UNIF_ELLIPSE_2D_HH

// Shared pieces of the free-space uniform-ellipse transverse solvers:
// SpaceChargeCalcUnifEllipse2p5D and SpaceChargeCalcUnifEllipse2DSliceBySlice.
//
// A source is approximated by nested, concentric, coaligned uniform ellipses
// whose axes follow the second moments of the transverse positions. The field
// of each ellipse is analytic: Parzen, physics/0108040, Eqs. (17)-(19).

#include <vector>

#include "Bunch.hh"
#include "ParticleMacroSize.hh"

namespace unif_ellipse_2d
{

struct Shell
{
    double a;
    double b;
    // Signed source strength. Its units are chosen by the caller: the fitter
    // returns macro-particles, which the solvers convert to line densities.
    double q;
    Shell() : a(0.), b(0.), q(0.) {}
};

/** Nested uniform ellipses sharing a center and principal axes. */
class EllipseStack
{
public:
    explicit EllipseStack(int nEllipses = 1);

    /** Removes all charge; the field becomes zero. */
    void clear();

    /** Field in lab axes at (dx, dy) relative to the center, normalized to
        sum(q) * r / r^2 far away (the factor 2 belongs to the kick). */
    void calculateField(double dx, double dy, double& ex, double& ey) const;

    void scaleCharge(double factor);

    double totalCharge() const;

    std::vector<Shell> shells;
    double xCenter;
    double yCenter;
    double angle;
    double cosAngle;
    double sinAngle;
};

/** Longitudinal charge sharing of one particle between at most two slices. */
struct Deposit
{
    int slice[2];
    double frac[2];
};

struct SourceSummary;

/** Longitudinal slices of the charged particles.

    With several slices: uniform slices over [zMin, zMax] with cloud-in-cell
    weights to the two nearest slice centers. Particles in the outer half
    slices belong only to the end slice, so no charge wraps from head to tail.
    Positions outside [zMin, zMax] have zero weight. binLength = dz.

    With one slice: a longitudinally uniform beam of the rms-equivalent
    length binLength = sqrt(12)*rms(z), applied at every z. This is the
    classic 2D model, and is insensitive to outliers in z. */
class Slicing
{
public:
    explicit Slicing(int nSlices = 1);

    /** Collective. Sets the slices for the charged particles; throws
        std::invalid_argument on all ranks if the bunch has no length. */
    void analyze(Bunch* bunch, const SourceSummary& summary);

    /** Forgets the bunch: every deposit becomes zero. */
    void reset();

    Deposit deposit(double z) const;
    double getSliceZ(int index) const;
    int nSlices;
    double zMin;
    double zMax;
    double dz;
    // Length dividing a slice's macro-size to give its line density.
    double binLength;
};

/** Properties of the charged particles needed before slicing. */
struct SourceSummary
{
    double total;
    double zMean;
    double zMin;
    double zMax;
};

/** Macro-size of a particle, from the "macrosize" attribute if present. */
class Weights
{
public:
    explicit Weights(Bunch* bunch);
    double operator()(int i) const;

private:
    Bunch* bunch;
    ParticleMacroSize* attribute;
};

/** Collective. Compresses the bunch, checks that weights are finite and
    nonnegative and positions finite, throwing std::invalid_argument on all
    ranks otherwise. Extrema include only particles with positive weight. */
SourceSummary summarizeSources(Bunch* bunch);

/** Collective. Fits one EllipseStack per slice to the charged particles.

    deposits holds one entry per particle, or is empty to put every particle
    wholly into slice 0. On return, totals[k] is the weighted macro-size of
    slice k and stacks[k] holds shell charges in macro-particles (summing to
    totals[k]). Empty slices are cleared.

    If fallback is true, a slice whose covariance is singular (for instance a
    slice with one or two particles) uses the covariance of the whole bunch.
    Otherwise, or if the bunch covariance is singular too, std::invalid_argument
    is thrown on all ranks. */
void fit(Bunch* bunch, const std::vector<Deposit>& deposits, std::vector<EllipseStack>& stacks,
         std::vector<double>& totals, bool fallback);

} // namespace unif_ellipse_2d

#endif
