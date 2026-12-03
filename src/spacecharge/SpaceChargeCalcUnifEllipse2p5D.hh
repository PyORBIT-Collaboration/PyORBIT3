#ifndef SC_SPACECHARGE_CALC_UNIFORM_ELLIPSE_2P5D_HH
#define SC_SPACECHARGE_CALC_UNIFORM_ELLIPSE_2P5D_HH

#include <vector>

#include "Bunch.hh"
#include "CppPyWrapper.hh"
#include "UnifEllipse2D.hh"

/** Free-space 2.5D uniform-ellipse space charge.

    The transverse shape is a set of nested uniform ellipses fitted to the
    whole bunch. Each particle's transverse kick is weighted by the
    longitudinal line density at its z, found on nSlices uniform bins between
    the extrema of the charged particles, as in SpaceChargeCalc2p5D.

    With nSlices = 1 (the default) the line density is the constant
    total/(sqrt(12)*rms(z)) at every z: the 2D uniform-ellipse model.
    Only transverse momenta are kicked. */
class SpaceChargeCalcUnifEllipse2p5D : public OrbitUtils::CppPyWrapper
{

public:
    explicit SpaceChargeCalcUnifEllipse2p5D(int nEllipses = 1, int nSlices = 1);

    void trackBunch(Bunch* bunch, double length);

    void bunchAnalysis(Bunch* bunch);

    /** Field at lab coordinates (x, y, z), including the line density. */
    void calculateField(double x, double y, double z, double& ex, double& ey) const;

    /** Interpolated line density in macro-particles per metre. */
    double getLineDensity(double z) const;

    int getNEllipses() const;

    int getNSlices() const;

    void getZLimits(double& zMin, double& zMax) const;

    /** Semi-axes and the signed fraction of the charge in ellipse index. */
    void getEllipseParameters(int index, double& a, double& b, double& fraction) const;

    void getCenter(double& x, double& y) const;

    double getAngle() const;

private:
    // Declared first so that it validates nSlices before lineDensity is sized.
    unif_ellipse_2d::Slicing slicing;
    unif_ellipse_2d::EllipseStack stack;
    std::vector<double> lineDensity;
};

#endif
