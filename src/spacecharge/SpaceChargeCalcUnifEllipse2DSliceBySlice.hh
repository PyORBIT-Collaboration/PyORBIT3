#ifndef SC_SPACECHARGE_CALC_UNIFORM_ELLIPSE_2D_SLICE_BY_SLICE_HH
#define SC_SPACECHARGE_CALC_UNIFORM_ELLIPSE_2D_SLICE_BY_SLICE_HH

#include <vector>

#include "Bunch.hh"
#include "CppPyWrapper.hh"
#include "UnifEllipse2D.hh"

/** Free-space slice-by-slice uniform-ellipse space charge.

    The bunch is divided into nSlices uniform longitudinal slices between the
    extrema of the charged particles, as in SpaceChargeCalcSliceBySlice2D.
    Each slice has its own centroid, orientation and nested uniform ellipses,
    with shell charges in macro-particles per metre. Particles share their
    charge between the two nearest slice centers (cloud in cell) and their
    field is interpolated with the same weights. A slice whose covariance is
    singular uses the covariance of the whole bunch. With nSlices = 1 this
    is SpaceChargeCalcUnifEllipse2p5D with one bin. Only transverse momenta
    are kicked. */
class SpaceChargeCalcUnifEllipse2DSliceBySlice : public OrbitUtils::CppPyWrapper
{

public:
    explicit SpaceChargeCalcUnifEllipse2DSliceBySlice(int nEllipses = 1, int nSlices = 32);

    void trackBunch(Bunch* bunch, double length);

    void bunchAnalysis(Bunch* bunch);

    /** Field at lab coordinates (x, y, z). */
    void calculateField(double x, double y, double z, double& ex, double& ey) const;

    /** Interpolated line density in macro-particles per metre. */
    double getLineDensity(double z) const;

    int getNEllipses() const;

    int getNSlices() const;

    void getZLimits(double& zMin, double& zMax) const;

    /** Longitudinal position of the center of slice. */
    double getSliceZ(int slice) const;

    /** Semi-axes and signed line density of ellipse index in slice. */
    void getEllipseParameters(int slice, int index, double& a, double& b,
                              double& lineDensity) const;

    void getCenter(int slice, double& x, double& y) const;

    double getAngle(int slice) const;

private:
    void checkSlice(int slice) const;

    // Declared first so that it validates nSlices before the vectors are sized.
    unif_ellipse_2d::Slicing slicing;
    std::vector<unif_ellipse_2d::EllipseStack> stacks;
    std::vector<unif_ellipse_2d::Deposit> deposits;
};

#endif
