#include "SpaceChargeCalcUnifEllipse2DSliceBySlice.hh"

#include <cmath>
#include <stdexcept>

using unif_ellipse_2d::Deposit;
using unif_ellipse_2d::EllipseStack;

SpaceChargeCalcUnifEllipse2DSliceBySlice::SpaceChargeCalcUnifEllipse2DSliceBySlice(int nEllipses,
                                                                                   int nSlices)
    : CppPyWrapper(NULL), slicing(nSlices), stacks(nSlices, EllipseStack(nEllipses))
{
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::bunchAnalysis(Bunch* bunch)
{
    for (size_t k = 0; k < stacks.size(); ++k)
        stacks[k].clear();
    slicing.reset();
    const unif_ellipse_2d::SourceSummary summary = unif_ellipse_2d::summarizeSources(bunch);
    if (summary.total == 0.)
        return;
    slicing.analyze(bunch, summary);

    const int count = bunch->getSize();
    deposits.resize(count);
    for (int i = 0; i < count; ++i)
        deposits[i] = slicing.deposit(bunch->z(i));
    std::vector<double> totals;
    try
    {
        unif_ellipse_2d::fit(bunch, deposits, stacks, totals, true);
    }
    catch (...)
    {
        slicing.reset();
        throw;
    }
    for (size_t k = 0; k < stacks.size(); ++k)
        stacks[k].scaleCharge(1. / slicing.binLength);
}

double SpaceChargeCalcUnifEllipse2DSliceBySlice::getLineDensity(double z) const
{
    const Deposit d = slicing.deposit(z);
    double density = 0.;
    for (int j = 0; j < 2; ++j)
        if (d.frac[j] != 0.)
            density += d.frac[j] * stacks[d.slice[j]].totalCharge();
    return density;
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::calculateField(double x, double y, double z,
                                                              double& ex, double& ey) const
{
    ex = ey = 0.;
    const Deposit d = slicing.deposit(z);
    for (int j = 0; j < 2; ++j)
    {
        if (d.frac[j] == 0.)
            continue;
        const EllipseStack& s = stacks[d.slice[j]];
        double fx, fy;
        s.calculateField(x - s.xCenter, y - s.yCenter, fx, fy);
        ex += d.frac[j] * fx;
        ey += d.frac[j] * fy;
    }
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::trackBunch(Bunch* bunch, double length)
{
    if (!std::isfinite(length))
        throw std::invalid_argument("length must be finite");
    const double beta = bunch->getSyncPart()->getBeta();
    const double gamma = bunch->getSyncPart()->getGamma();
    if (!std::isfinite(beta) || beta <= 0. || !std::isfinite(gamma))
        throw std::invalid_argument(
            "the synchronous particle must have positive finite kinetic energy");
    bunchAnalysis(bunch);
    const double factor =
        2. * length * bunch->getClassicalRadius() / (beta * beta * gamma * gamma * gamma);
    for (int i = 0, n = bunch->getSize(); i < n; ++i)
    {
        double ex, ey;
        calculateField(bunch->x(i), bunch->y(i), bunch->z(i), ex, ey);
        bunch->xp(i) += factor * ex;
        bunch->yp(i) += factor * ey;
    }
}

int SpaceChargeCalcUnifEllipse2DSliceBySlice::getNEllipses() const
{
    return static_cast<int>(stacks[0].shells.size());
}

int SpaceChargeCalcUnifEllipse2DSliceBySlice::getNSlices() const
{
    return slicing.nSlices;
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::getZLimits(double& zMin, double& zMax) const
{
    zMin = slicing.zMin;
    zMax = slicing.zMax;
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::checkSlice(int slice) const
{
    if (slice < 0 || slice >= getNSlices())
        throw std::out_of_range("slice index out of range");
}

double SpaceChargeCalcUnifEllipse2DSliceBySlice::getSliceZ(int slice) const
{
    checkSlice(slice);
    return slicing.getSliceZ(slice);
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::getEllipseParameters(int slice, int index, double& a,
                                                                    double& b, double& q) const
{
    checkSlice(slice);
    if (index < 0 || index >= getNEllipses())
        throw std::out_of_range("ellipse index out of range");
    const unif_ellipse_2d::Shell& e = stacks[slice].shells[index];
    a = e.a;
    b = e.b;
    q = e.q;
}

void SpaceChargeCalcUnifEllipse2DSliceBySlice::getCenter(int slice, double& x, double& y) const
{
    checkSlice(slice);
    x = stacks[slice].xCenter;
    y = stacks[slice].yCenter;
}

double SpaceChargeCalcUnifEllipse2DSliceBySlice::getAngle(int slice) const
{
    checkSlice(slice);
    return stacks[slice].angle;
}
