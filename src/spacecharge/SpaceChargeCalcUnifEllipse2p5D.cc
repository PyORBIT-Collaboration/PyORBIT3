#include "SpaceChargeCalcUnifEllipse2p5D.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "orbit_mpi.hh"
#include "wrap_mpi_comm.hh"

using unif_ellipse_2d::Deposit;
using unif_ellipse_2d::EllipseStack;

SpaceChargeCalcUnifEllipse2p5D::SpaceChargeCalcUnifEllipse2p5D(int nEllipses, int nSlices)
    : CppPyWrapper(NULL), slicing(nSlices), stack(nEllipses), lineDensity(nSlices, 0.)
{
}

void SpaceChargeCalcUnifEllipse2p5D::bunchAnalysis(Bunch* bunch)
{
    stack.clear();
    std::fill(lineDensity.begin(), lineDensity.end(), 0.);
    slicing.reset();
    const unif_ellipse_2d::SourceSummary summary = unif_ellipse_2d::summarizeSources(bunch);
    if (summary.total == 0.)
        return;
    slicing.analyze(bunch, summary);

    const int ns = slicing.nSlices;
    const unif_ellipse_2d::Weights weight(bunch);
    std::vector<double> local(ns, 0.);
    for (int i = 0, n = bunch->getSize(); i < n; ++i)
    {
        const double w = weight(i);
        if (w == 0.)
            continue;
        const Deposit d = slicing.deposit(bunch->z(i));
        local[d.slice[0]] += w * d.frac[0];
        local[d.slice[1]] += w * d.frac[1];
    }
    ORBIT_MPI_Allreduce(local.data(), lineDensity.data(), ns, MPI_DOUBLE, MPI_SUM,
                        bunch->getMPI_Comm_Local()->comm);
    for (int k = 0; k < ns; ++k)
        lineDensity[k] /= slicing.binLength;

    std::vector<EllipseStack> stacks(1, stack);
    std::vector<double> totals;
    try
    {
        unif_ellipse_2d::fit(bunch, std::vector<Deposit>(), stacks, totals, false);
    }
    catch (...)
    {
        std::fill(lineDensity.begin(), lineDensity.end(), 0.);
        slicing.reset();
        throw;
    }
    stack = stacks[0];
    stack.scaleCharge(1. / totals[0]);
}

double SpaceChargeCalcUnifEllipse2p5D::getLineDensity(double z) const
{
    const Deposit d = slicing.deposit(z);
    return d.frac[0] * lineDensity[d.slice[0]] + d.frac[1] * lineDensity[d.slice[1]];
}

void SpaceChargeCalcUnifEllipse2p5D::calculateField(double x, double y, double z, double& ex,
                                                    double& ey) const
{
    ex = ey = 0.;
    const double density = getLineDensity(z);
    if (density == 0.)
        return;
    stack.calculateField(x - stack.xCenter, y - stack.yCenter, ex, ey);
    ex *= density;
    ey *= density;
}

void SpaceChargeCalcUnifEllipse2p5D::trackBunch(Bunch* bunch, double length)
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

int SpaceChargeCalcUnifEllipse2p5D::getNEllipses() const
{
    return static_cast<int>(stack.shells.size());
}

int SpaceChargeCalcUnifEllipse2p5D::getNSlices() const
{
    return slicing.nSlices;
}

void SpaceChargeCalcUnifEllipse2p5D::getZLimits(double& zMin, double& zMax) const
{
    zMin = slicing.zMin;
    zMax = slicing.zMax;
}

void SpaceChargeCalcUnifEllipse2p5D::getEllipseParameters(int index, double& a, double& b,
                                                          double& fraction) const
{
    if (index < 0 || index >= getNEllipses())
        throw std::out_of_range("ellipse index out of range");
    a = stack.shells[index].a;
    b = stack.shells[index].b;
    fraction = stack.shells[index].q;
}

void SpaceChargeCalcUnifEllipse2p5D::getCenter(double& x, double& y) const
{
    x = stack.xCenter;
    y = stack.yCenter;
}

double SpaceChargeCalcUnifEllipse2p5D::getAngle() const
{
    return stack.angle;
}
