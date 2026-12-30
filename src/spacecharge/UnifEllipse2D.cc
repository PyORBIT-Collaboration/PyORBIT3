#include "UnifEllipse2D.hh"

#include <algorithm>
#include <cfloat>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "orbit_mpi.hh"
#include "wrap_mpi_comm.hh"

namespace unif_ellipse_2d
{

namespace
{
int positiveCount(int n, const char* message) {
    if (n < 1)
        throw std::invalid_argument(message);
    return n;
}
} // namespace

EllipseStack::EllipseStack(int nEllipses)
    : shells(positiveCount(nEllipses, "nEllipses must be positive")), xCenter(0.), yCenter(0.),
      angle(0.), cosAngle(1.), sinAngle(0.) {}

void EllipseStack::clear() {
    std::fill(shells.begin(), shells.end(), Shell());
    xCenter = 0.;
    yCenter = 0.;
    angle = 0.;
    cosAngle = 1.;
    sinAngle = 0.;
}

void EllipseStack::scaleCharge(double factor) {
    for (size_t i = 0; i < shells.size(); ++i)
        shells[i].q *= factor;
}

double EllipseStack::totalCharge() const {
    double sum = 0.;
    for (size_t i = 0; i < shells.size(); ++i)
        sum += shells[i].q;
    return sum;
}

void EllipseStack::calculateField(double x, double y, double& ex, double& ey) const {
    const double u = cosAngle * x + sinAngle * y, v = -sinAngle * x + cosAngle * y;
    double eu = 0., ev = 0.;
    for (size_t i = 0; i < shells.size(); ++i)
    {
        const Shell& e = shells[i];
        if (e.q == 0.)
            continue;
        double aa = e.a, bb = e.b;
        const double ua = u / aa, vb = v / bb;
        const double r2 = ua * ua + vb * vb;
        if (r2 > 1.)
        {
            // Positive confocal root: u^2/(a^2+t)+v^2/(b^2+t)=1.
            // Parzen, physics/0108040, Eqs. (17)-(19), normalized to the
            // -log(r) Green function used by PoissonSolverFFT2D.
            // Plain sqrt rather than hypot: this is the hot loop and
            // beam coordinates cannot overflow the squares.
            const double a2 = aa * aa, b2 = bb * bb;
            const double B = u * u + v * v - a2 - b2;
            const double w = u * u - v * v - a2 + b2;
            const double D = std::sqrt(w * w + 4. * u * u * v * v);
            // Rationalize when B<0 to avoid cancellation near the surface.
            const double C = a2 * b2 * (r2 - 1.);
            const double t = B >= 0. ? 0.5 * (B + D) : 2. * C / (D - B);
            aa = std::sqrt(a2 + t);
            bb = std::sqrt(b2 + t);
        }
        eu += 2. * e.q * (u / aa) / (aa + bb);
        ev += 2. * e.q * (v / bb) / (aa + bb);
    }
    ex = cosAngle * eu - sinAngle * ev;
    ey = sinAngle * eu + cosAngle * ev;
}

Slicing::Slicing(int n)
    : nSlices(positiveCount(n, "nSlices must be positive")), zMin(0.), zMax(0.), dz(0.),
      binLength(0.) {}

void Slicing::reset() {
    zMin = zMax = dz = binLength = 0.;
}

void Slicing::analyze(Bunch* bunch, const SourceSummary& summary) {
    reset();
    if (nSlices == 1)
    {
        // Weighted rms bunch length, centered to avoid cancellation.
        const Weights weight(bunch);
        double local = 0., variance = 0.;
        for (int i = 0, n = bunch->getSize(); i < n; ++i)
        {
            const double z = bunch->z(i) - summary.zMean;
            local += weight(i) * z * z;
        }
        ORBIT_MPI_Allreduce(&local, &variance, 1, MPI_DOUBLE, MPI_SUM,
                            bunch->getMPI_Comm_Local()->comm);
        const double length = std::sqrt(12.0 * variance / summary.total);
        if (!std::isfinite(length) || length <= 0.)
            throw std::invalid_argument("rms bunch length <= 0");
        zMin = summary.zMin;
        zMax = summary.zMax;
        dz = zMax - zMin;
        binLength = length;
        return;
    }
    if (!(summary.zMax > summary.zMin))
        throw std::invalid_argument("the longitudinal extent of the bunch must be positive");
    zMin = summary.zMin;
    zMax = summary.zMax;
    dz = (zMax - zMin) / nSlices;
    binLength = dz;
}

double Slicing::getSliceZ(int index) const {
    return zMin + (index + 0.5) * dz;
}

Deposit Slicing::deposit(double z) const {
    Deposit d;
    d.slice[0] = d.slice[1] = 0;
    d.frac[0] = d.frac[1] = 0.;
    if (!(binLength > 0.))
        return d;
    if (nSlices == 1)
    {
        d.frac[0] = 1.;  // A uniform beam: the same line density at every z.
        return d;
    }
    if (!(z >= zMin && z <= zMax))
        return d;
    const double u = (z - zMin) / dz - 0.5;
    if (u <= 0.)
    {
        d.frac[0] = 1.;
        return d;
    }
    if (u >= nSlices - 1)
    {
        d.slice[0] = d.slice[1] = nSlices - 1;
        d.frac[0] = 1.;
        return d;
    }
    const int i = static_cast<int>(u);
    const double t = u - i;
    d.slice[0] = i;
    d.slice[1] = i + 1;
    d.frac[0] = 1. - t;
    d.frac[1] = t;
    return d;
}

Weights::Weights(Bunch* bunch_) : bunch(bunch_), attribute(NULL) {
    if (bunch->hasParticleAttributes("macrosize"))
        attribute = static_cast<ParticleMacroSize*>(bunch->getParticleAttributes("macrosize"));
}

double Weights::operator()(int i) const {
    return attribute ? attribute->macrosize(i) : bunch->getMacroSize();
}

SourceSummary summarizeSources(Bunch* bunch) {
    bunch->compress();
    const Weights weight(bunch);
    const int count = bunch->getSize();
    auto comm = bunch->getMPI_Comm_Local()->comm;

    // All ranks participate, including empty ranks. Reject invalid source
    // data collectively so no rank can leave its peers inside a reduction.
    const double inf = std::numeric_limits<double>::infinity();
    double sums[3] = {0., 0., 0.}, sumsGlobal[3];
    double extrema[2] = {-inf, -inf}, extremaGlobal[2];
    for (int i = 0; i < count; ++i)
    {
        const double w = weight(i);
        const double z = bunch->z(i);
        if (!std::isfinite(w) || w < 0. || !std::isfinite(bunch->x(i)) ||
            !std::isfinite(bunch->y(i)) || !std::isfinite(z))
        {
            sums[2] = 1.;
            continue;
        }
        if (w == 0.)
            continue;
        sums[0] += w;
        sums[1] += w * z;
        extrema[0] = std::max(extrema[0], -z);
        extrema[1] = std::max(extrema[1], z);
    }
    ORBIT_MPI_Allreduce(sums, sumsGlobal, 3, MPI_DOUBLE, MPI_SUM, comm);
    ORBIT_MPI_Allreduce(extrema, extremaGlobal, 2, MPI_DOUBLE, MPI_MAX, comm);
    if (sumsGlobal[2] != 0.)
        throw std::invalid_argument(
            "source weights must be nonnegative and position coordinates finite");
    if (!std::isfinite(sumsGlobal[0]) || !std::isfinite(sumsGlobal[1]))
        throw std::invalid_argument("non-finite weighted source moments");
    SourceSummary s;
    s.total = sumsGlobal[0];
    s.zMean = s.total > 0. ? sumsGlobal[1] / s.total : 0.;
    s.zMin = s.total > 0. ? -extremaGlobal[0] : 0.;
    s.zMax = s.total > 0. ? extremaGlobal[1] : 0.;
    return s;
}

namespace
{

// Calls f(i, slice, weight) for every positive contribution of particle i.
template <class F>
void forEachSource(Bunch* bunch, const std::vector<Deposit>& deposits, F f) {
    const Weights weight(bunch);
    for (int i = 0, n = bunch->getSize(); i < n; ++i)
    {
        const double w = weight(i);
        if (w == 0.)
            continue;
        if (deposits.empty())
        {
            f(i, 0, w);
            continue;
        }
        const Deposit& d = deposits[i];
        for (int j = 0; j < 2; ++j)
            if (d.frac[j] != 0.)
                f(i, d.slice[j], w * d.frac[j]);
    }
}

bool positiveDefinite(const double* c) {
    const double trace = c[0] + c[2];
    const double det = c[0] * c[2] - c[1] * c[1];
    return std::isfinite(trace) && std::isfinite(det) && trace > 0. &&
           det > 64. * DBL_EPSILON * trace * trace;
}

} // namespace

void fit(Bunch* bunch, const std::vector<Deposit>& deposits, std::vector<EllipseStack>& stacks,
         std::vector<double>& totals, bool fallback) {
    const int ns = static_cast<int>(stacks.size());
    if (ns < 1)
        throw std::logic_error("at least one ellipse stack is required");
    const int ne = static_cast<int>(stacks[0].shells.size());
    bunch->compress();
    if (!deposits.empty() && static_cast<int>(deposits.size()) != bunch->getSize())
        throw std::logic_error("one longitudinal deposit per particle is required");
    auto comm = bunch->getMPI_Comm_Local()->comm;
    for (int k = 0; k < ns; ++k)
        stacks[k].clear();

    // Weighted centroids of each slice, and the sums of squared weights
    // that give the effective number of particles (sum w)^2 / sum w^2.
    std::vector<double> local(4 * ns, 0.), global(4 * ns);
    forEachSource(bunch, deposits, [&](int i, int k, double w) {
        local[4 * k] += w;
        local[4 * k + 1] += w * bunch->x(i);
        local[4 * k + 2] += w * bunch->y(i);
        local[4 * k + 3] += w * w;
    });
    ORBIT_MPI_Allreduce(local.data(), global.data(), 4 * ns, MPI_DOUBLE, MPI_SUM, comm);
    totals.assign(ns, 0.);
    std::vector<double> effectiveCount(ns, 0.);
    double total = 0.;
    for (int k = 0; k < ns; ++k)
    {
        totals[k] = global[4 * k];
        total += totals[k];
        if (totals[k] > 0.)
        {
            stacks[k].xCenter = global[4 * k + 1] / totals[k];
            stacks[k].yCenter = global[4 * k + 2] / totals[k];
            effectiveCount[k] = totals[k] * totals[k] / global[4 * k + 3];
        }
    }
    global.resize(3 * ns);
    local.resize(3 * ns);
    if (total == 0.)
        return;

    // Centered second moments avoid subtracting large centroid-squared terms.
    std::fill(local.begin(), local.end(), 0.);
    forEachSource(bunch, deposits, [&](int i, int k, double w) {
        const double x = bunch->x(i) - stacks[k].xCenter;
        const double y = bunch->y(i) - stacks[k].yCenter;
        local[3 * k] += w * x * x;
        local[3 * k + 1] += w * x * y;
        local[3 * k + 2] += w * y * y;
    });
    ORBIT_MPI_Allreduce(local.data(), global.data(), 3 * ns, MPI_DOUBLE, MPI_SUM, comm);

    // Bunch covariance from the slice moments (law of total covariance).
    double xMean = 0., yMean = 0.;
    for (int k = 0; k < ns; ++k)
    {
        xMean += totals[k] * stacks[k].xCenter / total;
        yMean += totals[k] * stacks[k].yCenter / total;
    }
    double bunchCov[3] = {0., 0., 0.};
    for (int k = 0; k < ns; ++k)
    {
        const double dx = stacks[k].xCenter - xMean, dy = stacks[k].yCenter - yMean;
        bunchCov[0] += (global[3 * k] + totals[k] * dx * dx) / total;
        bunchCov[1] += (global[3 * k + 1] + totals[k] * dx * dy) / total;
        bunchCov[2] += (global[3 * k + 2] + totals[k] * dy * dy) / total;
    }

    // Semi-axes of the rms-equivalent uniform ellipse of each slice.
    std::vector<double> semiA(ns, 0.), semiB(ns, 0.);
    std::vector<char> usesBunchShape(ns, 0);
    for (int k = 0; k < ns; ++k)
    {
        if (totals[k] == 0.)
            continue;
        double* cov = &global[3 * k];
        for (int j = 0; j < 3; ++j)
            cov[j] /= totals[k];
        // A slice dominated by one or two particles has a rank-deficient
        // covariance whose rounding noise can still look positive definite,
        // giving vanishing ellipses and enormous fields.
        const bool degenerate = effectiveCount[k] < 3. || !positiveDefinite(cov) ||
                                cov[0] + cov[2] <= 1e-12 * (bunchCov[0] + bunchCov[2]);
        if (degenerate)
        {
            if (!fallback || !positiveDefinite(bunchCov))
                throw std::invalid_argument(
                    "the transverse position covariance must be positive definite");
            std::copy(bunchCov, bunchCov + 3, cov);
            usesBunchShape[k] = 1;
        }
        EllipseStack& s = stacks[k];
        s.angle = 0.5 * std::atan2(2. * cov[1], cov[0] - cov[2]);
        s.cosAngle = std::cos(s.angle);
        s.sinAngle = std::sin(s.angle);
        const double major = 0.5 * (cov[0] + cov[2] + std::hypot(cov[0] - cov[2], 2. * cov[1]));
        const double minor = (cov[0] * cov[2] - cov[1] * cov[1]) / major;
        semiA[k] = 2. * std::sqrt(major);
        semiB[k] = 2. * std::sqrt(minor);
    }
    if (ne == 1)
    {
        for (int k = 0; k < ns; ++k)
        {
            stacks[k].shells[0].a = semiA[k];
            stacks[k].shells[0].b = semiB[k];
            stacks[k].shells[0].q = totals[k];
        }
        return;
    }

    // Radius in units of the rms-equivalent ellipse of slice k.
    const auto radius = [&](int i, int k) {
        const EllipseStack& s = stacks[k];
        const double x = bunch->x(i) - s.xCenter, y = bunch->y(i) - s.yCenter;
        return std::hypot((s.cosAngle * x + s.sinAngle * y) / semiA[k],
                          (-s.sinAngle * x + s.cosAngle * y) / semiB[k]);
    };
    std::vector<double> maxLocal(ns, 0.), maxRadius(ns);
    forEachSource(bunch, deposits,
                  [&](int i, int k, double) { maxLocal[k] = std::max(maxLocal[k], radius(i, k)); });
    ORBIT_MPI_Allreduce(maxLocal.data(), maxRadius.data(), ns, MPI_DOUBLE, MPI_MAX, comm);
    // A slice using the bunch shape has too few particles to define a radial
    // profile; at least the rms-equivalent ellipse keeps its field bounded.
    for (int k = 0; k < ns; ++k)
        if (usesBunchShape[k] || !(maxRadius[k] > 0.))
            maxRadius[k] = std::max(maxRadius[k], 1.);

    std::vector<double> shellLocal(ns * ne, 0.), shell(ns * ne);
    forEachSource(bunch, deposits, [&](int i, int k, double w) {
        const int bin = std::min(ne - 1, static_cast<int>((radius(i, k) / maxRadius[k]) * ne));
        shellLocal[k * ne + bin] += w;
    });
    ORBIT_MPI_Allreduce(shellLocal.data(), shell.data(), ns * ne, MPI_DOUBLE, MPI_SUM, comm);

    // Shell i spans radii i*dr to (i+1)*dr. Divide by its area
    // (common factors cancel), difference adjacent densities, then multiply
    // by the area of the full ellipse. This telescopes to the slice total.
    for (int k = 0; k < ns; ++k)
    {
        if (totals[k] == 0.)
            continue;
        double* density = &shell[k * ne];
        for (int i = 0; i < ne; ++i)
            density[i] /= (2. * i + 1.);
        for (int i = 0; i < ne; ++i)
        {
            const double scale = maxRadius[k] * (i + 1.) / ne;
            Shell& e = stacks[k].shells[i];
            e.a = semiA[k] * scale;
            e.b = semiB[k] * scale;
            e.q = (density[i] - (i + 1 < ne ? density[i + 1] : 0.)) * (i + 1.) * (i + 1.);
        }
    }
}

} // namespace unif_ellipse_2d
