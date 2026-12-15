#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <vector>

// Automatic display windows only. All SSP records remain unchanged.
// Nearby overlapping nominal multiplets share a frequency band, not
// necessarily an observer group or a magnetically equivalent set.
namespace ssgroupwindow {

struct Range {
    double lo = std::numeric_limits<double>::infinity();
    double hi = -std::numeric_limits<double>::infinity();

    bool valid() const { return std::isfinite(lo) && std::isfinite(hi) && hi >= lo; }
    void include(double f) {
        lo = std::min(lo,f);
        hi = std::max(hi,f);
    }
    void include(const Range &r) {
        if (r.valid()) {
            include(r.lo);
            include(r.hi);
        }
    }
};

// frexp exponents of finite positive binary64 values.
constexpr int minExponent = -1073;
constexpr int maxExponent = 1024;
constexpr int bucketCount = maxExponent-minExponent+1;
constexpr double relativeStrength = 1e-4;

class Bands {
    struct Band {
        Range nominal;
        double strongest = 0;
        std::array<Range,bucketCount> bins{};
    };
    std::vector<Band> bands;
    std::vector<double> boundaries;
    std::vector<std::size_t> membership;

public:
    // radii: half the sum of absolute J couplings for each spin.
    Bands(const std::vector<double> &refs,const std::vector<double> &radii)
    {
        if (refs.empty() || refs.size()!=radii.size())
            return;
        std::vector<std::size_t> order(refs.size());
        std::iota(order.begin(),order.end(),std::size_t(0));
        std::vector<Range> nominal(refs.size());
        for (std::size_t i=0;i<refs.size();++i) {
            nominal[i].lo=std::max(0.0,refs[i]-radii[i]);
            nominal[i].hi=refs[i]+radii[i];
            if (!nominal[i].valid())
                return;
        }
        std::sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b) {
            return nominal[a].lo<nominal[b].lo;
        });
        membership.resize(refs.size());
        bands.reserve(refs.size());
        for (std::size_t i:order) {
            if (bands.empty() || nominal[i].lo>bands.back().nominal.hi)
                bands.emplace_back();
            bands.back().nominal.include(nominal[i]);
            membership[i]=bands.size()-1;
        }
        for (std::size_t i=1;i<bands.size();++i) {
            const double a=bands[i-1].nominal.hi;
            const double b=bands[i].nominal.lo;
            boundaries.push_back(a+(b-a)/2);
        }
    }

    // Stream alongside the existing SSP maximum-frequency scan.
    // Track extrema in binary strength buckets, without storing lines.
    // Very weak remote transitions must not dominate automatic zoom.
    void add(double frequency,double strength)
    {
        if (bands.empty() || !std::isfinite(frequency) || frequency<0 ||
            !std::isfinite(strength) || strength<=0)
            return;
        const auto i=std::lower_bound(boundaries.begin(),boundaries.end(),frequency)
                     -boundaries.begin();
        auto &b=bands[std::size_t(i)];
        b.strongest=std::max(b.strongest,strength);
        int exponent;
        std::frexp(strength,&exponent);
        if (exponent>=minExponent && exponent<=maxExponent)
            b.bins[std::size_t(exponent-minExponent)].include(frequency);
    }

    Range range(std::size_t spin) const
    {
        if (spin>=membership.size())
            return {};
        const auto &b=bands[membership[spin]];
        const double threshold=b.strongest*relativeStrength;
        int exponent=minExponent;
        if (threshold>0)
            std::frexp(threshold,&exponent);
        Range result;
        // Include the entire threshold bucket conservatively: every
        // transition >= 0.01% of the strongest in this band is included.
        // Some slightly weaker lines may also determine the bounds.
        for (int e=std::max(exponent,minExponent);e<=maxExponent;++e)
            result.include(b.bins[std::size_t(e-minExponent)]);
        return result.valid() ? result : b.nominal;
    }
};

// Keep the multiplet in the central 70% of the plot, with at least
// five linewidths on each side for isolated or closely spaced lines.
inline Range padded(Range r,double fwhm)
{
    if (!r.valid() || !std::isfinite(fwhm) || fwhm<=0)
        return {};
    constexpr double edgeFraction=0.15;
    const double pad=std::max((r.hi-r.lo)*edgeFraction/(1-2*edgeFraction),
                              5*fwhm);
    return {std::max(0.0,r.lo-pad),r.hi+pad};
}

} // namespace ssgroupwindow
