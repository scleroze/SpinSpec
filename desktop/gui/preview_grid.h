#pragma once

#include <algorithm>
#include <cmath>

namespace sspreview {

// Keep this limit consistent with ssp_read.c's 2M nodes and default
// 100 Hz guard per side. Reserve a few nodes for rounding.
inline bool fits(double lo, double hi, double step)
{
    if (!std::isfinite(lo) || !std::isfinite(hi) ||
        !std::isfinite(step) || hi<=lo || lo<0 || step<=0)
        return false;
    const double intervals=std::ceil((hi-lo)/step);
    if (!std::isfinite(intervals) || intervals<1)
        return false;
    const double actualStep=(hi-lo)/intervals;
    if (actualStep<=0 || lo+actualStep==lo || hi-actualStep==hi)
        return false;
    const double nodes=intervals+2*std::ceil(100.0/actualStep)+3;
    return std::isfinite(nodes) && nodes<=1999980;
}

enum class Quality { Invalid, Fine, Coarse, Overview };

struct Grid {
    Quality quality=Quality::Invalid;
    double step=0;
};

inline Grid choose(double lo, double hi, double fwhm)
{
    if (!std::isfinite(lo) || !std::isfinite(hi) || lo<0 || hi<=lo ||
        !std::isfinite(fwhm) || fwhm<=0)
        return {};
    // The renderer's single-line gridding bound is 100*(step/FWHM)^2
    // percent. Aim for <=0.04%, keeping the previous <=1% detail
    // resolution as a fallback instead of unnecessarily forcing overview.
    const double fine=std::min(0.01,fwhm/50.0);
    if (fits(lo,hi,fine))
        return {Quality::Fine,fine};
    const double coarse=std::min(0.01,fwhm/10.0);
    if (fits(lo,hi,coarse))
        return {Quality::Coarse,coarse};
    const double overview=(hi-lo)/8192.0;
    if (!std::isfinite(overview) || overview<=0 ||
        lo+overview==lo || hi-overview==hi)
        return {};
    return {Quality::Overview,overview};
}

} // namespace sspreview
