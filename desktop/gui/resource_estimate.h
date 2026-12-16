#pragma once

#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <functional>

// Resource model for the current exact spin-1/2 block engine.
// Estimates, not guarantees; do not use them as physical approximations.
namespace ssestimate {

constexpr std::uint64_t MiB = UINT64_C(1024)*1024;
constexpr std::uint64_t GiB = MiB*1024;

struct Work {
    std::uint64_t candidates = 0;
    std::uint64_t dimension = 0;
    std::uint64_t largestBlock = 0;
    std::uint64_t engineBytes = 0;
    std::uint64_t sspBytes = 0;
    std::uint64_t runBytes = 0;
    double diagonalWork = 0;
    double observerWork = 0;
};

inline Work work(unsigned n)
{
    Work w;
    if (n < 1 || n > 16)
        return w;

    std::array<std::uint64_t,17> d{};
    d[0] = 1;
    for (unsigned k=1; k<=n; ++k)
        d[k] = d[k-1]*(n-k+1)/k;
    w.dimension = UINT64_C(1)<<n;
    w.largestBlock = *std::max_element(d.begin(),d.end());

    for (unsigned k=0; k<=n; ++k) {
        w.diagonalWork += double(d[k])*d[k]*d[k];
        if (k<n) {
            w.candidates += d[k]*d[k+1];
            w.observerWork += double(d[k])*d[k]*d[k+1];
        }
    }

    // Eigenvectors retained for all sectors, largest sectors first.
    // DSYEVD ('V'): documented workspace 1+6d+2d^2 doubles,
    // 3+5d integers (budget 8 bytes per integer conservatively).
    std::sort(d.begin(),d.begin()+n+1,std::greater<std::uint64_t>());
    std::uint64_t retained = 0;
    for (unsigned k=0; k<=n; ++k) {
        const auto x = d[k];
        retained += 8*x*x+8*x;
        const auto workspace = x>1 ?
            8*(1+6*x+2*x*x)+8*(3+5*x) : 0;
        w.engineBytes = std::max(w.engineBytes,retained+workspace);
    }
    // Two observer tiles and the bounded external sort buffer.
    // Also budget basis/level tables and small allocations.
    const auto buffer = std::min<std::uint64_t>(64*MiB,16*w.candidates);
    w.engineBytes = std::max(w.engineBytes,
        retained+16*128*w.largestBlock+buffer)+64*MiB;

    // One 16-byte record per candidate is a worst-case bound before
    // merging equal energy pairs. Actual files may be much smaller.
    w.sspBytes = 64+16*w.dimension+16*w.candidates;
    w.runBytes = 16*w.candidates;
    return w;
}

enum class MemoryDecision { Allow, WarnPhysical, BlockCommit };

inline MemoryDecision memoryDecision(std::uint64_t physical,
                                     std::uint64_t commit,
                                     std::uint64_t target)
{
    if (commit < target)
        return MemoryDecision::BlockCommit;
    if (physical < target)
        return MemoryDecision::WarnPhysical;
    return MemoryDecision::Allow;
}

struct Estimate {
    Work primary;
    unsigned observerPasses = 0;
    unsigned isotopologues = 0;
    double seconds = 0;
    std::uint64_t availableRamTarget = 0;
    std::uint64_t diskTarget = 0;
};

// 700 s is a provisional four-thread reference for the earlier N=16
// ordinary CLI runs on the development PC (roughly 628--746 s).
// The 45/35/20 split is a heuristic, NOT a measured phase breakdown.
// Model-specific degeneracy, sorting, storage and hardware vary.
inline double secondsFor(const Work &w,unsigned passes)
{
    const Work ref = work(16);
    if (!w.dimension || !passes)
        return 0;
    return 0.02 + 700.0*(
        0.45*w.diagonalWork/ref.diagonalWork +
        passes*(0.35*w.observerWork/ref.observerWork +
                0.20*double(w.candidates)/ref.candidates));
}

inline std::uint64_t previewDiskTarget(unsigned channels)
{
    // Up to 2M output points per CSV; reserve space for text rows
    // and additional filesystem/metadata overhead. Rechecked per preview.
    return (128*std::uint64_t(channels)+512)*MiB;
}

inline Estimate estimate(unsigned n,unsigned groups,bool reducedIsotope)
{
    Estimate e;
    if (n<1 || n>16 || groups>n || (groups && reducedIsotope))
        return e;
    e.primary = work(n);
    e.observerPasses = 1+groups;
    e.isotopologues = reducedIsotope && n>1 ? 2 : 1;
    e.seconds = secondsFor(e.primary,e.observerPasses);
    std::uint64_t outputs = e.observerPasses*e.primary.sspBytes;
    std::uint64_t scratch = e.primary.runBytes;
    std::uint64_t peak = e.primary.engineBytes;
    if (e.isotopologues == 2) {
        const Work reduced = work(n-1);
        e.seconds += secondsFor(reduced,1);
        outputs += reduced.sspBytes;
        scratch = std::max(scratch,reduced.runBytes);
        peak = std::max(peak,reduced.engineBytes);
    }
    // Groups and isotopologues are processed sequentially: no multiple
    // simultaneous eigenvector sets. Include library, GUI and OS headroom.
    e.availableRamTarget = peak+1536*MiB;
    const unsigned csvFiles = groups ? groups+1 : reducedIsotope ? 3 : 2;
    e.diskTarget = outputs+scratch+previewDiskTarget(csvFiles);
    return e;
}

} // namespace ssestimate
