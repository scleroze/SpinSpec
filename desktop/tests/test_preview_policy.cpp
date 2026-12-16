#include "../gui/preview_grid.h"
#include "../gui/resource_estimate.h"
#include <cassert>
#include <cmath>
#include <iostream>
#include <limits>

using sspreview::Quality;

static void check(double lo,double hi,double width,Quality quality,double step)
{
    const auto grid=sspreview::choose(lo,hi,width);
    assert(grid.quality==quality);
    if (quality==Quality::Invalid)
        return;
    assert(std::abs(grid.step-step)<=step*1e-12);
    if (quality==Quality::Fine || quality==Quality::Coarse) {
        assert(sspreview::fits(lo,hi,grid.step));
        const double actual=(hi-lo)/std::ceil((hi-lo)/grid.step);
        const double error=100*std::pow(actual/width,2);
        assert(error <= (quality==Quality::Fine ? 0.04 : 1.0)+1e-12);
    }
}

int main()
{
    check(0,3000,0.5,Quality::Fine,0.01);
    check(0,3000,0.1,Quality::Fine,0.002);
    check(0,5000,0.1,Quality::Coarse,0.01);
    check(0,10,0.002,Quality::Coarse,0.0002);
    check(0,10,0.0001,Quality::Overview,10.0/8192);
    check(51e6,128e6,0.1,Quality::Overview,77e6/8192);
    check(127e6,127e6+50,0.1,Quality::Fine,0.002);
    check(1e15,1e15+1,0.1,Quality::Invalid,0);
    check(-1,10,0.1,Quality::Invalid,0);
    check(10,10,0.1,Quality::Invalid,0);
    check(0,1,0,Quality::Invalid,0);
    check(0,1,std::numeric_limits<double>::infinity(),Quality::Invalid,0);

    // Numerically compare a fractional-node Lorentzian line with its
    // two-node approximation. Error is relative to the line's peak,
    // not pointwise relative error in its far tails.
    const double width=0.1, step=sspreview::choose(0,30,width).step;
    const auto l=[=](double x) { return 1.0/(1+std::pow(2*x/width,2)); };
    for (int j=0;j<=100;++j) {
        const double alpha=j/100.0;
        for (int i=-250;i<=250;++i) {
            const double x=i*step;
            const double exact=l(x-alpha*step);
            const double approximate=(1-alpha)*l(x)+alpha*l(x-step);
            assert(std::abs(exact-approximate)<=0.0004+1e-12);
        }
    }

    using namespace ssestimate;
    const auto budget=estimate(16,0,false).availableRamTarget;
    assert(budget>0);
    assert(memoryDecision(budget,budget,budget)==MemoryDecision::Allow);
    assert(memoryDecision(budget-1,budget,budget)==MemoryDecision::WarnPhysical);
    assert(memoryDecision(budget,budget-1,budget)==MemoryDecision::BlockCommit);
    assert(memoryDecision(0,0,budget)==MemoryDecision::BlockCommit);
    assert(memoryDecision(0,budget*2,budget)==MemoryDecision::WarnPhysical);
    std::cout<<"Preview grid, Lorentzian error and memory policy tests passed\n";
}
