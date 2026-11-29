#include "polar_scl/crc_graph.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <random>

using namespace polar_scl;

struct Point
{
    unsigned twice_db;
    unsigned frames;
};

struct Result
{
    unsigned errors{}, rescued{}, harmed{};
};

int main()
{
    constexpr unsigned n=64, a=32, l=8;
    constexpr std::array points{
        Point{2,12000}, Point{3,12000}, Point{4,16000}, Point{5,24000},
        Point{6,40000}, Point{7,80000}, Point{8,160000}, Point{9,320000},
        Point{10,640000}, Point{11,1000000}, Point{12,1000000}};
    constexpr std::array names{"base","basis64","gate_wide","cascade"};
    auto frozen=pw_frozen_pattern(n,a+8);
    CrcGraphRescue plan(frozen);
    std::cout<<"db,seed,method,frames,errors,rescued,harmed,crc_failures\n";
    for(auto [twice_db,frames]:points)
    {
        const double db=twice_db/2.;
        const unsigned seed=76291143+104729*twice_db;
        std::mt19937_64 rng(seed);
        const double variance=n/(2.*a*std::pow(10.,db/10.));
        std::normal_distribution<double> noise(0.,std::sqrt(variance));
        std::array<Result,names.size()> counts{};
        unsigned crc_failures=0;
        std::vector<Bit> payload(a);
        std::vector<double> llrs(n);
        for(unsigned f=0;f<frames;++f)
        {
            for(auto& b:payload) b=static_cast<Bit>(rng()&1u);
            const auto x=encode_payload(payload,frozen).second;
            for(unsigned j=0;j<n;++j)
                llrs[j]=std::clamp(std::round(2*(1.-2.*x[j]+noise(rng))/variance),-127.,127.);
            const auto base=extract_information(subtree_ca_decode(llrs,frozen,l).path.u,frozen);
            const bool wrong=!std::equal(payload.begin(),payload.end(),base.begin());
            counts[0].errors+=wrong;
            if(crc_ok(base))
            {
                for(std::size_t m=1;m<counts.size();++m) counts[m].errors+=wrong;
                continue;
            }
            ++crc_failures;
            const std::array paths{plan.decode(llrs,l).path,
                subtree_ca_decode(llrs,frozen,4*l).path,plan.decode(llrs,l,0,64,4*l).path};
            for(std::size_t m=0;m<paths.size();++m)
            {
                const auto bits=extract_information(paths[m].u,frozen);
                const bool error=!std::equal(payload.begin(),payload.end(),bits.begin());
                auto& r=counts[m+1];
                r.errors+=error;
                r.rescued+=wrong && !error;
                r.harmed+=!wrong && error;
            }
        }
        for(std::size_t m=0;m<counts.size();++m)
        {
            const auto r=counts[m];
            if(r.errors+r.rescued!=counts[0].errors+r.harmed) return 1;
            std::cout<<db<<','<<seed<<','<<names[m]<<','<<frames<<','<<r.errors<<','
                <<r.rescued<<','<<r.harmed<<','<<crc_failures<<'\n';
        }
        std::cout<<std::flush;
    }
}
