#include "polar_scl/crc_graph.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <string_view>

using namespace polar_scl;
using Clock=std::chrono::steady_clock;
struct Scenario {unsigned n,a,l,db; bool quantized;};
struct Record
{
    std::vector<double> us;
    unsigned errors{},rescued{},harmed{},wins_wide{},losses_wide{},triggers{},gated_errors{};
    unsigned wins_gate{},losses_gate{},queries{},certified{},wide_runs{};
};
int main(int argc,char** argv)
{
    const bool confirm=argc==2 && std::string_view(argv[1])=="--confirm";
    const bool holdout=confirm || (argc==2 && std::string_view(argv[1])=="--holdout");
    if(argc!=1 && !holdout) return 2;
    const std::vector<Scenario> cases=holdout ? std::vector<Scenario>{
        {32,12,4,1,true},{64,32,8,2,false},{128,80,8,2,true},{256,120,8,2,true}} :
        std::vector<Scenario>{{64,32,8,1,true},{64,32,8,2,true},{128,48,4,2,false}};
    std::cout<<"N A L dB Q method frames errors rescued harmed wins_vs_wide losses_vs_wide"
        <<" triggered errors_on_bad_crc mean_us p99_us plan_us wins_vs_gate losses_vs_gate queries certified wide_runs\n";
    for(const auto [n,a,l,db,q]:cases)
    {
        const auto frozen=pw_frozen_pattern(n,a+8);
        const auto start=Clock::now();
        CrcGraphRescue plan(frozen);
        const double plan_us=std::chrono::duration<double,std::micro>(Clock::now()-start).count();
        const double variance=n/(2.*a*std::pow(10.,db/10.));
        constexpr std::array names{"base","dyn1","dyn2","dyn3","wide","gate_wide",
                                  "basis8","basis64","hybrid","basis256","cascade"};
        std::array<Record,names.size()> records;
        for(unsigned seed=0;seed<3;++seed)
        {
            std::mt19937_64 rng((confirm?1439359u:holdout?917339u:233021u)+104729u*seed+257u*n+db);
            std::normal_distribution<double> noise(0,std::sqrt(variance));
            for(unsigned frame=0;frame<512;++frame)
            {
                std::vector<Bit> payload(a);
                for(auto& b:payload) b=rng()&1;
                auto x=encode_payload(payload,frozen).second;
                std::vector<double> llrs(n);
                for(unsigned j=0;j<n;++j)
                {
                    llrs[j]=2*(1.-2.*x[j]+noise(rng))/variance;
                    if(q) llrs[j]=std::clamp(std::round(llrs[j]),-127.,127.);
                }
                std::array<bool,names.size()> wrong{};
                bool bad_crc=false;
                for(unsigned step=0;step<names.size();++step)
                {
                    const auto m=(frame+seed+step)%names.size();
                    const auto begin=Clock::now();
                    DecoderPath path;
                    bool triggered=false;
                    if((m>=1 && m<=3) || m>=6)
                    {
                        const auto graphs=m<=3 ? m : m==8 ? 2u : 0u;
                        const unsigned budget=m<=3 ? 0 : m==6 ? 8 : m==9 ? 256 : 64;
                        auto out=plan.decode(llrs,l,graphs,budget,m==10 ? 4*l : 0);
                        path=std::move(out.path);
                        triggered=out.graphs_run>0 || out.basis_queries>0;
                        records[m].queries+=static_cast<unsigned>(out.basis_queries);
                        records[m].certified+=out.ml_certified;
                        records[m].wide_runs+=out.wide_run;
                    }
                    else
                    {
                        path=subtree_ca_decode(llrs,frozen,m==4 ? 4*l : l).path;
                        if(m==5 && !crc_ok(extract_information(path.u,frozen)))
                        {
                            path=subtree_ca_decode(llrs,frozen,4*l).path;
                            triggered=true;
                        }
                    }
                    const double us=std::chrono::duration<double,std::micro>(Clock::now()-begin).count();
                    auto info=extract_information(path.u,frozen);
                    if(m==0) bad_crc=!crc_ok(info);
                    if(((m>=1 && m<=3) || m>=6) && !crc_ok(info)) return 1;
                    wrong[m]=!std::equal(payload.begin(),payload.end(),info.begin());
                    records[m].us.push_back(us);
                    records[m].triggers+=triggered;
                }
                for(unsigned m=0;m<names.size();++m)
                {
                    auto& r=records[m];
                    r.errors+=wrong[m];
                    r.rescued+=wrong[0] && !wrong[m];
                    r.harmed+=!wrong[0] && wrong[m];
                    r.wins_wide+=wrong[4] && !wrong[m];
                    r.losses_wide+=!wrong[4] && wrong[m];
                    r.gated_errors+=bad_crc && wrong[m];
                    r.wins_gate+=wrong[5] && !wrong[m];
                    r.losses_gate+=!wrong[5] && wrong[m];
                }
            }
        }
        for(unsigned m=0;m<names.size();++m)
        {
            auto& r=records[m];
            std::sort(r.us.begin(),r.us.end());
            const auto f=r.us.size();
            std::cout<<n<<' '<<a<<' '<<l<<' '<<db<<' '<<q<<' '<<names[m]<<' '<<f<<' '
                <<r.errors<<' '<<r.rescued<<' '<<r.harmed<<' '<<r.wins_wide<<' '<<r.losses_wide
                <<' '<<r.triggers<<' '<<r.gated_errors<<' '<<std::accumulate(r.us.begin(),r.us.end(),0.)/f
                <<' '<<r.us[(99*f+99)/100-1]<<' '<<plan_us<<' '<<r.wins_gate<<' '<<r.losses_gate
                <<' '<<r.queries<<' '<<r.certified<<' '<<r.wide_runs<<std::endl;
        }
    }
}
