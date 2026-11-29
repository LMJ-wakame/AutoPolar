#include "polar_scl/construction.hpp"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>
#include <string_view>

using namespace polar_scl;

struct Scenario { unsigned n,payload,l,db; bool quantized; };

int main(int argc,char** argv)
{
    const std::string_view mode=argc==2 ? argv[1] : "";
    const bool work_study=mode=="--subtree-work";
    const bool long_study=mode=="--subtree-long" || work_study;
    const bool extended=mode=="--subtree" || mode=="--subtree-holdout" || long_study;
    const bool holdout=mode=="--holdout" || mode=="--subtree-holdout";
    if(argc>2 || (argc==2 && !extended && !holdout)) return 2;
    constexpr unsigned seeds=3, capacity=7;
    const unsigned frames=long_study ? 32 : 96;
    const unsigned methods=extended ? capacity : 5;
    const std::vector<Scenario> scenarios=long_study ? std::vector<Scenario>{
        {128,80,16,0,true},{1024,504,8,2,true},{1024,504,32,2,true},{2048,1016,8,3,false}
    } : holdout ? std::vector<Scenario>{
        {32,12,3,1,true},{128,80,16,5,true},{256,64,8,3,false},{512,240,8,3,true}
    } : std::vector<Scenario>{
        Scenario{64,32,8,2,true},Scenario{64,32,8,4,true},Scenario{64,32,8,6,true},
        Scenario{64,32,8,8,true},Scenario{128,48,4,3,true},Scenario{128,80,16,3,true},
        Scenario{256,120,8,4,true},Scenario{128,48,8,3,false}};
    if(work_study) std::cout<<"N A L dB Q method frames unequal_lists leaf_batches parent_splits truncated_batches certified_subtrees";
    else
    {
        std::cout<<"N A L dB Q method frames mismatches errors mean_us p50_us p99_us narrow replay frozen full";
        if(extended) std::cout<<" certified_subtrees faster_than_adaptive2";
    }
    std::cout<<'\n';
    bool ok=true;
    for(auto [n,a,l,db,q]:scenarios)
    {
        auto frozen=pw_frozen_pattern(n,a+8);
        const double var=n/(2.*a*std::pow(10.,db/10.));
        std::array<std::vector<double>,capacity> timings;
        std::array<unsigned,capacity> errors{},miss{},skips{},wins{};
        std::array<std::array<unsigned,4>,capacity> routes{};
        std::array<DecoderStats,2> work{};
        unsigned unequal_lists=0;
        for(unsigned seed=0;seed<seeds;++seed)
        {
            const unsigned base=long_study ? 1283921 : extended ? (holdout?943991:624731) : (holdout?190013:80021);
            std::mt19937_64 rng(base+104729*seed+db);
            std::normal_distribution<double> noise(0,std::sqrt(var));
            for(unsigned frame=0;frame<frames;++frame)
            {
                std::vector<Bit> payload(a);
                for(auto& b:payload) b=rng()&1;
                auto x=encode_payload(payload,frozen).second;
                std::vector<double> alpha(n);
                for(unsigned j=0;j<n;++j)
                {
                    alpha[j]=2*(1.-2*x[j]+noise(rng))/var;
                    if(q) alpha[j]=std::clamp(std::round(alpha[j]),-127.,127.);
                }
                if(work_study)
                {
                    const auto baseline=cached_scl_decode(alpha,frozen,l);
                    const auto local=subtree_scl_decode(alpha,frozen,l);
                    const auto same=[](const DecoderPath& x,const DecoderPath& y)
                    { return x.u==y.u && x.metric==y.metric; };
                    unequal_lists+=!std::equal(baseline.paths.begin(),baseline.paths.end(),
                                               local.paths.begin(),local.paths.end(),same);
                    const std::array observed{baseline.stats,local.stats};
                    for(unsigned m=0;m<work.size();++m)
                    {
                        work[m].leaf_steps+=observed[m].leaf_steps;
                        work[m].path_splits+=observed[m].path_splits;
                        work[m].sorts+=observed[m].sorts;
                        work[m].certified_subtrees+=observed[m].certified_subtrees;
                    }
                    continue;
                }
                std::array<DecoderPath,capacity> paths;
                for(unsigned i=0;i<methods;++i)
                {
                    auto m=(i+frame+seed)%methods;
                    auto t=std::chrono::steady_clock::now();
                    if(m==0) paths[m]=select_crc_path(scl_decode(alpha,frozen,l).paths,frozen);
                    else if(m==2) paths[m]=select_crc_path(cached_scl_decode(alpha,frozen,l).paths,frozen);
                    else if(!extended && m==1) paths[m]=frozen_prefix_ca_decode(alpha,frozen,l).path;
                    else if(!extended && m==3) paths[m]=frozen_prefix_ca_decode(alpha,frozen,l,8,7,32,cached_scl_decode).path;
                    else
                    {
                        AdaptiveDecision out;
                        switch(m)
                        {
                        case 1: out=adaptive_ca_decode(alpha,frozen,l,8,7,1); break;
                        case 3: out=scalar_pilot_ca_decode(alpha,frozen,l); break;
                        case 5: out=subtree_ca_decode(alpha,frozen,l,8,7,2); break;
                        case 6: out=subtree_ca_decode(alpha,frozen,l); break;
                        default: out=adaptive_ca_decode(alpha,frozen,l); break;
                        }
                        ++routes[m][static_cast<unsigned>(out.route)];
                        skips[m]+=static_cast<unsigned>(out.certified_subtrees);
                        paths[m]=std::move(out.path);
                    }
                    timings[m].push_back(std::chrono::duration<double,std::micro>(
                        std::chrono::steady_clock::now()-t).count());
                }
                for(unsigned m=0;m<methods;++m)
                {
                    auto info=extract_information(paths[m].u,frozen);
                    errors[m]+=!std::equal(payload.begin(),payload.end(),info.begin());
                    miss[m]+=paths[m].u!=paths[0].u || paths[m].metric!=paths[0].metric;
                    wins[m]+=timings[m].back()<timings[4].back();
                }
            }
        }
        if(work_study)
        {
            for(unsigned m=0;m<work.size();++m)
            {
                const auto& w=work[m];
                std::cout<<n<<' '<<a<<' '<<l<<' '<<db<<' '<<q<<' '<<(m?"subtree":"cached")
                         <<' '<<seeds*frames<<' '<<unequal_lists<<' '<<w.leaf_steps<<' '<<w.path_splits
                         <<' '<<w.sorts<<' '<<w.certified_subtrees<<std::endl;
            }
            ok &= unequal_lists==0;
            continue;
        }
        constexpr std::array names{"bitwise","previous","cached","prefix_cached","adaptive"};
        constexpr std::array extended_names{"bitwise","generic1","cached","scalar1","adaptive2","subtree2","combined1"};
        for(unsigned m=0;m<methods;++m)
        {
            auto& t=timings[m]; std::sort(t.begin(),t.end());
            std::cout<<n<<' '<<a<<' '<<l<<' '<<db<<' '<<q<<' '<<(extended?extended_names[m]:names[m])<<' '<<t.size()
                <<' '<<miss[m]<<' '<<errors[m]<<' '<<std::accumulate(t.begin(),t.end(),0.)/t.size()
                <<' '<<t[(t.size()-1)/2]<<' '<<t[(99*t.size()+99)/100-1];
            for(auto c:routes[m]) std::cout<<' '<<c;
            if(extended) std::cout<<' '<<skips[m]<<' '<<wins[m];
            std::cout<<std::endl;
            ok &= miss[m]==0;
        }
    }
    return ok ? 0 : 1;
}
