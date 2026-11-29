#include "test_util.hpp"
#include "polar_scl/construction.hpp"
#include "polar_scl/stress.hpp"
#include <array>
#include <random>

using namespace polar_scl;

int main()
{
    return run_test_main("cached and adaptive CA-SCL", []
    {
        std::array<unsigned,4> routes{};
        CHECK_EQ(build_rate1_state({{0,0,{1}}},1).reliability_gap,0.0);
        unsigned cases=0;
        auto check=[&](const auto& a,const auto& f,unsigned l,unsigned width)
        {
            auto ref=scl_decode(a,f,l).paths;
            auto cached=cached_scl_decode(a,f,l).paths;
            auto local=subtree_scl_decode(a,f,l).paths;
            CHECK_EQ(ref.size(),local.size());
            CHECK_EQ(ref.size(),cached.size());
            for(std::size_t i=0;i<ref.size();++i)
            {
                CHECK_EQ(ref[i].metric,cached[i].metric);
                CHECK_EQ(ref[i].u,cached[i].u);
                CHECK_EQ(ref[i].metric,local[i].metric);
                CHECK_EQ(ref[i].u,local[i].u);
            }
            auto out=adaptive_ca_decode(a,f,l,1,1,width);
            auto selected=select_crc_path(ref,f,1,1);
            CHECK_EQ(out.path.metric,selected.metric);
            CHECK_EQ(out.path.u,selected.u);
            for(const auto& result:{subtree_ca_decode(a,f,l,1,1,width),
                                    subtree_ca_decode(a,f,l,1,1,1),
                                    scalar_pilot_ca_decode(a,f,l,1,1)})
            {
                CHECK_EQ(result.path.metric,selected.metric);
                CHECK_EQ(result.path.u,selected.u);
            }
            ++routes[static_cast<unsigned>(out.route)];
            ++cases;
        };
        for(unsigned word=0;word<81;++word)
            for(unsigned flags=0;flags<16;++flags)
            {
                std::vector<double> a(4);
                std::vector<bool> f(4);
                auto v=word;
                for(unsigned j=0;j<4;++j) { a[j]=int(v%3)-1; v/=3; f[j]=(flags>>j)&1; }
                for(auto l:{1u,2u,3u,4u,8u}) check(a,f,l,1);
            }
        std::mt19937_64 rng(0x514AC);
        for(unsigned i=0;i<900;++i)
        {
            auto n=1u<<(i%8);
            std::vector<double> a(n);
            std::vector<bool> f(n);
            for(unsigned j=0;j<n;++j)
            {
                a[j]=int(rng()%21)-10;
                if(i%3==0) a[j]/=3.1;
                if(i%5==0) a[j]*=0x1p49;
                f[j]=(rng()&7u)<(i%8);
            }
            check(a,f,1u+unsigned(rng()%13),1u+unsigned(rng()%4));
        }
        for(auto n:routes) CHECK_TRUE(n>0);
        CHECK_EQ(subtree_scl_decode({4,-4,4,-4},{false,false,false,false},1).stats.certified_subtrees,1u);
        CHECK_EQ(subtree_scl_decode({0,0,0,0},{false,false,false,false},1).stats.certified_subtrees,0u);
        CHECK_EQ(subtree_scl_decode({1.5,2,3,4},{false,false,false,false},1).stats.certified_subtrees,0u);
        CHECK_THROW(subtree_ca_decode({1},{false},2,1,1,0));
        CHECK_THROW(adaptive_ca_decode({1},{false},2,1,1,0));
        std::cout<<"cases "<<cases<<", narrow/replay/frozen/full";
        for(auto n:routes) std::cout<<' '<<n;
        std::cout<<'\n';
        StressDatasetConfig config;
        config.seed=770031;
        config.cases_per_mode=128;
        const auto stress=generate_stress_dataset(config);
        for(const auto& row:stress.cases)
        {
            const auto ref=scl_decode(row.llrs,row.frozen,row.list_size).paths;
            const auto cached=cached_scl_decode(row.llrs,row.frozen,row.list_size).paths;
            const auto local=subtree_scl_decode(row.llrs,row.frozen,row.list_size).paths;
            CHECK_EQ(ref.size(),local.size());
            CHECK_EQ(ref.size(),cached.size());
            for(std::size_t j=0;j<ref.size();++j)
            {
                CHECK_EQ(ref[j].u,cached[j].u);
                CHECK_EQ(ref[j].metric,cached[j].metric);
                CHECK_EQ(ref[j].metric,local[j].metric);
                CHECK_EQ(ref[j].u,local[j].u);
            }
            const auto expected=select_crc_path(ref,row.frozen);
            const auto out=adaptive_ca_decode(row.llrs,row.frozen,row.list_size);
            CHECK_EQ(expected.u,out.path.u);
            CHECK_EQ(expected.metric,out.path.metric);
            const auto combined=subtree_ca_decode(row.llrs,row.frozen,row.list_size);
            CHECK_EQ(expected.metric,combined.path.metric);
            CHECK_EQ(expected.u,combined.path.u);
        }
        std::cout<<"adversarial full-list and CRC comparisons "<<stress.cases.size()<<'\n';
    });
}
