#include "test_util.hpp"
#include "polar_scl/construction.hpp"
#include <random>

using namespace polar_scl;

int main()
{
    return run_test_main("rank_certificate", []
    {
        const auto check = [](const auto& a, const auto& frozen, std::size_t l, std::size_t k)
        {
            const auto ref = select_crc_path(scl_decode(a, frozen, l).paths, frozen, 1, 1);
            const auto out = rank_certified_ca_decode(a, frozen, l, 1, 1, k);
            CHECK_EQ(out.path.u, ref.u);
            CHECK_EQ(out.path.metric, ref.metric);
            const auto prefix = frozen_prefix_ca_decode(a, frozen, l, 1, 1, k == 0 ? 0 : 32);
            CHECK_EQ(prefix.path.u, ref.u);
            CHECK_EQ(prefix.path.metric, ref.metric);
            return out;
        };
        for(unsigned pattern = 0; pattern < 81; ++pattern)
        {
            std::vector<double> llrs(4);
            unsigned value = pattern;
            for(auto& x : llrs) { x = int(value % 3) - 1; value /= 3; }
            for(unsigned flags = 0; flags < 15; ++flags)
            {
                std::vector<bool> frozen(4);
                for(unsigned j = 0; j < 4; ++j) frozen[j] = (flags >> j) & 1u;
                for(auto l : {1u, 2u, 3u, 4u})
                    for(auto k : {0u, 2u, 4u}) check(llrs, frozen, l, k);
            }
        }
        std::vector<bool> rep{true,true,true,false};
        std::vector<double> llrs{-1,-2,8,9};
        const auto repaired = check(llrs, rep, 4, 2);
        CHECK_TRUE(repaired.certified);
        CHECK_EQ(repaired.flips, 2u);
        CHECK_TRUE(!check(llrs, rep, 3, 2).certified);
        const auto singleton = frozen_prefix_ca_decode(llrs,rep,1,1,1);
        CHECK_TRUE(singleton.certified);
        CHECK_EQ(singleton.flips,2u);
        CHECK_EQ(singleton.path.metric,3.0);
        std::mt19937_64 rng(91731);
        for(unsigned sample = 0; sample < 1200; ++sample)
        {
            const unsigned n = 8u << (sample % 3);
            const unsigned leading = static_cast<unsigned>(rng() % n);
            std::vector<bool> frozen(n,true);
            std::vector<double> a(n);
            for(unsigned i = 0; i < n; ++i)
            {
                if(i >= leading) frozen[i] = i != leading && (rng() & 1u);
                a[i] = static_cast<int>(rng() % 9u) - 4;
            }
            const auto l = 1u + rng() % 9u;
            const auto ref = select_crc_path(scl_decode(a,frozen,l).paths,frozen,1,1);
            const auto out = frozen_prefix_ca_decode(a,frozen,l,1,1,1u + rng() % 65u);
            CHECK_EQ(out.path.u,ref.u);
            CHECK_EQ(out.path.metric,ref.metric);
        }
        llrs[0] = 0.5;
        CHECK_TRUE(!check(llrs, rep, 4, 2).certified);
        llrs[0] = 0x1p51;
        CHECK_TRUE(!check(llrs, rep, 4, 2).certified);
    });
}
