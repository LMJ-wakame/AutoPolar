#include "test_util.hpp"
#include "polar_scl/crc_graph.hpp"
#include <algorithm>
#include <numeric>
#include <random>

using namespace polar_scl;
int main()
{
    return run_test_main("dynamic CRC graph rescue", []
    {
        std::mt19937_64 rng(839207);
        unsigned triggers=0,ml_checks=0,basis_checks=0,float_checks=0;
        for(unsigned sample=0;sample<1800;++sample)
        {
            const unsigned n=sample%2 ? 8 : 16;
            std::vector<unsigned> positions(n);
            std::iota(positions.begin(),positions.end(),0);
            std::shuffle(positions.begin(),positions.end(),rng);
            const unsigned width=1+sample%3, payload=1+sample%4;
            std::vector<bool> frozen(n,true);
            for(unsigned i=0;i<payload+width;++i) frozen[positions[i]]=false;
            const unsigned poly=(1u<<width)-1;
            CrcGraphRescue decoder(frozen,width,poly);
            std::vector<double> a(n);
            for(auto& v:a) v=int(rng()%7)-3;
            const unsigned l=sample%3==0 ? 1u<<payload : 1+sample%5;
            auto baseline=select_crc_path(scl_decode(a,frozen,l).paths,frozen,width,poly);
            auto full=scl_decode(a,frozen,l).paths;
            const double ceiling=sample%7;
            std::erase_if(full,[&](const DecoderPath& p){return p.metric>ceiling;});
            auto clipped=bounded_subtree_scl_decode(a,frozen,l,ceiling).paths;
            CHECK_EQ(full.size(),clipped.size());
            for(std::size_t i=0;i<full.size();++i)
            {
                CHECK_EQ(full[i].u,clipped[i].u);
                CHECK_EQ(full[i].metric,clipped[i].metric);
            }
            auto disabled=decoder.decode(a,l,0,0);
            CHECK_EQ(disabled.path.u,baseline.u);
            CHECK_EQ(disabled.path.metric,baseline.metric);
            const bool valid=crc_ok(extract_information(baseline.u,frozen),width,poly);
            DecoderPath previous;
            for(unsigned budget:{1u,2u,3u})
            {
                auto out=decoder.decode(a,l,budget,0);
                CHECK_TRUE(crc_ok(extract_information(out.path.u,frozen),width,poly));
                const auto codeword=polar_transform(out.path.u);
                double cost=0;
                for(unsigned i=0;i<n;++i)
                {
                    CHECK_TRUE(!frozen[i] || !out.path.u[i]);
                    if(codeword[i]!=(a[i]<0)) cost+=std::abs(a[i]);
                }
                CHECK_EQ(cost,out.path.metric);
                if(valid) { CHECK_EQ(out.graphs_run,0u); CHECK_EQ(out.path.u,baseline.u); }
                else
                {
                    CHECK_EQ(out.graphs_run,budget);
                    if(budget>1) CHECK_TRUE(!decoder_path_less(previous,out.path));
                    ++triggers;
                    if(l>=(1u<<payload))
                    {
                        std::vector<DecoderPath> oracle;
                        for(unsigned w=0;w<(1u<<payload);++w)
                        {
                            std::vector<Bit> bits(payload);
                            for(unsigned i=0;i<payload;++i) bits[i]=(w>>i)&1u;
                            auto [u,x]=encode_payload(bits,frozen,width,poly);
                            double d=0;
                            for(unsigned i=0;i<n;++i) if(x[i]!=(a[i]<0)) d+=std::abs(a[i]);
                            oracle.push_back({d,std::move(u)});
                        }
                        auto best=std::min_element(oracle.begin(),oracle.end(),decoder_path_less);
                        CHECK_EQ(best->u,out.path.u);
                        ++ml_checks;
                    }
                }
                previous=std::move(out.path);
            }
            if(!valid)
            {
                const auto complete=decoder.decode(a,l,0,1u<<payload);
                CHECK_TRUE(complete.ml_certified);
                DecoderPath oracle;
                for(unsigned w=0;w<(1u<<payload);++w)
                {
                    std::vector<Bit> bits(payload);
                    for(unsigned i=0;i<payload;++i) bits[i]=(w>>i)&1u;
                    auto [u,x]=encode_payload(bits,frozen,width,poly);
                    double cost=0;
                    for(unsigned i=0;i<n;++i) if(x[i]!=(a[i]<0)) cost+=std::abs(a[i]);
                    DecoderPath candidate{cost,std::move(u)};
                    if(!w || decoder_path_less(candidate,oracle)) oracle=std::move(candidate);
                }
                CHECK_EQ(oracle.u,complete.path.u);
                CHECK_EQ(oracle.metric,complete.path.metric);
                const auto limited=decoder.decode(a,l,0,1);
                const auto cascade=decoder.decode(a,l,0,1,4*l);
                CHECK_EQ(cascade.wide_run,!limited.ml_certified);
                CHECK_TRUE(!decoder_path_less(limited.path,cascade.path));
                const auto wide=scl_decode(a,frozen,4*l).paths;
                auto expected=limited.path;
                for(const auto& path:wide)
                    if(crc_ok(extract_information(path.u,frozen),width,poly) &&
                       decoder_path_less(path,expected)) expected=path;
                CHECK_EQ(expected.metric,cascade.path.metric);
                CHECK_EQ(expected.u,cascade.path.u);
                CHECK_TRUE(limited.basis_queries<=1);
                if(limited.ml_certified) CHECK_EQ(oracle.u,limited.path.u);
                ++basis_checks;
            }
            if(sample%5==0)
            {
                for(auto& value:a) value=value/3.1+0.031;
                const auto pilot=decoder.decode(a,l,0,8);
                const auto cascade=decoder.decode(a,l,0,8,4*l);
                CHECK_TRUE(!cascade.ml_certified);
                if(!pilot.basis_queries) { CHECK_EQ(pilot.path.u,cascade.path.u); continue; }
                auto expected=pilot.path;
                for(auto p:scl_decode(a,frozen,4*l).paths)
                {
                    if(!crc_ok(extract_information(p.u,frozen),width,poly)) continue;
                    const auto x=polar_transform(p.u);
                    p.metric=0;
                    for(unsigned i=0;i<n;++i) if(x[i]!=(a[i]<0)) p.metric+=std::abs(a[i]);
                    if(decoder_path_less(p,expected)) expected=std::move(p);
                }
                CHECK_EQ(expected.u,cascade.path.u);
                CHECK_EQ(expected.metric,cascade.path.metric);
                ++float_checks;
            }
        }
        CHECK_TRUE(triggers>0 && ml_checks>0 && float_checks>0);
        CHECK_THROW(CrcGraphRescue(std::vector<bool>(3,false),1,1));
        std::cout<<"1800 code/channel cases, "<<triggers<<" triggered budget checks, "
                 <<ml_checks<<" graph and "<<basis_checks<<" basis ML oracle checks, "
                 <<float_checks<<" floating-point cascades checked\n";
    });
}
