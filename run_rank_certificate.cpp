#include "polar_scl/construction.hpp"
#include "polar_scl/portfolio.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <numeric>
#include <random>

using namespace polar_scl;

int main()
{
    constexpr unsigned n = 64, payload_size = 32, l = 8, frames = 512;
    const auto frozen = pw_frozen_pattern(n, payload_size + 8);
    std::cout << "PW N=64 A=32 CRC8=0x07 L=8 BPSK/AWGN Eb=energy per payload bit"
                 " Q=round(2*y/sigma2) clipped +/-127; mt19937_64 seed=731+EbN0_dB"
                 " frames=512 per point; alternating order, steady_clock microseconds\n"
                 "dB method errors mismatches certified repaired mean_us p99_us\n";
    bool matched = true;
    for(unsigned db : {2u, 4u, 6u, 8u})
    {
        std::mt19937_64 rng(731 + db);
        const double var = n / (2.0 * payload_size * std::pow(10.0, db / 10.0));
        std::normal_distribution<double> noise(0, std::sqrt(var));
        constexpr unsigned methods = 5;
        std::array<std::vector<double>, methods> timings;
        std::array<unsigned, methods> errors{}, mismatches{}, hits{}, repairs{};
        for(unsigned frame = 0; frame < frames; ++frame)
        {
            std::vector<Bit> payload(payload_size);
            for(auto& bit : payload) bit = static_cast<Bit>(rng() & 1);
            auto [sent, x] = encode_payload(payload, frozen);
            std::vector<double> a(n);
            for(unsigned j = 0; j < n; ++j)
                a[j] = std::clamp(std::round(2*(1-2*x[j]+noise(rng))/var), -127., 127.);
            std::array<RankCertifiedDecision, methods> decisions;
            for(unsigned i = 0; i < methods; ++i)
            {
                const auto m = (frame + i) % methods;
                const auto start = std::chrono::steady_clock::now();
                if(m == 0) decisions[m].path = select_crc_path(scl_decode(a,frozen,l).paths,frozen);
                else if(m == 1) decisions[m].path = select_crc_path(portfolio_scl_decode(a,frozen,l).paths,frozen);
                else if(m == 4) decisions[m] = frozen_prefix_ca_decode(a,frozen,l);
                else decisions[m] = rank_certified_ca_decode(a,frozen,l,8,7,m == 2 ? 0 : 4);
                timings[m].push_back(std::chrono::duration<double,std::micro>(
                    std::chrono::steady_clock::now()-start).count());
            }
            for(unsigned m = 0; m < methods; ++m)
            {
                const auto& result = decisions[m];
                const auto info = extract_information(result.path.u,frozen);
                errors[m] += !std::equal(payload.begin(),payload.end(),info.begin());
                mismatches[m] += result.path.u != decisions[0].path.u ||
                                 result.path.metric != decisions[0].path.metric;
                hits[m] += result.certified;
                repairs[m] += result.flips > 0;
            }
        }
        constexpr std::array names{"bitwise","portfolio","hard-only","rank4","frozen-prefix32"};
        for(unsigned m = 0; m < methods; ++m)
        {
            auto& t = timings[m];
            std::sort(t.begin(),t.end());
            std::cout << db << ' ' << names[m] << ' ' << errors[m] << ' ' << mismatches[m]
                      << ' ' << hits[m] << ' ' << repairs[m] << ' '
                      << std::accumulate(t.begin(),t.end(),0.)/frames << ' '
                      << t[(99*frames+99)/100-1] << '\n';
            matched &= mismatches[m] == 0;
        }
    }
    return matched ? 0 : 1;
}
