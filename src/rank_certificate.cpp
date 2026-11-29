#include "polar_scl/construction.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>

namespace polar_scl
{
    RankCertifiedDecision rank_certified_ca_decode(
        const std::vector<double>& llrs, const std::vector<bool>& frozen,
        std::size_t list_size, std::size_t crc_width,
        std::uint32_t polynomial, std::size_t probe_bits, FrameListDecoder list_decoder)
    {
        validate_decoder_inputs(llrs, frozen, list_size);
        if(probe_bits > 12) throw std::invalid_argument("probe_bits exceeds 12");
        auto fallback = [&]() -> RankCertifiedDecision
        {
            auto paths = list_decoder(llrs, frozen, list_size).paths;
            return {select_crc_path(paths, frozen, crc_width, polynomial), false, 0};
        };

        // This conservative integer domain makes f/g and metric sums exact in binary64.
        double total = 0;
        for(double value : llrs)
        {
            total += std::abs(value);
            if(std::trunc(value) != value || total > 0x1p50) return fallback();
        }
        const auto n = llrs.size();
        const auto k = std::min(probe_bits, n);
        std::vector<std::size_t> positions(n);
        std::iota(positions.begin(), positions.end(), 0);
        std::partial_sort(positions.begin(), positions.begin() + std::min(k + 1, n),
                          positions.end(), [&](auto a, auto b)
        {
            return std::pair{std::abs(llrs[a]), a} < std::pair{std::abs(llrs[b]), b};
        });
        const double hidden = k < n ? std::abs(llrs[positions[k]])
                                    : std::numeric_limits<double>::infinity();
        std::vector<Bit> hard(n);
        for(std::size_t i = 0; i < n; ++i) hard[i] = static_cast<Bit>(llrs[i] < 0);
        const auto hard_u = polar_transform(hard);
        std::vector<std::pair<double, unsigned>> patterns;
        for(unsigned mask = 0; mask < (1u << k); ++mask)
        {
            double cost = 0;
            for(unsigned bits = mask; bits; bits &= bits - 1)
                cost += std::abs(llrs[positions[std::countr_zero(bits)]]);
            if(cost < hidden) patterns.emplace_back(cost, mask);
        }
        std::sort(patterns.begin(), patterns.end());
        for(std::size_t begin = 0; begin < patterns.size();)
        {
            const auto cost = patterns[begin].first;
            auto end = begin + 1;
            while(end < patterns.size() && patterns[end].first == cost) ++end;
            if(end > list_size) break;
            std::optional<RankCertifiedDecision> best;
            for(auto i = begin; i < end; ++i)
            {
                const auto mask = patterns[i].second;
                auto u = hard_u;
                // Row j of the natural-order polar transform has ones at submasks of j.
                for(unsigned bits = mask; bits; bits &= bits - 1)
                {
                    const auto j = positions[std::countr_zero(bits)];
                    for(auto sub = j;; sub = (sub - 1) & j)
                    {
                        u[sub] ^= 1;
                        if(sub == 0) break;
                    }
                }
                bool legal = true;
                for(std::size_t j = 0; j < n; ++j)
                    if(frozen[j] && u[j]) { legal = false; break; }
                if(legal && crc_ok(extract_information(u, frozen), crc_width, polynomial)
                   && (!best || u < best->path.u))
                    best = RankCertifiedDecision{{cost, std::move(u)}, true,
                        static_cast<std::size_t>(std::popcount(mask))};
            }
            if(best) return *best;
            begin = end;
        }
        return fallback();
    }
}
