#include "polar_scl/construction.hpp"
#include "prefix_probe.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <optional>
#include <queue>
#include <tuple>

namespace polar_scl
{
    namespace
    {
        struct Pattern
        {
            double cost;
            std::size_t parent, added;
        };

        struct CheapestFirst
        {
            bool operator()(const Pattern& a, const Pattern& b) const
            {
                return std::tie(a.cost,a.parent,a.added) > std::tie(b.cost,b.parent,b.added);
            }
        };
    }

    std::optional<RankCertifiedDecision> try_frozen_prefix(
        const std::vector<double>& llrs, const std::vector<bool>& frozen,
        std::size_t list_size, std::size_t crc_width,
        std::uint32_t polynomial, std::size_t pop_budget)
    {
        validate_decoder_inputs(llrs, frozen, list_size);
        if(pop_budget == 0) return {};
        double total = 0;
        for(double a : llrs)
        {
            total += std::abs(a);
            if(std::trunc(a) != a || total > 0x1p50) return {};
        }
        const auto n = llrs.size();
        const auto leading = static_cast<std::size_t>(
            std::find(frozen.begin(),frozen.end(),false) - frozen.begin());
        if(leading == 0) return {};
        const auto groups = std::bit_floor(leading);
        const auto group_mask = groups - 1;
        std::size_t prefix = 0, free_bits = 0;
        const std::size_t capacity_bits = std::bit_width(list_size) - 1;
        while(prefix < n)
        {
            if(!frozen[prefix] && free_bits == capacity_bits) break;
            free_bits += !frozen[prefix];
            ++prefix;
        }
        std::vector<Bit> base(n), odd(groups);
        std::vector<std::size_t> pivot(groups);
        for(std::size_t g = 0; g < groups; ++g) pivot[g] = g;
        for(std::size_t j = 0; j < n; ++j)
        {
            const auto g = j & group_mask;
            base[j] = static_cast<Bit>(llrs[j] < 0);
            odd[g] ^= base[j];
            if(std::abs(llrs[j]) < std::abs(llrs[pivot[g]])) pivot[g] = j;
        }
        double base_cost = 0;
        for(std::size_t g = 0; g < groups; ++g)
        {
            base[pivot[g]] ^= odd[g];
            if(odd[g]) base_cost += std::abs(llrs[pivot[g]]);
        }
        // A pattern toggles distinct non-pivots in increasing index order.
        // Each toggle also changes its parity pivot. The cost is monotone
        // because the pivot has minimum weight in its group.
        std::priority_queue<Pattern,std::vector<Pattern>,CheapestFirst> queue;
        queue.push({base_cost,0,n});
        std::vector<Pattern> popped;
        std::size_t count = 0;
        std::optional<RankCertifiedDecision> best;
        while(!queue.empty())
        {
            const auto p = queue.top();
            if(best && p.cost > best->path.metric) return *best;
            if(popped.size() >= pop_budget) return {};
            queue.pop();
            auto x = base;
            for(auto step = p; step.added != n; step = popped[step.parent])
            {
                x[step.added] ^= 1;
                x[pivot[step.added & group_mask]] ^= 1;
            }
            auto u = polar_transform(x);
            std::size_t first_violation = 0;
            while(first_violation < n && !(u[first_violation] && frozen[first_violation]))
                ++first_violation;
            if(first_violation >= prefix && ++count > list_size) return {};
            if(first_violation == n && crc_ok(extract_information(u,frozen),crc_width,polynomial)
               && (!best || u < best->path.u))
            {
                std::size_t flips = 0;
                for(std::size_t j = 0; j < n; ++j) flips += x[j] != (llrs[j] < 0);
                best = RankCertifiedDecision{{p.cost,std::move(u)},true,flips};
            }
            for(std::size_t j = p.added == n ? 0 : p.added + 1; j < n; ++j)
            {
                const auto t = pivot[j & group_mask];
                if(j == t) continue;
                const auto delta = std::abs(llrs[j]) +
                    (x[t] == (llrs[t] < 0) ? std::abs(llrs[t]) : -std::abs(llrs[t]));
                if(best && p.cost + delta > best->path.metric) continue;
                if(queue.size() >= 65536) return {};
                queue.push({p.cost + delta,popped.size(),j});
            }
            popped.push_back(p);
        }
        if(best) return *best;
        return {};
    }

    RankCertifiedDecision frozen_prefix_ca_decode(
        const std::vector<double>& llrs, const std::vector<bool>& frozen,
        std::size_t list_size, std::size_t crc_width,
        std::uint32_t polynomial, std::size_t pop_budget, FrameListDecoder list_decoder)
    {
        if(auto hit=try_frozen_prefix(llrs,frozen,list_size,crc_width,polynomial,pop_budget))
            return std::move(*hit);
        if(pop_budget && !frozen.front())
            return rank_certified_ca_decode(llrs,frozen,list_size,crc_width,polynomial,4,list_decoder);
        return {select_crc_path(list_decoder(llrs,frozen,list_size).paths,frozen,crc_width,polynomial),
                false,0};
    }
}
