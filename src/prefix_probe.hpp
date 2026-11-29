#pragma once
#include "polar_scl/construction.hpp"
#include <optional>

namespace polar_scl
{
    std::optional<RankCertifiedDecision> try_frozen_prefix(
        const std::vector<double>&,const std::vector<bool>&,std::size_t,
        std::size_t,std::uint32_t,std::size_t);
}
