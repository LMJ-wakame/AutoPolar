#pragma once

#include "polar_scl/construction.hpp"

namespace polar_scl
{
    struct RescueDecision
    {
        DecoderPath path;
        std::size_t graphs_run{};
        std::size_t basis_queries{};
        bool ml_certified{};
        bool wide_run{};
    };

    // Compile once per code. The receiver alone chooses the search order.
    class CrcGraphRescue
    {
    public:
        CrcGraphRescue(std::vector<bool> frozen, std::size_t crc_width=8,
                       std::uint32_t polynomial=7);
        RescueDecision decode(const std::vector<double>& llrs, std::size_t list_size,
                              std::size_t graph_budget=0, std::size_t basis_budget=64,
                              std::size_t retry_width=0) const;
    private:
        struct Graph
        {
            std::vector<std::size_t> original;
            std::vector<bool> frozen;
            std::vector<std::uint32_t> column, pivot;
        };
        std::vector<bool> frozen_;
        std::size_t width_;
        std::uint32_t polynomial_;
        std::vector<Graph> graphs_;
        std::vector<std::vector<std::uint64_t>> generator_;
        void search_basis(const std::vector<double>& llrs, std::size_t budget, bool exact,
                          RescueDecision& result) const;
    };
}
