#pragma once

#include "polar_scl/decoder.hpp"

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

namespace polar_scl
{
    std::vector<std::size_t> polarization_weight_order(
    std::size_t length,
    double beta = 1.1892071150027210667);

    std::vector<bool> pw_frozen_pattern(
    std::size_t length,
    std::size_t information_bits);

    std::vector<Bit> place_information(
    const std::vector<Bit>& information,
    const std::vector<bool>& frozen);

    std::vector<Bit> extract_information(
    const std::vector<Bit>& bits,
    const std::vector<bool>& frozen);

    std::vector<Bit> append_crc(
    const std::vector<Bit>& payload,
    std::size_t width = 8,
    std::uint32_t polynomial = 0x07);

    bool crc_ok(
    const std::vector<Bit>& information,
    std::size_t width = 8,
    std::uint32_t polynomial = 0x07);

    std::pair<std::vector<Bit>, std::vector<Bit>> encode_payload(
    const std::vector<Bit>& payload,
    const std::vector<bool>& frozen,
    std::size_t crc_width = 8,
    std::uint32_t polynomial = 0x07);

    DecoderPath select_crc_path(
    const std::vector<DecoderPath>& paths,
    const std::vector<bool>& frozen,
    std::size_t crc_width = 8,
    std::uint32_t polynomial = 0x07);

    struct RankCertifiedDecision
    {
        DecoderPath path;
        bool certified{};
        std::size_t flips{};
    };

    using FrameListDecoder = decltype(&scl_decode);
    enum class DecisionRoute { NarrowCertificate, ThresholdReplay, FrozenCertificate, FullList };
    struct AdaptiveDecision
    {
        DecoderPath path;
        DecisionRoute route;
        std::size_t certified_subtrees{};
    };
    AdaptiveDecision adaptive_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen, std::size_t list_size, std::size_t crc_width = 8,
        std::uint32_t polynomial = 7, std::size_t narrow_width = 2);
    AdaptiveDecision subtree_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen, std::size_t list_size, std::size_t crc_width = 8,
        std::uint32_t polynomial = 7, std::size_t pilot_width = 1);
    AdaptiveDecision scalar_pilot_ca_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen, std::size_t list_size, std::size_t crc_width = 8,
        std::uint32_t polynomial = 7);
    DecodeResult subtree_scl_decode(const std::vector<double>& llrs,
                                   const std::vector<bool>& frozen, std::size_t list_size);
    DecodeResult bounded_subtree_scl_decode(const std::vector<double>& llrs,
        const std::vector<bool>& frozen, std::size_t list_size, double maximum_metric);
    DecodeResult cached_scl_decode(const std::vector<double>& llrs,
                                   const std::vector<bool>& frozen, std::size_t list_size);

    // Returns the selected CA-SCL decision. A closed metric shell of size
    // at most L certifies survival through every bitwise pruning step.
    RankCertifiedDecision rank_certified_ca_decode(
        const std::vector<double>& llrs, const std::vector<bool>& frozen,
        std::size_t list_size, std::size_t crc_width = 8,
        std::uint32_t polynomial = 0x07, std::size_t probe_bits = 4,
        FrameListDecoder list_decoder = scl_decode);

    // Search the parity coset implied by the leading frozen bits. Count only
    // words consistent with frozen decisions before the first possible prune.
    RankCertifiedDecision frozen_prefix_ca_decode(
        const std::vector<double>& llrs, const std::vector<bool>& frozen,
        std::size_t list_size, std::size_t crc_width = 8,
        std::uint32_t polynomial = 0x07, std::size_t pop_budget = 32,
        FrameListDecoder list_decoder = scl_decode);
}

// namespace polar_scl
