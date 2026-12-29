#pragma once

#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "igv/interval.hpp"

namespace igv {

template <typename Record>
struct RecordBatch {
    std::vector<Record> records;
    bool truncated = false;
    std::size_t skipped_records = 0;
};

using Attributes = std::map<std::string, std::string, std::less<>>;

struct SequenceInfo {
    std::string name;
    std::int64_t length{};
};

struct Feature {
    GenomicInterval interval;
    std::string source;
    std::string type;
    std::string name;
    std::optional<double> score;
    Strand strand{Strand::unknown};
    std::optional<std::int64_t> thick_start;
    std::optional<std::int64_t> thick_end;
    std::optional<std::string> color;
    std::vector<GenomicInterval> blocks;
    Attributes attributes;
    std::string raw_record;
};

struct SignalValue {
    GenomicInterval interval;
    double value{};
};

struct Interaction {
    GenomicInterval first;
    GenomicInterval second;
    std::string name;
    std::optional<double> score;
    Strand first_strand{Strand::unknown};
    Strand second_strand{Strand::unknown};
    Attributes attributes;
    std::string raw_record;
};

struct CigarOperation {
    char operation{};
    std::uint32_t length{};
};

struct AlignmentTag {
    std::string name;
    char type{};
    std::string value;
};

struct Alignment {
    GenomicInterval interval;
    std::string name;
    std::uint16_t flags{};
    std::uint8_t mapping_quality{};
    std::vector<CigarOperation> cigar;
    std::optional<GenomicInterval> mate;
    std::int64_t template_length{};
    std::string sequence;
    std::string qualities;
    std::vector<AlignmentTag> tags;
    std::string raw_record;
};

struct SampleCall {
    std::string sample;
    Attributes fields;
};

struct Variant {
    GenomicInterval interval;
    std::string id;
    std::string reference;
    std::vector<std::string> alternate_alleles;
    std::optional<double> quality;
    std::vector<std::string> filters;
    Attributes info;
    std::vector<SampleCall> calls;
    std::string raw_record;
};

}  // namespace igv
