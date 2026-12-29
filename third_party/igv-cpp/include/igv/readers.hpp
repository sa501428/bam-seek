#pragma once

#include <cstddef>
#include <limits>
#include <memory>
#include <string>
#include <variant>
#include <vector>

#include "igv/records.hpp"
#include "igv/resource.hpp"

namespace igv {

class ReferenceReader {
public:
    virtual ~ReferenceReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual std::string get(const GenomicInterval& interval) const = 0;
};

class FeatureReader {
public:
    virtual ~FeatureReader() = default;
    [[nodiscard]] virtual const std::vector<std::string>& header_lines() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Feature> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<Feature> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;
};

class SignalReader {
public:
    virtual ~SignalReader() = default;
    [[nodiscard]] virtual std::vector<SignalValue> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<SignalValue> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;
};

class AlignmentReader {
public:
    virtual ~AlignmentReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual const std::string& header_text() const noexcept = 0;
    [[nodiscard]] virtual bool indexed() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Alignment> get(const GenomicInterval& interval) const = 0;
};

class InteractionReader {
public:
    virtual ~InteractionReader() = default;
    // Returns interactions for which either anchor overlaps the query interval.
    [[nodiscard]] virtual std::vector<Interaction> get(const GenomicInterval& interval) const = 0;
    [[nodiscard]] virtual RecordBatch<Interaction> read_all(
        std::size_t max_records = std::numeric_limits<std::size_t>::max()) const = 0;
};

class VariantReader {
public:
    virtual ~VariantReader() = default;
    [[nodiscard]] virtual const std::vector<SequenceInfo>& sequences() const noexcept = 0;
    [[nodiscard]] virtual const std::vector<std::string>& samples() const noexcept = 0;
    [[nodiscard]] virtual const std::string& header_text() const noexcept = 0;
    [[nodiscard]] virtual bool indexed() const noexcept = 0;
    [[nodiscard]] virtual std::vector<Variant> get(const GenomicInterval& interval) const = 0;
};

[[nodiscard]] std::unique_ptr<ReferenceReader> open_fasta(const Resource& resource);
[[nodiscard]] std::unique_ptr<ReferenceReader> open_twobit(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_bed(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_gff(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_peak(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_genepred(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_psl(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_paf(const Resource& resource);
[[nodiscard]] std::unique_ptr<InteractionReader> open_bedpe(const Resource& resource);
[[nodiscard]] std::unique_ptr<InteractionReader> open_interact(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_bedgraph(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_wig(const Resource& resource);
[[nodiscard]] std::unique_ptr<SignalReader> open_bigwig(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_bigbed(const Resource& resource);
[[nodiscard]] std::unique_ptr<FeatureReader> open_cytoband(const Resource& resource);
[[nodiscard]] std::unique_ptr<AlignmentReader> open_alignments(const Resource& resource);
[[nodiscard]] std::unique_ptr<VariantReader> open_variants(const Resource& resource);

using AnyReader = std::variant<
    std::unique_ptr<ReferenceReader>,
    std::unique_ptr<FeatureReader>,
    std::unique_ptr<SignalReader>,
    std::unique_ptr<InteractionReader>,
    std::unique_ptr<AlignmentReader>,
    std::unique_ptr<VariantReader>>;

[[nodiscard]] AnyReader open_reader(const Resource& resource);

}  // namespace igv
