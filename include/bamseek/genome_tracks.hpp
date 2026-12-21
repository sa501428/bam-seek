#pragma once

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include <igv/readers.hpp>

namespace bamseek {

// Hosted GRCh37/hg19 resources for the Visualization tab. The reference is
// IGV's indexed hg19 FASTA, read by byte range so only the bases on screen are
// transferred. (UCSC's hg19.2bit is avoided: opening it remotely reads the
// whole masking index first, which takes minutes.)
inline constexpr const char* hosted_hg19_reference_uri =
    "https://s3.amazonaws.com/igv.broadinstitute.org/genomes/seq/hg19/hg19.fasta";
inline constexpr const char* hosted_hg19_genes_uri =
    "https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/ncbiRefSeqCurated.txt.gz";

// Reference bases from an indexed FASTA (.fai) or a 2bit file, local or HTTPS.
class ReferenceSequence {
public:
    explicit ReferenceSequence(const std::string& uri);

    // Upper-case bases for the zero-based, half-open interval; contig aliases
    // such as 9 and chr9 resolve. Throws std::invalid_argument for a contig the
    // reference does not contain.
    [[nodiscard]] std::string bases(const std::string& contig, std::int64_t start, std::int64_t end) const;

private:
    std::unique_ptr<igv::ReferenceReader> reader_;
};

struct GeneTranscript {
    std::string gene;
    std::string transcript;
    std::string contig;
    std::int64_t start{};       // Zero-based, inclusive.
    std::int64_t end{};         // Zero-based, exclusive.
    std::int64_t coding_start{};
    std::int64_t coding_end{};  // Equal to coding_start for non-coding transcripts.
    bool reverse = false;
    std::vector<std::pair<std::int64_t, std::int64_t>> exons;
};

// RefSeq-style transcripts from a genePred, genePredExt, UCSC table dump, or
// refFlat file, held in memory for fast region queries.
class GeneAnnotations {
public:
    // Reads every record from a local path or HTTPS URI (gzip allowed).
    // When cache_path is given, the records are also written there as plain
    // genePred text so later sessions can load them without the network.
    [[nodiscard]] static GeneAnnotations load(const std::string& uri, const std::string& cache_path = {});

    [[nodiscard]] std::size_t size() const noexcept { return count_; }
    [[nodiscard]] std::vector<const GeneTranscript*> overlapping(
        const std::string& contig, std::int64_t start, std::int64_t end) const;
    // Finds a gene symbol or transcript accession (case-insensitive, version
    // optional) and returns the span of all its transcripts on one contig.
    [[nodiscard]] std::optional<GeneTranscript> find(const std::string& name) const;

private:
    struct ContigTranscripts {
        std::vector<GeneTranscript> transcripts;  // Sorted by start.
        std::int64_t longest{};
    };
    std::unordered_map<std::string, ContigTranscripts> by_contig_;  // Keyed by contig alias key.
    std::size_t count_{};
};

}  // namespace bamseek
