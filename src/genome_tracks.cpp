#include <bamseek/genome_tracks.hpp>

#include <bamseek/evidence.hpp>

#include <algorithm>
#include <cctype>
#include <cstdio>
#include <fstream>
#include <stdexcept>

namespace bamseek {
namespace {

std::string lower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(), [](const unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return text;
}

std::string contig_key(const std::string& name) {
    auto key = lower(name);
    if (key.starts_with("chr")) key.erase(0, 3);
    if (key == "m") key = "mt";
    return key;
}

bool ends_with(const std::string& text, const std::string& suffix) {
    return text.size() >= suffix.size() && text.compare(text.size() - suffix.size(), suffix.size(), suffix) == 0;
}

bool numeric(const std::string& text) {
    return !text.empty() && std::all_of(text.begin(), text.end(), [](const unsigned char c) { return std::isdigit(c); });
}

std::string attribute(const igv::Feature& feature, const std::string& name) {
    const auto found = feature.attributes.find(name);
    return found == feature.attributes.end() ? std::string{} : found->second;
}

// genePred variants differ in where the gene symbol lives: refFlat puts it
// first, UCSC table dumps (with a leading bin column) put name2 in column 13,
// and genePredExt without a bin column puts it in column 12.
std::string gene_symbol(const igv::Feature& feature) {
    const auto leading = attribute(feature, "leadingField");
    if (!leading.empty() && !numeric(leading)) return leading;
    for (const auto* column : {"column13", "column12"}) {
        const auto value = attribute(feature, column);
        if (!value.empty() && !numeric(value) && value != "none" && value != "cmpl" && value != "incmpl"
            && value != "unk") {
            return value;
        }
    }
    return feature.name;
}

std::string accession_key(const std::string& name) {
    auto key = lower(name);
    const auto dot = key.find('.');
    if (dot != std::string::npos && (key.starts_with("nm_") || key.starts_with("nr_") || key.starts_with("xm_")
                                     || key.starts_with("xr_"))) {
        key.erase(dot);
    }
    return key;
}

}  // namespace

ReferenceSequence::ReferenceSequence(const std::string& uri) {
    if (uri.find("://") != std::string::npos && !uri.starts_with("https://")) {
        throw std::invalid_argument("The reference must be a local path or an HTTPS URL.");
    }
    reader_ = ends_with(lower(uri), ".2bit") ? igv::open_twobit({.uri = uri}) : igv::open_fasta({.uri = uri});
}

std::string ReferenceSequence::bases(const std::string& contig, const std::int64_t start, const std::int64_t end) const {
    const auto name = resolve_contig_name(reader_->sequences(), contig);
    if (!name) throw std::invalid_argument("Contig is not present in the reference: " + contig);
    const auto sequence = std::find_if(reader_->sequences().begin(), reader_->sequences().end(), [&](const auto& item) {
        return item.name == *name;
    });
    const auto clipped_start = std::clamp<std::int64_t>(start, 0, sequence->length);
    const auto clipped_end = std::clamp<std::int64_t>(end, clipped_start, sequence->length);
    auto bases = reader_->get({*name, clipped_start, clipped_end});
    std::transform(bases.begin(), bases.end(), bases.begin(), [](const unsigned char c) {
        return static_cast<char>(std::toupper(c));
    });
    return bases;
}

GeneAnnotations GeneAnnotations::load(const std::string& uri, const std::string& cache_path) {
    if (uri.find("://") != std::string::npos && !uri.starts_with("https://")) {
        throw std::invalid_argument("Gene annotations must be a local path or an HTTPS URL.");
    }
    const auto batch = igv::open_genepred({.uri = uri})->read_all();
    GeneAnnotations annotations;
    std::ofstream cache;
    if (!cache_path.empty()) {
        cache.open(cache_path + ".partial", std::ios::binary | std::ios::trunc);
    }
    for (const auto& feature : batch.records) {
        GeneTranscript transcript;
        transcript.gene = gene_symbol(feature);
        transcript.transcript = feature.name;
        transcript.contig = feature.interval.contig;
        transcript.start = feature.interval.start;
        transcript.end = feature.interval.end;
        transcript.coding_start = feature.thick_start.value_or(feature.interval.start);
        transcript.coding_end = feature.thick_end.value_or(feature.interval.start);
        transcript.reverse = feature.strand == igv::Strand::reverse;
        for (const auto& block : feature.blocks) transcript.exons.emplace_back(block.start, block.end);
        auto& contig = annotations.by_contig_[contig_key(transcript.contig)];
        contig.longest = std::max(contig.longest, transcript.end - transcript.start);
        contig.transcripts.push_back(std::move(transcript));
        ++annotations.count_;
        if (cache.is_open()) cache << feature.raw_record << '\n';
    }
    for (auto& [key, contig] : annotations.by_contig_) {
        (void)key;
        std::sort(contig.transcripts.begin(), contig.transcripts.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.start < rhs.start;
        });
    }
    if (cache.is_open()) {
        cache.close();
        if (cache && annotations.count_ > 0) {
            std::remove(cache_path.c_str());
            std::rename((cache_path + ".partial").c_str(), cache_path.c_str());
        } else {
            std::remove((cache_path + ".partial").c_str());
        }
    }
    return annotations;
}

std::vector<const GeneTranscript*> GeneAnnotations::overlapping(
    const std::string& contig, const std::int64_t start, const std::int64_t end) const {
    std::vector<const GeneTranscript*> result;
    const auto found = by_contig_.find(contig_key(contig));
    if (found == by_contig_.end()) return result;
    const auto& transcripts = found->second.transcripts;
    auto first = std::lower_bound(transcripts.begin(), transcripts.end(), start - found->second.longest,
        [](const GeneTranscript& transcript, const std::int64_t value) { return transcript.start < value; });
    for (; first != transcripts.end() && first->start < end; ++first) {
        if (first->end > start) result.push_back(&*first);
    }
    return result;
}

std::optional<GeneTranscript> GeneAnnotations::find(const std::string& name) const {
    const auto wanted = accession_key(name);
    if (wanted.empty()) return std::nullopt;
    std::optional<GeneTranscript> span;
    for (const auto& [key, contig] : by_contig_) {
        (void)key;
        for (const auto& transcript : contig.transcripts) {
            if (lower(transcript.gene) != wanted && accession_key(transcript.transcript) != wanted) continue;
            // Prefer primary-assembly contigs over alternate haplotypes.
            if (span && span->contig != transcript.contig) {
                if (transcript.contig.find('_') != std::string::npos) continue;
                if (span->contig.find('_') == std::string::npos) continue;
                span.reset();
            }
            if (!span) {
                span = transcript;
                continue;
            }
            span->start = std::min(span->start, transcript.start);
            span->end = std::max(span->end, transcript.end);
        }
    }
    return span;
}

}  // namespace bamseek
