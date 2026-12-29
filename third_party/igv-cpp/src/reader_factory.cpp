#include "igv/readers.hpp"

#include "igv/error.hpp"
#include "igv/format.hpp"

namespace igv {

AnyReader open_reader(const Resource& resource) {
    const auto format = detect_format(resource);
    switch (format) {
        case Format::fasta:
            return std::unique_ptr<ReferenceReader>(open_fasta(resource));
        case Format::two_bit:
            return std::unique_ptr<ReferenceReader>(open_twobit(resource));
        case Format::sam:
        case Format::bam:
        case Format::cram:
            return std::unique_ptr<AlignmentReader>(open_alignments(resource));
        case Format::vcf:
        case Format::bcf:
            return std::unique_ptr<VariantReader>(open_variants(resource));
        case Format::bed:
            return std::unique_ptr<FeatureReader>(open_bed(resource));
        case Format::gff:
        case Format::gtf:
            return std::unique_ptr<FeatureReader>(open_gff(resource));
        case Format::bedgraph:
            return std::unique_ptr<SignalReader>(open_bedgraph(resource));
        case Format::wig:
            return std::unique_ptr<SignalReader>(open_wig(resource));
        case Format::bigwig:
            return std::unique_ptr<SignalReader>(open_bigwig(resource));
        case Format::bigbed:
            return std::unique_ptr<FeatureReader>(open_bigbed(resource));
        case Format::cytoband:
            return std::unique_ptr<FeatureReader>(open_cytoband(resource));
        case Format::bedpe:
            return std::unique_ptr<InteractionReader>(open_bedpe(resource));
        case Format::interact:
            return std::unique_ptr<InteractionReader>(open_interact(resource));
        case Format::genepred:
            return std::unique_ptr<FeatureReader>(open_genepred(resource));
        case Format::psl:
            return std::unique_ptr<FeatureReader>(open_psl(resource));
        case Format::paf:
            return std::unique_ptr<FeatureReader>(open_paf(resource));
        case Format::narrowpeak:
        case Format::broadpeak:
            return std::unique_ptr<FeatureReader>(open_peak(resource));
        case Format::unknown:
            break;
    }
    throw Error(ErrorCode::unsupported_format, "unsupported or unknown genomics format: " + resource.uri);
}

}  // namespace igv
