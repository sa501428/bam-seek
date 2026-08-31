#include <bamseek/external_resources.hpp>

#include <iostream>
#include <string>

int main() {
    const bamseek::VariantQuery snv{"SECRET_SAMPLE_42 /private/sample.bam free text", "chr7", 140453135,
        "A", "T", "BRAF", "ENST00000288602", "c.1799T>A", "p.V600E", "MISSENSE"};
    if (bamseek::external_variant_identifier(snv) != "chr7:140453136 A>T"
        || bamseek::grch37_hgvsg(snv) != "7:g.140453136A>T") {
        std::cerr << "SNV identifiers are incorrect\n";
        return 1;
    }
    const auto links = bamseek::external_resource_links(snv);
    if (links.size() != 7) {
        std::cerr << "Expected all seven external providers\n";
        return 1;
    }
    for (const auto& link : links) {
        if (link.url.find("SECRET_SAMPLE_42") != std::string::npos
            || link.url.find("sample.bam") != std::string::npos
            || link.identifier.find("SECRET_SAMPLE_42") != std::string::npos) {
            std::cerr << "A provider link leaked original source text\n";
            return 1;
        }
    }
    if (!links[5].enabled || links[5].url.find("BRAF:p.V600E") == std::string::npos) {
        std::cerr << "Usable missense consequence should enable ProtVar\n";
        return 1;
    }
    if (links[2].url.find("tumorType") != std::string::npos) {
        std::cerr << "OncoKB link must not include tumor type\n";
        return 1;
    }
    if (bamseek::grch37_hgvsg({{}, "1", 99, "ATC", "A"}) != "1:g.101_102del"
        || bamseek::grch37_hgvsg({{}, "1", 99, "A", "ATC"}) != "1:g.100_101insTC"
        || bamseek::grch37_hgvsg({{}, "1", 99, "AC", "GT"}) != "1:g.100_101delinsGT") {
        std::cerr << "Indel or delins HGVSg construction is incorrect\n";
        return 1;
    }
    auto non_missense = snv;
    non_missense.variant_type = "stop_gained";
    const auto disabled = bamseek::external_resource_links(non_missense)[5];
    if (disabled.enabled || disabled.disabled_reason.empty() || !disabled.url.empty()) {
        std::cerr << "ProtVar should explain why non-missense variants are disabled\n";
        return 1;
    }
    return 0;
}
