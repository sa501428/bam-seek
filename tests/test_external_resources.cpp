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
    if (links.size() != 10) {
        std::cerr << "Expected all ten external providers\n";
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
    if (links[7].identifier != "7:140453136:A:T(GRCh37)"
        || links[7].url.find("SECRET_SAMPLE_42") != std::string::npos) {
        std::cerr << "ClinVar must use only the explicit GRCh37 genomic allele\n";
        return 1;
    }
    if (!links[8].enabled || links[8].identifier != "BRAF:MUT=V600E"
        || links[8].url.find("tumorType") != std::string::npos) {
        std::cerr << "cBioPortal exact protein lookup is incorrect\n";
        return 1;
    }
    if (links[9].provider != "PubMed literature search"
        || links[9].identifier != "BRAF p.V600E"
        || links[9].note.find("not curated variant evidence") == std::string::npos) {
        std::cerr << "PubMed must be clearly labeled as a literature search\n";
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
    auto codon_only = snv;
    codon_only.protein_change = "p.Val600?complex";
    const auto codon_link = bamseek::external_resource_links(codon_only)[8];
    if (!codon_link.enabled || codon_link.identifier != "BRAF:MUT=V600"
        || codon_link.note.find("codon fallback") == std::string::npos) {
        std::cerr << "cBioPortal should use a labeled fallback for a clear codon\n";
        return 1;
    }
    auto no_protein = snv;
    no_protein.protein_change.clear();
    const auto no_protein_links = bamseek::external_resource_links(no_protein);
    if (no_protein_links[8].enabled || no_protein_links[8].disabled_reason.empty()
        || no_protein_links[9].identifier != "7:g.140453136A>T") {
        std::cerr << "Missing protein annotation should disable cBioPortal and use HGVSg for PubMed\n";
        return 1;
    }
    return 0;
}
