#include <bamseek/genome_tracks.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

bool fail(const std::string& message) {
    std::cerr << message << '\n';
    return false;
}

void write(const std::filesystem::path& path, const std::string& text) {
    std::ofstream out(path, std::ios::binary);
    out << text;
}

bool reference_tests(const std::filesystem::path& directory) {
    // 20 bases per line; the .fai lists name, length, offset, bases per line, bytes per line.
    const std::string sequence = "acgtACGTNNacgtACGTTT" "GGGGCCCCAAAATTTTacgt";
    write(directory / "ref.fa", ">chr9\n" + sequence.substr(0, 20) + "\n" + sequence.substr(20) + "\n");
    write(directory / "ref.fa.fai", "chr9\t40\t6\t20\t21\n");
    const bamseek::ReferenceSequence reference((directory / "ref.fa").string());
    if (reference.bases("chr9", 0, 4) != "ACGT") return fail("FASTA bases should be upper-cased");
    if (reference.bases("9", 18, 24) != "TTGGGG") return fail("Contig aliases should resolve across line breaks");
    if (reference.bases("chr9", 36, 99) != "ACGT") return fail("Requests past the contig end should be clipped");
    try {
        (void)reference.bases("chr2", 0, 4);
        return fail("Unknown contigs should be rejected");
    } catch (const std::invalid_argument&) {
    }
    try {
        bamseek::ReferenceSequence rejected("http://example.org/hg19.2bit");
        return fail("Plain HTTP references should be rejected");
    } catch (const std::invalid_argument&) {
    }
    return true;
}

bool gene_tests(const std::filesystem::path& directory) {
    // UCSC table dump (leading bin column, name2 in column 13) and a refFlat line.
    write(directory / "genes.txt",
          "585\tNM_004972.4\tchr9\t+\t4985032\t5128183\t5021987\t5126791\t3\t4985032,5072491,5126409,"
          "\t4985245,5072626,5128183,\t0\tJAK2\tcmpl\tcmpl\t-1,0,0,\n"
          "586\tNR_000001.1\tchr9\t-\t100\t200\t200\t200\t1\t100,\t200,\t0\tMIR1\tnone\tnone\t-1,\n"
          "TP53\tNM_000546\tchr17\t-\t7571719\t7590868\t7572926\t7579912\t2\t7571719,7590694,\t7573008,7590868,\n");
    const auto cache = directory / "genes.cache";
    const auto genes = bamseek::GeneAnnotations::load((directory / "genes.txt").string(), cache.string());
    if (genes.size() != 3) return fail("All three transcripts should load");
    const auto jak2 = genes.overlapping("9", 5073769, 5073770);
    if (jak2.size() != 1 || jak2.front()->gene != "JAK2" || jak2.front()->transcript != "NM_004972.4"
        || jak2.front()->reverse || jak2.front()->exons.size() != 3 || jak2.front()->coding_start != 5021987) {
        return fail("JAK2 should be found at V617F with its symbol, strand, exons, and CDS");
    }
    if (!genes.overlapping("chr9", 5200000, 5300000).empty()) return fail("No gene should overlap an empty region");
    const auto tp53 = genes.find("tp53");
    if (!tp53 || tp53->contig != "chr17" || !tp53->reverse || tp53->start != 7571719) return fail("Gene symbol lookup failed");
    const auto by_accession = genes.find("NM_004972");
    if (!by_accession || by_accession->gene != "JAK2") return fail("Accession lookup should ignore the version");
    if (genes.find("NOT_A_GENE")) return fail("Unknown names should not match");
    if (genes.overlapping("chr9", 150, 151).front()->gene != "MIR1") return fail("Non-coding name2 should be used");
    const auto cached = bamseek::GeneAnnotations::load(cache.string());
    if (cached.size() != 3 || !cached.find("JAK2")) return fail("The cache file should reload the same transcripts");
    return true;
}

}  // namespace

int main() {
    const auto directory = std::filesystem::temp_directory_path() / "bam_seek_genome_tracks_test";
    std::filesystem::remove_all(directory);
    std::filesystem::create_directories(directory);
    const bool ok = reference_tests(directory) && gene_tests(directory);
    std::filesystem::remove_all(directory);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
