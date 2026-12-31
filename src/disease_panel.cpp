#include <bamseek/disease_panel.hpp>
#include <bamseek/evidence.hpp>

#include <algorithm>
#include <array>
#include <set>
#include <tuple>

namespace bamseek {
namespace {

VariantQuery hotspot(const char* gene, const char* protein, const char* coding, const char* contig,
                     const std::int64_t one_based_position, const char* reference, const char* alternate,
                     const char* type = "hotspot") {
    const std::string label = std::string(gene) + ' ' + protein;
    return {label, contig, one_based_position - 1, reference, alternate, gene, {}, coding, protein, type};
}

const VariantQuery braf = hotspot("BRAF", "p.V600E", "c.1799T>A", "7", 140453136, "A", "T");
const VariantQuery myd88 = hotspot("MYD88", "p.L265P", "c.794T>C", "3", 38182641, "T", "C");
const VariantQuery notch1 = hotspot("NOTCH1", "p.P2514fs*4", "c.7541_7542delCT", "9", 139390648,
    "CAG", "C", "frameshift deletion");
const VariantQuery sf3b1 = hotspot("SF3B1", "p.K700E", "c.2098A>G", "2", 198266834, "T", "C");
const VariantQuery map2k1_k57n = hotspot("MAP2K1", "p.K57N", "c.171G>T", "15", 66727455, "G", "T");
const VariantQuery map2k1_p124s = hotspot("MAP2K1", "p.P124S", "c.370C>T", "15", 66729162, "C", "T");
const VariantQuery stat3_y640f = hotspot("STAT3", "p.Y640F", "c.1919A>T", "17", 40474482, "T", "A");
const VariantQuery stat3_d661y = hotspot("STAT3", "p.D661Y", "c.1981G>T", "17", 40474420, "C", "A");
const VariantQuery jak2_v617f = hotspot("JAK2", "p.V617F", "c.1849G>T", "9", 5073770, "G", "T");
const VariantQuery jak2_ex12 = hotspot("JAK2 (ex12)", "p.N542_E543del", "c.1624_1629delAATGAA", "9",
    5070034, "AAATGAA", "A", "in-frame deletion");
const VariantQuery mpl = hotspot("MPL", "p.W515L", "c.1544G>T", "1", 43815009, "G", "T");
const VariantQuery calr = hotspot("CALR (ex9)", "p.L367fs*46", "c.1092_1143del52", "19", 13054571,
    "GCTTAAGGAGGAGGAAGAAGACAAGAAACGCAAAGAGGAGGAGGAGGCAGAGG", "G", "frameshift deletion");
const VariantQuery csf3r = hotspot("CSF3R", "p.T618I", "c.1853C>T", "1", 36933434, "G", "A");
const VariantQuery abl = hotspot("ABL1", "p.T315I", "c.944C>T", "9", 133748283, "C", "T");
const VariantQuery kit = hotspot("KIT", "p.D816V", "c.2447A>T", "4", 55599321, "A", "T");

}  // namespace

const std::vector<DiseasePanelGroup>& disease_panel_groups() {
    static const std::vector<DiseasePanelGroup> groups{
        {"NHL", {braf, myd88}, {}},
        {"CLL or MCL", {braf, myd88, notch1, sf3b1},
            "TP53 whole-gene review is pipeline-managed and is not a manual hotspot check."},
        {"Myeloma", {braf}, {}},
        {"LPL / Waldenstrom", {myd88}, {}},
        {"Hairy cell leukemia", {braf}, {}},
        {"Hairy cell variant", {map2k1_k57n, map2k1_p124s}, {}},
        {"T-LGL or neutropenia", {stat3_y640f, stat3_d661y}, {}},
        {"MPN", {jak2_v617f, jak2_ex12, mpl, calr}, {}},
        {"MPN with neutrophilia", {jak2_v617f, jak2_ex12, mpl, calr, csf3r}, {}},
        {"CML or Ph+ BALL on TKI", {abl}, {}},
        {"Mastocytosis, core-binding-factor leukemia, or eosinophilia", {kit}, {}},
    };
    return groups;
}

std::vector<VariantQuery> unique_disease_panel_variants() {
    std::vector<VariantQuery> result;
    std::set<std::tuple<std::string, std::int64_t, std::string, std::string>> seen;
    for (const auto& group : disease_panel_groups()) {
        for (const auto& variant : group.variants) {
            if (seen.emplace(variant.contig, variant.position, variant.reference, variant.alternate).second) {
                result.push_back(variant);
            }
        }
    }
    return result;
}

std::optional<std::string> disease_panel_build_error(const std::vector<igv::SequenceInfo>& sequences) {
    // Keep the panel chromosome lengths in sync with the standalone scripts.
    static constexpr std::array<std::pair<const char*, std::int64_t>, 9> lengths{{
        {"1", 249250621}, {"2", 243199373}, {"3", 198022430}, {"4", 191154276}, {"7", 159138663},
        {"9", 141213431}, {"15", 102531392}, {"17", 81195210}, {"19", 59128983},
    }};
    for (const auto& [chromosome, expected] : lengths) {
        const auto name = resolve_contig_name(sequences, chromosome);
        if (!name) continue;
        const auto sequence = std::find_if(sequences.begin(), sequences.end(), [&](const auto& entry) { return entry.name == *name; });
        if (sequence != sequences.end() && sequence->length != expected) {
            return "The disease panel requires a GRCh37/hg19 BAM, but " + *name + " is " + std::to_string(sequence->length)
                + " bases long in this BAM and " + std::to_string(expected) + " in GRCh37.";
        }
    }
    return std::nullopt;
}

}  // namespace bamseek
