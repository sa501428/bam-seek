#include <bamseek/disease_panel.hpp>

#include <cstdlib>
#include <iostream>
#include <set>
#include <tuple>

int main() {
    const auto& groups = bamseek::disease_panel_groups();
    const auto unique = bamseek::unique_disease_panel_variants();
    if (groups.size() != 11 || unique.size() != 15) {
        std::cerr << "Unexpected disease group or unique hotspot count\n";
        return EXIT_FAILURE;
    }
    std::set<std::string> diseases;
    for (const auto& group : groups) diseases.insert(group.disease);
    if (!diseases.contains("NHL") || !diseases.contains("CLL or MCL")
        || !diseases.contains("MPN with neutrophilia")) {
        std::cerr << "Required disease groups are missing\n";
        return EXIT_FAILURE;
    }
    const auto find = [&unique](const std::string& gene, const std::string& coding) {
        for (const auto& variant : unique) {
            if (variant.gene == gene && variant.coding_change == coding) return &variant;
        }
        return static_cast<const bamseek::VariantQuery*>(nullptr);
    };
    const auto* notch1 = find("NOTCH1", "c.7541_7542delCT");
    const auto* jak2_ex12 = find("JAK2 (ex12)", "c.1624_1629delAATGAA");
    const auto* calr = find("CALR (ex9)", "c.1092_1143del52");
    const auto* abl = find("ABL1", "c.944C>T");
    if (notch1 == nullptr || notch1->position != 139390647 || notch1->reference != "CAG" || notch1->alternate != "C"
        || jak2_ex12 == nullptr || jak2_ex12->position != 5070033
        || jak2_ex12->reference != "AAATGAA" || jak2_ex12->alternate != "A"
        || calr == nullptr || calr->position != 13054570 || calr->reference.size() != 53 || calr->alternate != "G"
        || abl == nullptr || abl->position != 133748282 || abl->reference != "C" || abl->alternate != "T") {
        std::cerr << "A fixed hg19 deletion or strand-aware allele is incorrect\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
