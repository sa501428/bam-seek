#include "igv/assembly.hpp"

#include <algorithm>
#include <array>
#include <string>
#include <string_view>

#include "internal.hpp"

namespace igv {
namespace {

using Entry = std::pair<std::string_view, std::int64_t>;

constexpr std::array<Entry, 25> hg19{{
    {"chr1",249250621},{"chr2",243199373},{"chr3",198022430},{"chr4",191154276},
    {"chr5",180915260},{"chr6",171115067},{"chr7",159138663},{"chr8",146364022},
    {"chr9",141213431},{"chr10",135534747},{"chr11",135006516},{"chr12",133851895},
    {"chr13",115169878},{"chr14",107349540},{"chr15",102531392},{"chr16",90354753},
    {"chr17",81195210},{"chr18",78077248},{"chr19",59128983},{"chr20",63025520},
    {"chr21",48129895},{"chr22",51304566},{"chrX",155270560},{"chrY",59373566},{"chrM",16571}
}};

constexpr std::array<Entry, 25> hg38{{
    {"chr1",248956422},{"chr2",242193529},{"chr3",198295559},{"chr4",190214555},
    {"chr5",181538259},{"chr6",170805979},{"chr7",159345973},{"chr8",145138636},
    {"chr9",138394717},{"chr10",133797422},{"chr11",135086622},{"chr12",133275309},
    {"chr13",114364328},{"chr14",107043718},{"chr15",101991189},{"chr16",90338345},
    {"chr17",83257441},{"chr18",80373285},{"chr19",58617616},{"chr20",64444167},
    {"chr21",46709983},{"chr22",50818468},{"chrX",156040895},{"chrY",57227415},{"chrM",16569}
}};

constexpr std::array<Entry, 22> mm9{{
    {"chr1",197195432},{"chr2",181748087},{"chr3",159599783},{"chr4",155630120},
    {"chr5",152537259},{"chr6",149517037},{"chr7",152524553},{"chr8",131738871},
    {"chr9",124076172},{"chr10",129993255},{"chr11",121843856},{"chr12",121257530},
    {"chr13",120284312},{"chr14",125194864},{"chr15",103494974},{"chr16",98319150},
    {"chr17",95272651},{"chr18",90772031},{"chr19",61342430},{"chrX",166650296},
    {"chrY",15902555},{"chrM",16300}
}};

constexpr std::array<Entry, 22> mm10{{
    {"chr1",195471971},{"chr2",182113224},{"chr3",160039680},{"chr4",156508116},
    {"chr5",151834684},{"chr6",149736546},{"chr7",145441459},{"chr8",129401213},
    {"chr9",124595110},{"chr10",130694993},{"chr11",122082543},{"chr12",120129022},
    {"chr13",120421639},{"chr14",124902244},{"chr15",104043685},{"chr16",98207768},
    {"chr17",94987271},{"chr18",90702639},{"chr19",61431566},{"chrX",171031299},
    {"chrY",91744698},{"chrM",16299}
}};

template <std::size_t N>
std::vector<SequenceInfo> to_sequences(const std::array<Entry, N>& source) {
    std::vector<SequenceInfo> result;
    result.reserve(source.size());
    for (const auto& [name, length] : source) result.push_back({std::string(name), length});
    return result;
}

Attributes standard_aliases(const std::vector<SequenceInfo>& sequences) {
    Attributes aliases;
    for (const auto& sequence : sequences) {
        if (sequence.name.starts_with("chr")) aliases.emplace(sequence.name.substr(3), sequence.name);
    }
    aliases["MT"] = "chrM";
    aliases["M"] = "chrM";
    return aliases;
}

}  // namespace

Assembly::Assembly(std::string id, std::vector<SequenceInfo> sequences, Attributes aliases)
    : id_(std::move(id)), sequences_(std::move(sequences)), aliases_(std::move(aliases)) {
    if (id_.empty()) throw Error(ErrorCode::invalid_argument, "assembly id cannot be empty");
    if (sequences_.empty()) throw Error(ErrorCode::invalid_argument, "assembly must contain sequences");
}

std::optional<std::int64_t> Assembly::length(std::string_view contig) const {
    const auto canonical = canonical_name(contig);
    const auto it = std::find_if(sequences_.begin(), sequences_.end(), [&](const SequenceInfo& sequence) {
        return sequence.name == canonical;
    });
    return it == sequences_.end() ? std::nullopt : std::optional<std::int64_t>(it->length);
}

std::string Assembly::canonical_name(std::string_view contig) const {
    const auto alias = aliases_.find(contig);
    return alias == aliases_.end() ? std::string(contig) : alias->second;
}

Assembly Assembly::builtin(std::string_view id) {
    std::vector<SequenceInfo> sequences;
    if (id == "hg19") sequences = to_sequences(hg19);
    else if (id == "hg38") sequences = to_sequences(hg38);
    else if (id == "mm9") sequences = to_sequences(mm9);
    else if (id == "mm10") sequences = to_sequences(mm10);
    else throw Error(ErrorCode::not_found, "unknown built-in assembly: " + std::string(id));
    return Assembly(std::string(id), sequences, standard_aliases(sequences));
}

Assembly Assembly::from_chrom_sizes(const Resource& resource, std::string id) {
    auto file = detail::open_hts(resource);
    detail::KString line;
    std::vector<SequenceInfo> sequences;
    while (hts_getline(file.get(), KS_SEP_LINE, line.get()) >= 0) {
        const auto value = line.view();
        if (value.empty() || value.front() == '#') continue;
        const auto fields = detail::split(value, '\t');
        if (fields.size() < 2) {
            throw Error(ErrorCode::malformed_data, "chrom.sizes record requires two columns");
        }
        sequences.push_back({std::string(fields[0]), detail::parse_integer<std::int64_t>(fields[1], "length")});
    }
    if (id.empty()) id = resource.uri;
    return Assembly(std::move(id), std::move(sequences));
}

}  // namespace igv
