# igv-cpp

`igv-cpp` is a C++20 library for repeatedly querying common genomics files from local storage or public HTTP(S) URLs. It takes its format compatibility target from the IGV Java source in this repository, but contains no visualization or session-state code.

Records and query intervals use zero-based, half-open coordinates. Readers are reusable: opening a BAM, bigWig, or other indexed resource parses and retains its header/index state, while each `get()` call returns records overlapping a different locus. Feature, signal, and interaction readers also provide a bounded `read_all(max_records)` operation for consumers that need a whole-resource view; its `RecordBatch::truncated` flag reports when the limit was reached.

## Implemented formats

| Family | Formats | Random access |
|---|---|---|
| Reference | FASTA/FAI, BGZF FASTA/FAI/GZI, UCSC 2bit | Native indexes |
| Alignment | SAM, BAM, CRAM | BAI, CSI, CRAI through HTSlib; safe sequential fallback |
| Variant | VCF, gVCF, BCF | TBI/CSI through HTSlib; safe sequential fallback |
| Annotation | BED3–BED12, UCSC cytoband, narrow/broad/gappedPeak, GFF2/GFF3/GTF, genePred/refFlat, PSL/PSLX, PAF, bigBed | TBI/CSI where applicable or native cirTree; safe sequential fallback |
| Signal | Wiggle fixedStep/variableStep, bedGraph, bigWig | TBI/CSI where applicable or native cirTree; safe sequential fallback |
| Interaction | BEDPE, UCSC interact | Reusable sequential queries preserving both anchors |

bigBed autoSQL custom fields are retained in `Feature::attributes`. SAM optional fields and VCF INFO/FORMAT/sample fields are retained in typed record collections as well as a lossless textual record representation.

Built-in primary chromosome dictionaries are provided for `hg19`, `hg38`, `mm9`, and `mm10`. Any assembly can be supplied with a standard `chrom.sizes` resource, and reference bases remain external FASTA or 2bit resources rather than being copied into the repository.

## Example

```cpp
#include <igv/igv.hpp>

auto reader = igv::open_bigwig({
    .uri = "https://example.org/sample.bigWig",
});

auto first = reader->get({"chr1", 1'000'000, 1'010'000});
auto second = reader->get({"chr7", 55'000'000, 55'100'000});
auto overview = reader->read_all(1'000'000);
```

For CRAM, set `Resource::reference_uri`. For nonstandard index locations, set `Resource::index_uri`. Public HTTP servers must support byte-range requests for indexed binary access.

## Build

The current Unix build requires CMake 3.24+, a C++20 compiler, HTSlib 1.17+, zlib, and pkg-config.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
cmake --install build --prefix /desired/prefix
```

Set `IGVCPP_BUILD_BENCHMARKS=ON` to build `igv_cpp_query_benchmark`, which measures repeated locus queries against one open reader.

The detailed [testing guide](TESTING.md) covers unit and sanitizer runs, C++ versus IGV Java differential checks, checksum-pinned ENCODE datasets, direct HTTP queries, and comparable repeated-query speed tests.

Consumers can use `find_package(igv-cpp CONFIG REQUIRED)` and link `igv::igv`.

## Scope

IGV sessions, preferences, rendering, cloud-provider authentication, and IGV-specific legacy formats are intentionally excluded. The remaining commonly used annotation and interaction formats are tracked in [formats.yaml](formats.yaml).
