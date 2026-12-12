# Frozen short-read intron candidates

`idiffir-discover` freezes the union of positive-length gaps between adjacent exons of the same transcript and exact CIGAR `N` intervals meeting a study's read-support policy. An event is a candidate intron at an assembly, sequence, interval and strand. Excision support counts alignment records. Retention, transcript abundance, treatment effects and statistical significance require separate evidence.

```sh
idiffir-discover build study.json frozen-catalog
idiffir-discover verify frozen-catalog
```

Both commands print the catalog ID. Build requires a new destination and atomically publishes after reading back all four tables. Verify checks the published bundle offline. The Python interface is `iDiffIR.discovery_catalog.read_catalog(Path("frozen-catalog"))`, returning a validated manifest and a dictionary of Polars DataFrames.

## Operation diagnostics

Successful operations emit one `idiffir_discovery_completed` event with `command` (`build` or `verify`) and the verified `catalog_id`. Failed operations emit one `idiffir_discovery_failed` event with `command` and `error_type`; raw exception messages are kept on human-readable stderr rather than duplicated into structured fields, and failures before a catalog is verified do not invent a catalog ID. Help and usage errors are not scientific operations and emit neither terminal event. Event emission is non-exporting by default and failure-isolated: disabled or broken diagnostics do not change command output, artifacts, exceptions, or exit status.

Set `IDIFFIR_CONSOLE_LOGGING=true` to render these structured events locally. Discovery console diagnostics go to stderr, leaving stdout as exactly the catalog ID and newline on success and empty on expected failure. `LOGFIRE_*` and OTLP environment settings cannot enable export unless `IDIFFIR_SEND_TO_LOGFIRE=true` is explicitly configured; no collector is required.

## Declare the inputs

Paths resolve relative to the study JSON. Use the exact FASTA, BAM and BAI/CSI file SHA-256 values and the SHA-256 of each contig's uppercase sequence bytes (without FASTA formatting). The following template uses angle-bracket placeholders. Policy numbers illustrate a synthetic study. Select and record thresholds before examining held-out data.

```json
{
  "schema_version": "1.0.0",
  "mode": "descriptive",
  "reference": {
    "assembly": "study:assembly-release",
    "fasta": "reference.fa",
    "fasta_sha256": "<file sha256>",
    "contigs": [
      {"id":"chr1","length":300,"sha256":"<sequence sha256>","aliases":["1"]}
    ]
  },
  "annotation": null,
  "samples": [
    {"sample_id":"lib-A","specimen_id":"donor-A","library_id":"prep-A",
     "role":"discovery","bam":"A.bam","bam_sha256":"<file sha256>",
     "index":"A.bam.bai","index_sha256":"<file sha256>",
     "aligner":"<aligner>","alignment_provenance":"<pipeline run identity>"}
  ],
  "policy": {
    "strand":"unstranded","unique_mapping":"nh1","min_mapq":20,
    "min_anchor":8,"min_observations":2,"min_specimens":1
  }
}
```

Supply a GTF/GFF3 as `annotation: {"path":"genes.gff3","sha256":"<file sha256>","assembly":"study:assembly-release","release":"<release>"}`. The build reconciles every feature against the reference length and explicit alias map. Each index is hash-pinned and opened explicitly. Discovery scans every record in coordinate order, followed by the unplaced tail. An indexed traversal of each BAM contig must retrieve the same ordered mapped record offsets as the sequential scan. This verifies operational recovery at full-contig scope. An absent contig is visible in the per-library dictionary, distinct from a scanned contig with zero supporting observations. A supplied BAM M5 is verified against FASTA sequence bytes. A BAM lacking M5 contributes name-and-length evidence. Both original and canonical contig names are recorded.

The default descriptive mode permits an unknown upstream index history. An inductive study must declare a per-discovery-library `alignment_recipe` with aligner `version`, ordered argument strings in `parameters`, `reference_index_sha256`, nullable `annotation_sha256`, and a complete `junction_specimens` list for prior junction learning. An empty list asserts that no specimens contributed prior junctions. Only discovery specimens may occur there. Record the actual aligner index or a reproducibly hashed index inventory. Record each independent specimen once across split roles. Samples with `role: "held_out"` participate in split validation only. Their files are never opened and their identities do not enter the frozen product. Recipe entries are study-provided provenance, and an incorrect upstream declaration can invalidate an inductive interpretation. Catalog-level masking of a fixed BAM cannot remove information used when that BAM was aligned.

## Interpret the tables

| Table | Row and interpretation |
| --- | --- |
| events.parquet | One admitted strand-resolved or unresolved interval, 0-based half-open. `annotated` and `alignment_discovered` are independent. An annotation-only candidate stays even if no discovery library contains that contig. |
| associations.parquet | One source-supported transcript exon-gap membership per event/release/gene/transcript. A known transcript may have a null gene. An event without a supported membership has no links. |
| support.parquet | One candidate and contributing library, including candidates below admission. `raw` counts exact skips after record-level eligibility. `passing` also requires the minimum anchor on both sides of the same skip in the same record. `short_anchor` is the difference. |
| audit.parquet | Every annotated or observed candidate. Counts aggregate per library, and `supporting_specimens` counts distinct specimens with passing support. Selection records admission or the first failing minimum. |

A mapped primary record must be QC-passing, nonduplicate, meet the chosen MAPQ (255 is unavailable), and carry exactly one integer NH=1. In `xs` mode a single valid XS:A:+ or XS:A:- is required. Confirm that the aligner produces gene-relative strand in that tag and the documented NH semantics. Unstranded records only support `.`. The scan reports mutually exclusive rejection counts in the manifest. A proper-pair flag is optional; two eligible mates are two records. Anchors sum immediately contiguous M, = and X operations. Any other operation interrupts the anchor. D moves the reference cursor but creates no splice candidate. Body alignment alone supplies no boundaries.

A GFF3 exon Parent must resolve to a declared transcript ID. GTF exon transcript_id supplies membership directly. Repeated identical exon coordinates are deduplicated. Overlapping distinct exons and models with fewer than two exons are audited and excluded. A gene-only group cannot supply an exon-gap transcript. Unresolved gene parents produce nullable links and an audit count. Unsupported exon parent references count per unresolved membership. Adjacent exons having no intervening base create no intron.

An exact annotated match requires equal endpoints and strand. `coordinate_only` identifies an annotated interval with a different strand state; its transcript support stays separate. `absent_from_release` is specific to the supplied annotation. `not_assessed` accompanies a missing annotation. These statuses describe catalog ascertainment.

Event IDs hash the compact UTF-8 JSON array `["idiffir-intron-v1",assembly,contig,sequence_sha256,start0,end0,strand]`; family IDs use `idiffir-intron-family-v1` and omit strand. The catalog ID covers the discovery inputs, policies, executable identity, scan and rejection receipts, and logical table digests. Each table also carries an encoded file SHA-256. The reader bounds support by the eligible record population. Each record has one contig and strand and may support multiple disjoint skips. Overlapping skip intervals on that same record are physically impossible. Offline verification detects internal inconsistency and content changes relative to a trusted catalog ID. A party with control of the inputs and receipts can create another internally consistent catalog. Retain the accepted catalog ID and immutable source manifests independently.

The study manifest and tables define the 1.0.0 product. The implementation uses private, hash-verified local copies of all discovery files and streams the annotation twice to resolve exon parents independently of feature order. Transcript exon coordinates and sparse observed candidate/library pairs are held in memory. Allocate temporary disk for the input snapshot. Resource limits for production cohorts require measurement.
