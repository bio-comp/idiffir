# Frozen-catalog read-level cohort measurement

`idiffir-measure` measures every admitted family in a frozen `idiffir-discovery` 1.0.0 catalog across a declared sample cohort. It does not rediscover events, estimate retention fractions, test significance, or make biological adequacy judgments.

```sh
measurement_id=$(idiffir-measure build frozen-catalog samples.json measurements)
idiffir-measure verify measurements
idiffir-measure verify measurements --expected-id "$measurement_id"
```

The Python reader works in a fresh process using only the bundle:

```python
from pathlib import Path
from iDiffIR.measurement_bundle import read_measurements

manifest, tables = read_measurements(Path("measurements"), expected_id=measurement_id)
```

Success writes only the measurement ID and newline to stdout. Invalid input or verification failure exits nonzero. Console diagnostics are disabled by default; set `IDIFFIR_CONSOLE_LOGGING=true` to emit sanitized structured events to stderr. Diagnostics cannot change scientific output or identity and remain non-exporting unless separately configured.

## Complete artificial example

First create the frozen catalog with `idiffir-discover` as described in `docs/discovery.md`. The following `samples.json` is a complete measurement plan shape; replace the angle-bracket values with the pinned catalog ID and actual file SHA-256 receipts. Paths are resolved relative to `samples.json`.

```json
{
  "schema_version": "1.0.0",
  "expected_catalog_id": "<frozen catalog ID>",
  "reference": {
    "assembly": "fixture:toy-v1",
    "fasta": "reference.fa",
    "fasta_sha256": "<FASTA file SHA-256>",
    "contigs": [
      {"id": "toy", "length": 300, "sha256": "<uppercase sequence SHA-256>", "aliases": []}
    ]
  },
  "samples": [
    {
      "sample_id": "held-out-A",
      "specimen_id": "specimen-A",
      "library_id": "library-A",
      "role": "held_out",
      "bam": "A.bam",
      "bam_sha256": "<BAM SHA-256>",
      "index": "A.bam.bai",
      "index_sha256": "<BAI SHA-256>",
      "aligner": "example-aligner",
      "alignment_provenance": "artificial replay fixture"
    }
  ],
  "policy": {
    "strand": "unstranded",
    "count_unit": "alignment_record",
    "unique_mapping": "nh1",
    "min_mapq": 20,
    "min_skip_anchor": 8,
    "min_boundary_anchor": 1,
    "min_informative_records": 6
  }
}
```

Then run `idiffir-measure build frozen-catalog samples.json measurements`. Every policy field is required. The plan is strict: unknown fields, booleans in numeric fields, nonfinite values, fragment/mate-collapse modes, RF/FR/XS-required profiles, SAM, and CRAM are rejected. Discovery-role rows must exactly match their frozen identity and provenance. Held-out rows cannot overlap discovery specimens, libraries, samples, or BAM content. Distinct libraries from one specimen remain linked; no new independence claim is made.

The producer verifies the complete catalog and caller pin before opening sample inputs. It validates the actual FASTA, BAM/header/index agreement, coordinate ordering, BAI or CSI retrieval, and source/copied hashes. Private verified snapshots are measured once per sample. The output embeds a byte-for-byte snapshot of the validated catalog manifest and its four tables.

## Evidence semantics

Coordinates are zero-based half-open `[start0,end0)` in the product and are converted to the historical scalar API's one-based closed coordinates only at that boundary. Only primary mapped, nonduplicate, QC-passing alignment records with MAPQ other than 255 at or above the cutoff and exactly one integer `NH=1` are eligible. Secondary, supplementary, unmapped, duplicate, and QC-failed records have mutually exclusive terminal rejection reasons. Repeated QNAMEs and mates remain separate records. XS and reverse flags do not assign evidence in unstranded mode.

For each family and sample, one eligible record contributes at most once per channel:

- **Raw exact skip:** one CIGAR `N` equals the family body. A **passing skip** also has the required contiguous `M`/`=`/`X` anchor on both sides of that same N. Insertions, deletions, clipping, padding, and another N interrupt anchors. Reciprocal short anchors cannot be pooled into a pass.
- **Body depth:** only aligned `M`/`=`/`X` read-bases contribute. Insertions bridge aligned positions; padding, D and N split blocks and contribute no depth. `aligned_read_bases` is the integral over the entire body. `body_length`, `assessed_bases`, and `effective_bases` are the geometric unmasked length for every present contig; `covered_bases` counts positions with positive depth. `mean_depth = aligned_read_bases / body_length`. For example, 5M at 108 on a present 20-base body gives assessed=20, effective=20, covered=5 and mean=1/4; an all-zero body gives 20,20,0 and mean0. Following SAM v1.6 §1.4, `H` may occur only at an outer end and `S` only at an end, including inside that outer `H`; internal `H` or `S` is invalid. Every mapped record's CIGAR, positive operation lengths, coordinates and reference extent are validated before eligibility-based skipping, and the eligible geometry is reused across overlapping families.
- **Crossings and spans:** continuous blocks with the required aligned reference anchor on each side of an edge supply left/right crossings. Their union and intersection are retained separately. One block covering the entire body is a complete span even without a crossing.
- **Deletions:** overlapping and complete-covering D intervals are separate from N skips. A deletion jointly observed with a crossing or span is marked as mixed evidence.
- **Informative denominator:** the record union of raw exact N, left crossing, right crossing, and complete span. Body-only and deletion-only records are not informative. Exact per-record channel bitmasks are retained as canonical nonempty `[mask,count]` pairs in `channel_mask_counts`, so channel totals and joint counts are independently verifiable.

Technical support compares only this denominator with `min_informative_records`; the separate `adequacy` field is nullable and records insufficient/sufficient without conflating the raw support reason. A present all-zero family has numeric zeros and a full zero-depth run. Positive evidence below the threshold retains every raw value and is `insufficient`. At or above the threshold is `sufficient`. A missing contig has null measured counts/depths/assessment/adequacy, `missing_contig` reason, and no runs, while retaining geometric body length. These states do not assess biological interpretation.

## Tables and replay limits

- `samples.parquet`: every requested sample, declared spelling, provenance, input hashes, and reference/header evidence.
- `assessments.parquet`: exactly admitted event × sample, linked to its pooled family measurement. Strand-specific channels and transcript donor/acceptor are null with an explicit unstranded attribution status. Opposite-strand and shared-endpoint context comes from the catalog; exon overlap, antisense context, and alternative transcript ends remain unassessed.
- `evidence.parquet`: exactly distinct admitted family × sample, including missing cells, with pooled channels, units, denominator, joint masks, support states, and coverage summaries.
- `coverage.parquet`: canonical maximal constant-depth runs keyed by family, sample, and start. Present bodies are tiled exactly, including zero gaps.
- `audit.parquet`: per-sample eligible/excluded totals, exact reconciliation, per-contig evidence, sequential/indexed record receipts, and bounded operation counts. `whole_file_hashes` counts actual successful BAM/index digest calls at the measurement boundary, and `file_opens` counts successful BAM stream constructions. The source and private-snapshot hashes for one sample's BAM and index account for 4 hashes and one measurement stream open per sample; FASTA validation is shared once per build. These operation counts and elapsed time are telemetry outside logical identity. Sequential and indexed record yields are recorded separately and remain scientific input receipts.

`manifest.json` binds the catalog pin, normalized population, policy, actual input hashes, reference evidence, coordinates, units, package/Git/lock state, and an explicit required measurement/shared-kernel/CLI source inventory with its aggregate digest. The required inventory is a fixed schema list, not a filesystem glob: `BamfileIO`, `annotation`, discovery modules, all measurement modules, and `scripts/measure.py`. The reader requires canonical, unique, sorted, nonempty paths and recomputes the aggregate offline. It establishes internal consistency only, not external authenticity. File SHA-256 values are distinct from canonical logical table digests and the measurement ID. Sample order, staging paths, elapsed time, and encoding noise do not change logical identity; input or executable changes are not erased to force equal IDs.

The offline reader checks the complete Cartesian populations, catalog snapshot, typed schemas, foreign keys, null/zero states, channel masks and joint arithmetic, eligibility budgets, canonical depth runs and integrals, file/logical hashes, and self-reported identity. Supplying `--expected-id` additionally rejects a different internally valid and consistently resealed bundle. Self-reported hashes do not establish authenticity; retain the accepted measurement ID separately.

Depth runs and channel totals cannot reconstruct the full joint footprint across loci. Exact replay requires the pinned measurement ID, embedded catalog snapshot, declared plan and input hashes, original BAM/index/FASTA bytes, policy, and executable provenance. Representation sufficiency for downstream inference is deferred to #67; no downstream statistical or biological claim is supplied here.
