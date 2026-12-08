from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

from iDiffIR.splice_core.filtering import (
    SequenceSiteLabel,
    SpliceSiteSvmModel,
    TrainableSequenceRecord,
    load_splice_site_model,
)


def _training_records() -> list[TrainableSequenceRecord]:
    """Build a tiny deterministic labeled dataset for classifier tests."""
    return [
        TrainableSequenceRecord(sequence="GTAAAAAA", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="GTCCCCCC", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="AGAAAAAA", label=SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord(sequence="AGCCCCCC", label=SequenceSiteLabel.NEGATIVE),
    ]


def test_splice_site_svm_model_trains_predicts_and_roundtrips(tmp_path: Path) -> None:
    pytest.importorskip("skops.io")
    records = _training_records()
    model = SpliceSiteSvmModel.train(records)

    predictions = model.predict_labels([record.sequence for record in records])
    expected = np.asarray([record.label.value for record in records], dtype=np.int64)
    accuracy = float((predictions == expected).mean())
    assert accuracy >= 0.75

    artifact_path = tmp_path / "donor_filter.skops"
    metadata_path = tmp_path / "donor_filter.metadata.json"
    model.save(artifact_path=artifact_path, metadata_path=metadata_path)
    restored = SpliceSiteSvmModel.load(artifact_path=artifact_path, metadata_path=metadata_path)
    restored_from_spec = load_splice_site_model(metadata_path)

    restored_predictions = restored.predict_labels([record.sequence for record in records])
    from_spec_predictions = restored_from_spec.predict_labels(
        [record.sequence for record in records]
    )
    assert np.array_equal(predictions, restored_predictions)
    assert np.array_equal(predictions, from_spec_predictions)


def test_training_cli_writes_skops_bundle(tmp_path: Path) -> None:
    pytest.importorskip("skops.io")
    dataset_path = tmp_path / "training.tsv"
    artifact_path = tmp_path / "donor_model.skops"
    metadata_path = tmp_path / "donor_model.metadata.json"
    dataset_path.write_text(
        "\n".join(
            [
                "sequence\tlabel",
                "GTAAAAAA\t1",
                "GTCCCCCC\t1",
                "AGAAAAAA\t0",
                "AGCCCCCC\t0",
                "",
            ]
        ),
        encoding="utf-8",
    )

    completed = subprocess.run(
        [
            sys.executable,
            "scripts/train_splice_site_svm.py",
            "--dataset",
            str(dataset_path),
            "--artifact",
            str(artifact_path),
            "--metadata",
            str(metadata_path),
            "--site-type",
            "donor",
            "--dimer",
            "GT",
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert completed.returncode == 0, completed.stderr
    assert artifact_path.exists()
    assert metadata_path.exists()


@pytest.mark.unit
def test_extract_sequence_context_both_strands_and_bundle_errors(tmp_path: Path) -> None:
    """extract_sequence_context handles + and - strands, donor/acceptor, and rejects bad inputs."""
    import pysam

    from iDiffIR.splice_core.filtering import (
        SequenceSiteLabel,
        SpliceSiteSvmModel,
        SpliceSiteType,
        TrainableSequenceRecord,
        extract_sequence_context,
        load_splice_site_model,
    )

    # 1-based positions:
    # 1..10: AAAAAAAAAA
    # 11..12: GT (plus-strand donor dimer at position 11)
    # 13..20: CCCCCCCC
    # 21..22: AG (plus-strand acceptor dimer ending at 22; exon starts at 23)
    # 23..32: TTTTTTTTTT
    # Plus-strand sequence: 10*A + GT + 8*C + AG + 10*T (32 bp)
    # On minus strand, revcomp of 11..12 (GT) is AC; revcomp of 21..22 (AG) is CT.
    # Include minus-strand donor (AC -> GT) and acceptor (CT -> AG) motifs.
    seq = "AAAAAAAAAA" + "GT" + "CCCCCCCC" + "AG" + "TTTTTTTTTT" + "AC" + "GGGGGG" + "CT" + "AAAAAA"
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{seq}\n", encoding="utf-8")
    pysam.faidx(str(fasta))

    plus_donor = extract_sequence_context(
        fasta_path=fasta,
        chrom="chr1",
        position=10,
        strand="+",
        site_type=SpliceSiteType.DONOR,
        exon_window=4,
        intron_window=4,
    )
    assert plus_donor.dimer == "GT"
    assert plus_donor.exon_sequence == "AAAA"
    assert plus_donor.intron_sequence == "GTCC"

    plus_acceptor = extract_sequence_context(
        fasta_path=fasta,
        chrom="chr1",
        position=23,
        strand="+",
        site_type=SpliceSiteType.ACCEPTOR,
        exon_window=4,
        intron_window=4,
    )
    assert plus_acceptor.dimer == "AG"
    assert plus_acceptor.exon_sequence == "TTTT"
    assert plus_acceptor.intron_sequence == "CCAG"

    # Minus-strand donor at position 34 (intron is 33..34 = TT? Wait: 33..34 is AC at 33..34!
    # 1..10(10), 11..12(2)=12, 13..20(8)=20, 21..22(2)=22, 23..32(10)=32, 33..34(2)=AC!
    # On minus strand, donor position=34 has intron=[31..34] ending at 34? Let's verify dimer!)
    minus_donor = extract_sequence_context(
        fasta_path=fasta,
        chrom="chr1",
        position=35,
        strand="-",
        site_type=SpliceSiteType.DONOR,
        exon_window=4,
        intron_window=4,
    )
    assert minus_donor.dimer == "GT"

    # On minus strand, 35..40=GGGGGG, 41..42=CT (revcomp = AG) -> acceptor at position 40
    minus_acceptor = extract_sequence_context(
        fasta_path=fasta,
        chrom="chr1",
        position=40,
        strand="-",
        site_type=SpliceSiteType.ACCEPTOR,
        exon_window=4,
        intron_window=4,
    )
    assert minus_acceptor.dimer == "AG"

    # Invalid parameters fail loudly
    with pytest.raises(ValueError, match="strand"):
        extract_sequence_context(
            fasta_path=fasta,
            chrom="chr1",
            position=11,
            strand=".",
            site_type=SpliceSiteType.DONOR,
            exon_window=4,
            intron_window=4,
        )
    with pytest.raises(ValueError, match="1-based"):
        extract_sequence_context(
            fasta_path=fasta,
            chrom="chr1",
            position=0,
            strand="+",
            site_type=SpliceSiteType.DONOR,
            exon_window=4,
            intron_window=4,
        )
    with pytest.raises(ValueError, match="exon_window"):
        extract_sequence_context(
            fasta_path=fasta,
            chrom="chr1",
            position=11,
            strand="+",
            site_type=SpliceSiteType.DONOR,
            exon_window=0,
            intron_window=4,
        )
    with pytest.raises(ValueError, match="Invalid reference window"):
        extract_sequence_context(
            fasta_path=fasta,
            chrom="chr1",
            position=2,
            strand="+",
            site_type=SpliceSiteType.DONOR,
            exon_window=5,
            intron_window=4,
        )
    with pytest.raises(KeyError):
        extract_sequence_context(
            fasta_path=fasta,
            chrom="chr_missing",
            position=11,
            strand="+",
            site_type=SpliceSiteType.DONOR,
            exon_window=4,
            intron_window=4,
        )

    # classify_context and load_splice_site_model round-trip
    records = [
        TrainableSequenceRecord(sequence="AAAAGTCC", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="AAAAGTCA", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="AAAAGTCG", label=SequenceSiteLabel.POSITIVE),
        TrainableSequenceRecord(sequence="TTTTTTGG", label=SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord(sequence="TTTTCCGG", label=SequenceSiteLabel.NEGATIVE),
        TrainableSequenceRecord(sequence="TTTTGGGG", label=SequenceSiteLabel.NEGATIVE),
    ]
    model = SpliceSiteSvmModel.train(records)
    label, score = model.classify_context(plus_donor)
    assert label in (0, 1)
    assert isinstance(score, float)

    art = tmp_path / "m.skops"
    meta = tmp_path / "m.metadata.json"
    model.save(artifact_path=art, metadata_path=meta)
    loaded_from_art = load_splice_site_model(art)
    loaded_from_meta = load_splice_site_model(meta)
    assert loaded_from_art.metadata == loaded_from_meta.metadata

    with pytest.raises(FileNotFoundError):
        load_splice_site_model(tmp_path / "missing.skops")
    with pytest.raises(ValueError, match="Unsupported model specification path"):
        load_splice_site_model(tmp_path / "bad.txt")
