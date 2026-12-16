"""Behavioral tests for CHIASM native C++20 aligner and joint assembly+read trio caller."""
from __future__ import annotations

import gzip
from pathlib import Path
import random

import chiasm


def _write_fa(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in records:
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def _write_fai(ref_path: Path) -> None:
    seqs = {}
    cur = None
    with ref_path.open("r", encoding="utf-8") as fh:
        offset = 0
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].strip().split()[0]
                seqs[cur] = [0, offset + len(line), 0, 0]
            else:
                s = line.strip()
                if seqs[cur][2] == 0:
                    seqs[cur][2] = len(s)
                    seqs[cur][3] = len(line)
                seqs[cur][0] += len(s)
            offset += len(line)
    with Path(str(ref_path) + ".fai").open("w", encoding="utf-8") as out:
        for name, (length, off, lb, lw) in seqs.items():
            out.write(f"{name}\t{length}\t{off}\t{lb}\t{lw}\n")


def _sim_reads(hap1: str, hap2: str, cov: int, seed: int, fq_out: Path) -> None:
    rng = random.Random(seed)
    rlen = 4000
    n_reads = max(20, int(cov * len(hap1) / rlen))
    comp = str.maketrans("ACGT", "TGCA")
    with gzip.open(fq_out, "wt", encoding="utf-8") as fh:
        for i in range(n_reads):
            h = hap1 if (i % 2 == 0) else hap2
            st = rng.randint(0, max(0, len(h) - rlen))
            s = h[st : st + rlen]
            if rng.random() < 0.5:
                s = s.translate(comp)[::-1]
            fh.write(f"@read_{seed}_{i}\n{s}\n+\n{'I' * len(s)}\n")


def test_native_align_and_trio_joint_end_to_end(tmp_path: Path) -> None:
    rng = random.Random(123)
    bases = "ACGT"
    ref_seq = "".join(rng.choice(bases) for _ in range(40000))
    ref_fa = tmp_path / "ref.fa"
    _write_fa(ref_fa, [("chrT", ref_seq)])
    _write_fai(ref_fa)

    # Pure-reference null: 0 calls
    null_fq = tmp_path / "null.fq.gz"
    _sim_reads(ref_seq, ref_seq, 25, 10, null_fq)
    null_bam = tmp_path / "null.bam"
    st = chiasm.align_to_bam(str(ref_fa), str(null_fq), str(null_bam), sample_name="PROBAND", threads=4)
    assert st.n_mapped == st.n_queries and st.n_queries > 0
    assert Path(str(null_bam) + ".bai").is_file()

    null_vcf = tmp_path / "null.vcf.gz"
    s_null = chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        proband_bam=str(null_bam),
        out_vcf=str(null_vcf),
        threads=4,
    )
    assert s_null.n_total_calls == 0
    assert Path(str(null_vcf) + ".tbi").is_file()

    # Diploid Trio with paternal SNP, maternal INDEL, de novo SNP, and 120 bp paternal SV DEL
    def mut(c: str) -> str:
        return bases[(bases.index(c) + 1) % 4]

    pat_a = list(ref_seq)
    mat_a = list(ref_seq)
    pat_b = list(ref_seq)
    mat_b = list(ref_seq)
    # Inherited paternal SNPs & maternal SNPs
    for p in range(2000, 38000, 1500):
        pat_a[p] = mut(ref_seq[p])
        mat_a[p + 300] = mut(ref_seq[p + 300])
    # 120 bp paternal SV deletion at 30000
    del pat_a[30000:30120]

    child_p = list(pat_a)
    child_m = list(mat_a)
    # Spiked de novo SNP at 15000 on child_p (absent in both parents!)
    child_p[15000] = mut(child_p[15000])

    hap1_fa = tmp_path / "hap1.fa"
    hap2_fa = tmp_path / "hap2.fa"
    _write_fa(hap1_fa, [("hap1_pat", "".join(child_p))])
    _write_fa(hap2_fa, [("hap2_mat", "".join(child_m))])

    prob_fq = tmp_path / "prob.fq.gz"
    mat_fq = tmp_path / "mat.fq.gz"
    pat_fq = tmp_path / "pat.fq.gz"
    _sim_reads("".join(child_p), "".join(child_m), 35, 21, prob_fq)
    _sim_reads("".join(mat_a), "".join(mat_b), 35, 22, mat_fq)
    _sim_reads("".join(pat_a), "".join(pat_b), 35, 23, pat_fq)

    jobs = [
        (str(hap1_fa), str(tmp_path / "h1.bam"), "PROBAND", 1, True),
        (str(hap2_fa), str(tmp_path / "h2.bam"), "PROBAND", 2, True),
        (str(prob_fq), str(tmp_path / "p.bam"), "PROBAND", 0, False),
        (str(mat_fq), str(tmp_path / "m.bam"), "MATERNAL", 0, False),
        (str(pat_fq), str(tmp_path / "f.bam"), "PATERNAL", 0, False),
    ]
    alns = chiasm.align_batch_to_bam(str(ref_fa), jobs, threads=4)
    assert all(a.n_mapped == a.n_queries for a in alns)

    out_vcf = tmp_path / "trio.vcf.gz"
    res = chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        hap1_bam=str(tmp_path / "h1.bam"),
        hap2_bam=str(tmp_path / "h2.bam"),
        proband_bam=str(tmp_path / "p.bam"),
        maternal_bam=str(tmp_path / "m.bam"),
        paternal_bam=str(tmp_path / "f.bam"),
        out_vcf=str(out_vcf),
        assembly_is_trio_binned=True,
        threads=4,
    )
    assert res.n_paternal >= 20
    assert res.n_maternal >= 20
    assert res.n_sv >= 1
    assert res.n_denovo == 1
    assert res.n_mendelian_violation == 0
    assert Path(str(out_vcf) + ".tbi").is_file()


def test_proband_only_assembly_and_read_ps_disjoint(tmp_path: Path) -> None:
    """In proband-only mode (no parents, non-trio-binned assembly), assembly PS IDs
    must be strictly disjoint from Cavity-BP 1-based genomic read-block PS IDs."""
    rng = random.Random(321)
    bases = "ACGT"
    ref_seq = "".join(rng.choice(bases) for _ in range(30000))
    ref_fa = tmp_path / "ref.fa"
    _write_fa(ref_fa, [("chrP", ref_seq)])
    _write_fai(ref_fa)

    def mut(c: str) -> str:
        return bases[(bases.index(c) + 1) % 4]

    h1 = list(ref_seq)
    h2 = list(ref_seq)
    for p in range(2000, 28000, 1200):
        h1[p] = mut(ref_seq[p])
        h2[p + 250] = mut(ref_seq[p + 250])

    # Partial assembly covers only [0, 15000); [15000, 30000) is read-only Cavity BP!
    hap1_fa = tmp_path / "h1.fa"
    hap2_fa = tmp_path / "h2.fa"
    _write_fa(hap1_fa, [("ctg1", "".join(h1[:15000]))])
    _write_fa(hap2_fa, [("ctg2", "".join(h2[:15000]))])

    prob_fq = tmp_path / "prob.fq.gz"
    _sim_reads("".join(h1), "".join(h2), 35, 99, prob_fq)

    jobs = [
        (str(hap1_fa), str(tmp_path / "h1.bam"), "PROBAND", 1, True),
        (str(hap2_fa), str(tmp_path / "h2.bam"), "PROBAND", 2, True),
        (str(prob_fq), str(tmp_path / "p.bam"), "PROBAND", 0, False),
    ]
    chiasm.align_batch_to_bam(str(ref_fa), jobs, threads=4)

    out_vcf = tmp_path / "proband_only.vcf.gz"
    chiasm.call_trio_joint(
        ref_path=str(ref_fa),
        hap1_bam=str(tmp_path / "h1.bam"),
        hap2_bam=str(tmp_path / "h2.bam"),
        proband_bam=str(tmp_path / "p.bam"),
        out_vcf=str(out_vcf),
        assembly_is_trio_binned=False,
        threads=4,
    )

    asm_ps = set()
    read_ps = set()
    with gzip.open(out_vcf, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            pos = int(cols[1])
            fmt = cols[8].split(":")
            vals = cols[9].split(":")
            if "PS" not in fmt:
                continue
            ps_str = vals[fmt.index("PS")]
            if ps_str == ".":
                continue
            ps_val = int(ps_str)
            if pos < 15000:
                asm_ps.add(ps_val)
            else:
                read_ps.add(ps_val)
    assert asm_ps, "Expected phased assembly PS IDs in [0, 15000)"
    assert all(p > len(ref_seq) for p in asm_ps), f"Assembly PS IDs must exceed contig length: {asm_ps}"
    assert asm_ps.isdisjoint(read_ps), f"Collision between assembly PS {asm_ps} and read PS {read_ps}"
