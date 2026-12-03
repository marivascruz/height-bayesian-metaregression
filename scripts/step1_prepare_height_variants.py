#!/usr/bin/env python3
"""
Step 1: Curate strictly protein-altering rare coding variants (0 < AAF <= 0.001)
from Kosmicki, Ganel et al. (Nature 2026) RGC-ME standing height exome summary statistics
(N = 826,066; rank-based inverse normal transformed by sex; conditioned on 3,034 common variants).

Pipeline guarantees (mathematically aligned with IBD, Epi25, and BipEx v2):
  1. Exact GRCh38 (hg38.2bit) + GENCODE v44 canonical protein-coding transcript (MANE_Select >
     Ensembl_canonical > longest CDS) translation of every SNV, MNV, indel, and canonical 2-bp
     intronic splice donor (+1/+2) & splice acceptor (-1/-2) site.
  2. Strictly protein-altering coding consequences retained:
       pLoF: stop_gained, frameshift_variant, splice_donor_variant, splice_acceptor_variant
       Missense / Other coding: missense_variant, inframe_deletion, inframe_insertion,
                                start_lost, stop_lost
     Synonymous, splice_region (+/-3..8 bp), UTR, intronic, and intergenic variants 100% excluded.
  3. Direct validation mode (--validate-bipex) verifying concordance against Broad VEP consequences
     on BipEx v2 before running on the 42.3M RGC-ME height variants.
  4. Joins RGC-ME WES HMM evolutionary constraint (`prob_0`) and DeepMind AlphaMissense (`am_pathogenicity`).
  5. Extracts exact regenie Effect, REGENIE_SE, MAC, AAF, N, Het, Alt from HTP summary statistics.
"""
import argparse
import collections
import gzip
import os
import re
import struct
import time
import numpy as np
import pandas as pd

REF_DATA = "/Users/bonanza/.gemini/antigravity/scratch/ibd-unified-metaregression/data"
HEIGHT_DIR = "/Users/bonanza/.gemini/antigravity/scratch/height-bayesian-metaregression"
DATA_DIR = f"{HEIGHT_DIR}/data"
TWOBIT_PATH = "/tmp/hg38.2bit"
GTF_PATH = f"{REF_DATA}/gencode.v44.basic.annotation.gtf.gz"
HMM_PATH = f"{REF_DATA}/HMM_rgc_0.9_over20_chr2_predictions_rgc_wes.tsv.gz"
AM_PATH = f"{REF_DATA}/AlphaMissense_hg38.tsv.gz"
SUMSTATS_PATH = f"{DATA_DIR}/Locke_2026.sumstats.single_variant.tsv.gz"
OUT_PARQUET = f"{DATA_DIR}/height_coding_af001.parquet"

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}

CODING_CSQ = {
    "splice_acceptor_variant",
    "splice_donor_variant",
    "stop_gained",
    "frameshift_variant",
    "stop_lost",
    "start_lost",
    "inframe_insertion",
    "inframe_deletion",
    "missense_variant",
}

CSQ_SEVERITY = {
    "splice_acceptor_variant": 10,
    "splice_donor_variant": 10,
    "stop_gained": 9,
    "frameshift_variant": 8,
    "stop_lost": 7,
    "start_lost": 7,
    "inframe_deletion": 5,
    "inframe_insertion": 5,
    "missense_variant": 4,
    "synonymous_variant": 1,
}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP_TRANS)[::-1]


def translate_seq(dna: str) -> str:
    n = (len(dna) // 3) * 3
    return "".join(CODON_TABLE.get(dna[i:i + 3], "X") for i in range(0, n, 3))


class TwoBitReader:
    """Fast pure-Python reader for UCSC .2bit genome files."""

    def __init__(self, path: str):
        self.path = path
        self.f = open(path, "rb")
        sig = struct.unpack("<I", self.f.read(4))[0]
        if sig == 0x1A412743:
            self.endian = "<"
        elif sig == 0x4327411A:
            self.endian = ">"
        else:
            raise ValueError(f"Invalid 2bit signature: {hex(sig)}")
        version, seq_count, _ = struct.unpack(f"{self.endian}III", self.f.read(12))
        self.offsets = {}
        for _ in range(seq_count):
            name_len = struct.unpack("B", self.f.read(1))[0]
            name = self.f.read(name_len).decode("ascii")
            off = struct.unpack(f"{self.endian}I", self.f.read(4))[0]
            self.offsets[name] = off

        # Precompute 256-entry lookup table: byte -> 4 ASCII bases
        bases = b"TCAG"
        lut = []
        for b in range(256):
            lut.append(bytes([
                bases[(b >> 6) & 3],
                bases[(b >> 4) & 3],
                bases[(b >> 2) & 3],
                bases[b & 3],
            ]))
        self._lut = np.array(lut, dtype="S4")

    def get_chrom_seq(self, chrom: str) -> str:
        off = self.offsets[chrom]
        self.f.seek(off)
        dna_size = struct.unpack(f"{self.endian}I", self.f.read(4))[0]
        n_count = struct.unpack(f"{self.endian}I", self.f.read(4))[0]
        n_starts = struct.unpack(f"{self.endian}{n_count}I", self.f.read(4 * n_count)) if n_count else ()
        n_sizes = struct.unpack(f"{self.endian}{n_count}I", self.f.read(4 * n_count)) if n_count else ()
        m_count = struct.unpack(f"{self.endian}I", self.f.read(4))[0]
        self.f.seek(8 * m_count + 4, 1)  # skip maskBlocks + reserved
        n_bytes = (dna_size + 3) // 4
        packed = np.frombuffer(self.f.read(n_bytes), dtype=np.uint8)
        arr = bytearray(self._lut[packed].tobytes()[:dna_size])
        for ns, nsz in zip(n_starts, n_sizes):
            arr[ns:ns + nsz] = b"N" * nsz
        return arr.decode("ascii")

    def close(self):
        self.f.close()


def load_canonical_gencode_models(gtf_path: str, twobit_path: str):
    """
    Parse GENCODE v44 basic GTF to select one canonical protein-coding transcript per gene
    (priority: MANE_Select > Ensembl_canonical > appris_principal_1 > longest CDS),
    extract exact CDS+stop_codon DNA from hg38.2bit, and build per-chromosome fast bin indexes.
    """
    t0 = time.time()
    print("[Annotator] Parsing GENCODE v44 protein-coding transcripts...", flush=True)

    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_gname = re.compile(r'gene_name "([^"]+)"')
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    re_gtype = re.compile(r'gene_type "([^"]+)"')
    re_ttype = re.compile(r'transcript_type "([^"]+)"')

    tx_meta = {}  # tid -> (gene_id, gene_name, chrom, strand, priority_rank)
    tx_cds = collections.defaultdict(list)   # tid -> list of (start, end, phase, feat)
    tx_exons = collections.defaultdict(list) # tid -> list of (start, end)

    with gzip.open(gtf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            chrom = parts[0]
            if chrom not in VALID_CHROMS:
                continue
            feat = parts[2]
            if feat not in ("transcript", "CDS", "stop_codon", "exon"):
                continue
            attr = parts[8]
            if 'gene_type "protein_coding"' not in attr:
                continue
            if feat == "transcript":
                if 'transcript_type "protein_coding"' not in attr:
                    continue
                tid = re_tid.search(attr).group(1)
                gid = re_gid.search(attr).group(1).split(".")[0]
                gname = re_gname.search(attr).group(1)
                strand = parts[6]
                if 'tag "MANE_Select"' in attr:
                    rank = 0
                elif 'tag "Ensembl_canonical"' in attr:
                    rank = 1
                elif 'tag "appris_principal_1"' in attr:
                    rank = 2
                else:
                    rank = 3
                tx_meta[tid] = (gid, gname, chrom, strand, rank)
            else:
                tid_m = re_tid.search(attr)
                if not tid_m:
                    continue
                tid = tid_m.group(1)
                if tid not in tx_meta:
                    continue
                s, e = int(parts[3]), int(parts[4])
                if feat == "exon":
                    tx_exons[tid].append((s, e))
                else:
                    ph = int(parts[7]) if parts[7] in ("0", "1", "2") else 0
                    tx_cds[tid].append((s, e, ph, feat))

    # Pick best canonical transcript per gene_id
    by_gene = collections.defaultdict(list)
    for tid, (gid, gname, chrom, strand, rank) in tx_meta.items():
        cds_list = tx_cds.get(tid)
        if not cds_list:
            continue
        cds_len = sum(e - s + 1 for s, e, _, _ in cds_list)
        by_gene[gid].append((rank, -cds_len, tid))

    selected_tids = []
    for gid, cands in by_gene.items():
        cands.sort()
        selected_tids.append(cands[0][2])

    print(f"      Selected {len(selected_tids):,} canonical protein-coding transcripts ({time.time()-t0:.1f}s)", flush=True)

    # Group selected transcripts by chromosome and extract CDS DNA from 2bit
    t1 = time.time()
    by_chrom = collections.defaultdict(list)
    for tid in selected_tids:
        by_chrom[tx_meta[tid][2]].append(tid)

    tb = TwoBitReader(twobit_path)
    # Per-chromosome structures:
    #   tx_models[chrom]: list of dicts with gene_id, gene_name, strand, cds_intervals, cds_seq, cds_len, has_start_atg
    #   cds_bins[chrom]: dict[bin_id (pos >> 10)] -> list of (tx_idx, start, end, cds_offset)
    #   splice_map[chrom]: dict[pos] -> list of (gene_id, gene_name, csq_type)
    tx_models = {}
    cds_bins = {}
    splice_map = {}
    n_atg = 0
    n_stop = 0
    n_splice_pos = 0

    for chrom in sorted(by_chrom.keys()):
        seq = tb.get_chrom_seq(chrom)
        models_c = []
        bins_c = collections.defaultdict(list)
        smap_c = collections.defaultdict(list)

        for tid in by_chrom[chrom]:
            gid, gname, _, strand, _ = tx_meta[tid]
            raw_cds = tx_cds[tid]
            # Sort in genomic ascending order and merge immediately adjacent CDS + stop_codon intervals
            raw_cds.sort(key=lambda x: (x[0], x[1]))
            merged = []
            for s, e, ph, feat in raw_cds:
                if merged and s <= merged[-1][1] + 1:
                    prev_s, prev_e, prev_ph = merged[-1]
                    merged[-1] = (prev_s, max(prev_e, e), prev_ph if strand == "+" else ph)
                else:
                    merged.append((s, e, ph))

            # Determine transcript 5'->3' coding order
            ordered = merged if strand == "+" else list(reversed(merged))
            # Handle rare 5'-incomplete phase > 0 by trimming leading phase bases from first coding exon
            init_phase = ordered[0][2]
            if init_phase > 0:
                s0, e0, _ = ordered[0]
                if strand == "+":
                    s0 += init_phase
                else:
                    e0 -= init_phase
                if s0 <= e0:
                    ordered[0] = (s0, e0, 0)
                else:
                    ordered = ordered[1:]
            if not ordered:
                continue

            # Extract concatenated 5'->3' CDS+stop sequence and build offset intervals
            cds_pieces = []
            cds_iv = []  # (genomic_start, genomic_end, cds_offset_0based)
            offset = 0
            for s, e, _ in ordered:
                subseq = seq[s - 1:e]  # 1-based inclusive -> 0-based slice
                if strand == "-":
                    subseq = revcomp(subseq)
                cds_pieces.append(subseq)
                cds_iv.append((s, e, offset))
                offset += (e - s + 1)

            cds_seq = "".join(cds_pieces)
            if len(cds_seq) < 3:
                continue
            if cds_seq[:3] == "ATG":
                n_atg += 1
            if len(cds_seq) >= 3 and cds_seq[-3:] in ("TAA", "TAG", "TGA"):
                n_stop += 1

            tx_idx = len(models_c)
            models_c.append({
                "gene_id": gid,
                "gene_name": gname,
                "tid": tid,
                "strand": strand,
                "cds_seq": cds_seq,
                "cds_len": len(cds_seq),
                "cds_iv": cds_iv,
            })

            for s, e, cds_off in cds_iv:
                for b in range(s >> 10, (e >> 10) + 1):
                    bins_c[b].append((tx_idx, s, e, cds_off))

            # Canonical 2-bp splice donor & acceptor sites for internal coding introns
            # Use full exon list bounded strictly between min_cds and max_cds
            min_cds = min(x[0] for x in merged)
            max_cds = max(x[1] for x in merged)
            exons = sorted(tx_exons.get(tid, []))
            for k in range(len(exons) - 1):
                ex_end = exons[k][1]
                nx_start = exons[k + 1][0]
                if nx_start - ex_end <= 4:
                    continue
                # Only introns strictly inside coding span (between min_cds and max_cds)
                if ex_end < min_cds or nx_start > max_cds:
                    continue
                if strand == "+":
                    donor_pos = (ex_end + 1, ex_end + 2)
                    acc_pos = (nx_start - 2, nx_start - 1)
                else:
                    donor_pos = (nx_start - 2, nx_start - 1)
                    acc_pos = (ex_end + 1, ex_end + 2)
                for p in donor_pos:
                    smap_c[p].append((gid, gname, "splice_donor_variant"))
                    n_splice_pos += 1
                for p in acc_pos:
                    smap_c[p].append((gid, gname, "splice_acceptor_variant"))
                    n_splice_pos += 1

        tx_models[chrom] = models_c
        cds_bins[chrom] = dict(bins_c)
        splice_map[chrom] = dict(smap_c)

    tb.close()
    print(f"      Built GRCh38 CDS models for {sum(len(v) for v in tx_models.values()):,} genes "
          f"(ATG={n_atg:,}, STOP={n_stop:,}, splice_sites={n_splice_pos:,}) in {time.time()-t1:.1f}s", flush=True)
    return tx_models, cds_bins, splice_map


def annotate_variant_on_chrom(pos: int, ref: str, alt: str, models_c, bins_c, smap_c):
    """
    Return list of (gene_id, gene_name, consequence) for all strictly protein-altering
    canonical coding genes affected by (pos, ref, alt).
    """
    rlen = len(ref)
    alen = len(alt)
    var_end = pos + rlen - 1
    per_gene = {}  # gene_id -> (gene_name, best_csq, best_sev)

    # 1. Check canonical 2-bp splice donor / acceptor overlap
    # For SNV or deletion, affected genomic positions are [pos .. var_end].
    # For pure insertion (rlen == 1, alen > 1), insertion falls between pos and pos+1:
    # check pos+1 if it lies inside a 2-bp splice site (Wait: VCF anchor base at pos is unchanged!).
    if rlen == 1 and alen > 1:
        # Pure insertion between pos and pos+1: disrupts splice site only if BOTH pos and pos+1 are in same 2-bp site
        if pos in smap_c and (pos + 1) in smap_c:
            s_next = {(g, c) for g, _, c in smap_c[pos + 1]}
            for gid, gname, csq in smap_c[pos]:
                if (gid, csq) in s_next:
                    sev = CSQ_SEVERITY[csq]
                    if gid not in per_gene or sev > per_gene[gid][2]:
                        per_gene[gid] = (gname, csq, sev)
    else:
        # SNV, MNV, deletion, or complex indel: for simple deletion (rlen > 1, alen == 1 and ref[0]==alt[0]),
        # the deleted bases are pos+1 .. var_end (pos is the unchanged VCF anchor!).
        s_start = pos + 1 if (rlen > 1 and alen == 1 and ref[0] == alt[0]) else pos
        for p in range(s_start, var_end + 1):
            hits = smap_c.get(p)
            if hits:
                for gid, gname, csq in hits:
                    sev = CSQ_SEVERITY[csq]
                    if gid not in per_gene or sev > per_gene[gid][2]:
                        per_gene[gid] = (gname, csq, sev)

    # 2. Check CDS exon intervals via 1-kb bins
    b0 = pos >> 10
    b1 = var_end >> 10
    seen_tx = None
    for b in range(b0, b1 + 1):
        entries = bins_c.get(b)
        if not entries:
            continue
        for tx_idx, ex_s, ex_e, cds_off in entries:
            # For pure insertion between pos and pos+1, insertion hits CDS if ex_s <= pos and pos + 1 <= ex_e
            if rlen == 1 and alen > 1:
                if not (ex_s <= pos and pos + 1 <= ex_e):
                    continue
            else:
                v_s = pos + 1 if (rlen > 1 and alen == 1 and ref[0] == alt[0]) else pos
                if var_end < ex_s or v_s > ex_e:
                    continue

            if seen_tx is None:
                seen_tx = set()
            if tx_idx in seen_tx:
                continue
            seen_tx.add(tx_idx)

            m = models_c[tx_idx]
            gid = m["gene_id"]
            gname = m["gene_name"]
            strand = m["strand"]
            cds_seq = m["cds_seq"]
            cds_len = m["cds_len"]

            # Fast path: single-nucleotide variant inside this CDS exon
            if rlen == 1 and alen == 1:
                if strand == "+":
                    ci = cds_off + (pos - ex_s)
                    alt_b = alt
                else:
                    ci = cds_off + (ex_e - pos)
                    alt_b = alt.translate(COMP_TRANS)
                codon_idx = ci // 3
                c_start = codon_idx * 3
                if c_start + 3 > cds_len:
                    continue
                pos_in_codon = ci - c_start
                ref_codon = cds_seq[c_start:c_start + 3]
                alt_codon = ref_codon[:pos_in_codon] + alt_b + ref_codon[pos_in_codon + 1:]
                ref_aa = CODON_TABLE.get(ref_codon, "X")
                alt_aa = CODON_TABLE.get(alt_codon, "X")
                if ref_aa == "X" or alt_aa == "X":
                    continue
                if codon_idx == 0 and ref_aa == "M" and alt_aa != "M":
                    csq = "start_lost"
                elif ref_aa == "*" and alt_aa != "*":
                    csq = "stop_lost"
                elif ref_aa != "*" and alt_aa == "*":
                    csq = "stop_gained"
                elif ref_aa != alt_aa:
                    csq = "missense_variant"
                else:
                    continue  # synonymous_variant -> strictly excluded!
            else:
                # Indel or MNV overlapping CDS
                # Trim common prefix/suffix (VCF anchor normalization)
                p_trim, r_trim, a_trim = pos, ref, alt
                while len(r_trim) > 0 and len(a_trim) > 0 and r_trim[0] == a_trim[0]:
                    p_trim += 1
                    r_trim = r_trim[1:]
                    a_trim = a_trim[1:]
                while len(r_trim) > 0 and len(a_trim) > 0 and r_trim[-1] == a_trim[-1]:
                    r_trim = r_trim[:-1]
                    a_trim = a_trim[:-1]

                # Calculate how many coding bases are deleted vs inserted
                if len(r_trim) == 0:
                    # Pure insertion before p_trim (between p_trim-1 and p_trim)
                    n_del_cds = 0
                    n_ins_cds = len(a_trim)
                    ov_s = p_trim - 1
                    ov_e = p_trim
                else:
                    ov_s = max(p_trim, ex_s)
                    ov_e = min(p_trim + len(r_trim) - 1, ex_e)
                    n_del_cds = max(0, ov_e - ov_s + 1)
                    # If deletion stays inside exon, full alt replaces it; if crosses boundary, partial
                    n_ins_cds = len(a_trim) if (p_trim >= ex_s and (p_trim + len(r_trim) - 1) <= ex_e) else 0

                delta_cds = n_ins_cds - n_del_cds
                if delta_cds % 3 != 0:
                    csq = "frameshift_variant"
                else:
                    # Check start / stop codon hit first
                    if strand == "+":
                        ci0 = cds_off + (ov_s - ex_s)
                        ci1 = cds_off + (ov_e - ex_s)
                    else:
                        ci0 = cds_off + (ex_e - ov_e)
                        ci1 = cds_off + (ex_e - ov_s)
                    if ci0 <= 2 and cds_seq[:3] == "ATG":
                        csq = "start_lost"
                    elif ci1 >= cds_len - 3 and cds_seq[-3:] in ("TAA", "TAG", "TGA"):
                        csq = "stop_lost"
                    elif delta_cds < 0:
                        csq = "inframe_deletion"
                    elif delta_cds > 0:
                        # Check if insertion inside exon creates an in-frame stop codon
                        ins_seq = a_trim if strand == "+" else revcomp(a_trim)
                        if strand == "+":
                            ins_ci = cds_off + (p_trim - ex_s)
                        else:
                            ins_ci = cds_off + (ex_e - p_trim + 1)
                        c_lo = max(0, (ins_ci // 3) * 3)
                        c_hi = min(cds_len, c_lo + 6)
                        local_mut = cds_seq[c_lo:ins_ci] + ins_seq + cds_seq[ins_ci:c_hi]
                        aa_mut = translate_seq(local_mut)
                        csq = "stop_gained" if ("*" in aa_mut and c_hi < cds_len) else "inframe_insertion"
                    else:
                        # MNV of same length inside CDS
                        if p_trim >= ex_s and (p_trim + len(r_trim) - 1) <= ex_e:
                            alt_s = a_trim if strand == "+" else revcomp(a_trim)
                            c_lo = (ci0 // 3) * 3
                            c_hi = min(cds_len, ((ci1 // 3) + 1) * 3)
                            ref_aa = translate_seq(cds_seq[c_lo:c_hi])
                            mut_local = cds_seq[c_lo:ci0] + alt_s + cds_seq[ci1 + 1:c_hi]
                            alt_aa = translate_seq(mut_local)
                            if ref_aa == alt_aa:
                                continue
                            elif "*" in alt_aa and "*" not in ref_aa:
                                csq = "stop_gained"
                            else:
                                csq = "missense_variant"
                        else:
                            csq = "missense_variant"

            sev = CSQ_SEVERITY[csq]
            if gid not in per_gene or sev > per_gene[gid][2]:
                per_gene[gid] = (gname, csq, sev)

    if not per_gene:
        return None
    return [(gid, gname, csq) for gid, (gname, csq, _) in per_gene.items()]


def validate_against_bipex(models, bins, smap):
    """Cross-validate our GRCh38+GENCODE v44 annotator against Broad VEP consequences in BipEx v2."""
    bp_path = "/Users/bonanza/.gemini/antigravity/scratch/bipex-bayesian-metaregression/data/bipex_coding_af001.parquet"
    df = pd.read_parquet(bp_path, columns=["chr", "pos", "ref", "alt", "gene_id", "consequence"]).drop_duplicates(
        subset=["chr", "pos", "ref", "alt", "gene_id"]
    )
    sample = df.sample(n=min(100_000, len(df)), random_state=42)
    plof_set = {"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}
    exact_match = 0
    class_match = 0
    found_gene = 0
    mismatches = collections.Counter()
    for row in sample.itertuples(index=False):
        chrom = row.chr
        if chrom not in models:
            continue
        hits = annotate_variant_on_chrom(int(row.pos), str(row.ref), str(row.alt), models[chrom], bins[chrom], smap[chrom])
        pred = None
        if hits:
            for gid, _, csq in hits:
                if gid == row.gene_id:
                    pred = csq
                    break
        if pred is not None:
            found_gene += 1
            if pred == row.consequence:
                exact_match += 1
            vep_cls = "pLoF" if row.consequence in plof_set else ("missense" if row.consequence == "missense_variant" else "other")
            our_cls = "pLoF" if pred in plof_set else ("missense" if pred == "missense_variant" else "other")
            if vep_cls == our_cls:
                class_match += 1
            else:
                mismatches[(row.consequence, pred)] += 1
        else:
            mismatches[(row.consequence, "NOT_FOUND")] += 1

    n = len(sample)
    print(f"\n=== BIPEX VEP VALIDATION (n={n:,}) ===", flush=True)
    print(f"  Gene+Coding recovery : {found_gene:,}/{n:,} ({100.0*found_gene/n:.2f}%)", flush=True)
    print(f"  Exact SO match (of found) : {exact_match:,}/{found_gene:,} ({100.0*exact_match/max(found_gene,1):.2f}%)", flush=True)
    print(f"  pLoF/Missense class match : {class_match:,}/{found_gene:,} ({100.0*class_match/max(found_gene,1):.2f}%)", flush=True)
    print("  Top discrepancies:", mismatches.most_common(12), flush=True)


def run_height_curation(models, bins, smap):
    t0 = time.time()
    print("\n[1/4] Streaming Locke_2026.sumstats.single_variant.tsv.gz (0 < AAF <= 0.001, strictly coding)...", flush=True)

    # Accumulate columnar lists for fast DataFrame construction
    col_chr, col_pos, col_ref, col_alt = [], [], [], []
    col_gid, col_gname, col_csq = [], [], []
    col_eff, col_se, col_pval, col_aaf = [], [], [], []
    col_n, col_het, col_alt_hom, col_mac = [], [], [], []

    n_total = 0
    n_af_pass = 0
    n_high_aaf = 0
    n_coding = 0

    with gzip.open(SUMSTATS_PATH, "rt") as f:
        hdr = f.readline().rstrip("\n").split("\t")
        # Name Chr Pos Ref Alt Trait Cohort Model Effect LCI_Effect UCI_Effect Pval AAF Num_Cases Cases_Ref Cases_Het Cases_Alt ... Info
        for line in f:
            n_total += 1
            if n_total % 5_000_000 == 0:
                print(f"      Scanned {n_total:,} raw rows -> {n_coding:,} rare coding hits ({time.time()-t0:.1f}s)", flush=True)
            p = line.rstrip("\n").split("\t")
            try:
                aaf = float(p[12])
            except ValueError:
                continue
            if aaf > 0.001:
                if aaf >= 0.999:
                    n_high_aaf += 1
                continue
            if aaf <= 0.0:
                continue
            n_af_pass += 1

            c_raw = p[1]
            chrom = "chrX" if c_raw in ("23", "X") else f"chr{c_raw}"
            if chrom not in models:
                continue
            pos = int(p[2])
            ref = p[3]
            alt = p[4]

            hits = annotate_variant_on_chrom(pos, ref, alt, models[chrom], bins[chrom], smap[chrom])
            if not hits:
                continue

            # Parse Effect, SE, Pval, N, Het, Alt, MAC
            try:
                eff = float(p[8])
                pval = float(p[11])
                n_obs = int(float(p[13]))
                het = int(float(p[15])) if p[15] != "NA" else 0
                alt_hom = int(float(p[16])) if p[16] != "NA" else 0
            except ValueError:
                continue

            # Extract REGENIE_SE and MAC from Info field
            info = p[21]
            se = np.nan
            mac = float(het + 2 * alt_hom)
            for kv in info.split(";"):
                if kv.startswith("REGENIE_SE="):
                    try:
                        se = float(kv[11:])
                    except ValueError:
                        pass
                elif kv.startswith("MAC="):
                    try:
                        mac = float(kv[4:])
                    except ValueError:
                        pass
            if not np.isfinite(se) or se <= 0:
                try:
                    lci = float(p[9])
                    uci = float(p[10])
                    se = (uci - lci) / (2.0 * 1.959963984540054)
                except ValueError:
                    continue
            if not (np.isfinite(eff) and np.isfinite(se) and se > 0 and mac >= 1.0):
                continue

            for gid, gname, csq in hits:
                col_chr.append(chrom)
                col_pos.append(pos)
                col_ref.append(ref)
                col_alt.append(alt)
                col_gid.append(gid)
                col_gname.append(gname)
                col_csq.append(csq)
                col_eff.append(eff)
                col_se.append(se)
                col_pval.append(pval)
                col_aaf.append(aaf)
                col_n.append(n_obs)
                col_het.append(het)
                col_alt_hom.append(alt_hom)
                col_mac.append(mac)
                n_coding += 1

    print(f"      Done scan in {time.time()-t0:.1f}s: total={n_total:,}, 0<AAF<=0.001={n_af_pass:,} "
          f"(excluded AAF>=0.999={n_high_aaf:,}), rare protein-altering rows={n_coding:,}", flush=True)

    df = pd.DataFrame({
        "chr": pd.Series(col_chr, dtype="string"),
        "pos": np.asarray(col_pos, dtype=np.int64),
        "ref": pd.Series(col_ref, dtype="string"),
        "alt": pd.Series(col_alt, dtype="string"),
        "gene_id": pd.Series(col_gid, dtype="string"),
        "gene_name": pd.Series(col_gname, dtype="string"),
        "consequence": pd.Series(col_csq, dtype="string"),
        "effect": np.asarray(col_eff, dtype=np.float64),
        "se": np.asarray(col_se, dtype=np.float64),
        "pval": np.asarray(col_pval, dtype=np.float64),
        "aaf": np.asarray(col_aaf, dtype=np.float64),
        "n_obs": np.asarray(col_n, dtype=np.int32),
        "n_het": np.asarray(col_het, dtype=np.int32),
        "n_alt_hom": np.asarray(col_alt_hom, dtype=np.int32),
        "mac": np.asarray(col_mac, dtype=np.float64),
    })
    del col_chr, col_pos, col_ref, col_alt, col_gid, col_gname, col_csq
    del col_eff, col_se, col_pval, col_aaf, col_n, col_het, col_alt_hom, col_mac

    df["variantID"] = (df["chr"] + ":" + df["pos"].astype("string") + ":" + df["ref"] + ":" + df["alt"]).astype("string")
    df = df.drop_duplicates(subset=["variantID", "gene_id"]).reset_index(drop=True)
    print(f"      Unique (variantID, gene_id) rows: {len(df):,} across {df['gene_id'].nunique():,} genes", flush=True)
    print("      Consequence counts:\n" + df["consequence"].value_counts().to_string(), flush=True)

    # [2/4] Join RGC-ME WES HMM evolutionary constraint (`prob_0`) — LEFT join so canonical splice sites
    # and any positions outside HMM training mask are preserved (missing imputed to mean inside model,
    # and we audit exact HMM coverage!).
    t2 = time.time()
    print("\n[2/4] Joining RGC-ME WES HMM evolutionary constraint (prob_0)...", flush=True)
    hmm = pd.read_csv(
        HMM_PATH,
        sep="\t",
        usecols=["chr", "pos", "prob_0"],
        dtype={"chr": "string", "pos": "int64", "prob_0": "float64"},
    )
    df = pd.merge(df, hmm, on=["chr", "pos"], how="left")
    del hmm
    hmm_cov = df["prob_0"].notna().mean() * 100.0
    hmm_cov_plof = df.loc[df["consequence"].isin({"stop_gained", "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant"}), "prob_0"].notna().mean() * 100.0
    hmm_cov_sp = df.loc[df["consequence"].isin({"splice_donor_variant", "splice_acceptor_variant"}), "prob_0"].notna().mean() * 100.0
    print(f"      HMM coverage: overall={hmm_cov:.2f}% | pLoF={hmm_cov_plof:.2f}% | splice_donor/acceptor={hmm_cov_sp:.2f}% ({time.time()-t2:.1f}s)", flush=True)

    # [3/4] Join DeepMind AlphaMissense (`am_pathogenicity` + `protein_variant`) on missense SNVs
    t3 = time.time()
    print("\n[3/4] Joining AlphaMissense_hg38.tsv.gz on missense variants...", flush=True)
    is_mis = (df["consequence"] == "missense_variant") & (df["ref"].str.len() == 1) & (df["alt"].str.len() == 1)
    mis_u = df.loc[is_mis, ["chr", "pos", "ref", "alt"]].drop_duplicates()
    wanted = pd.MultiIndex.from_arrays([mis_u["chr"], mis_u["pos"], mis_u["ref"], mis_u["alt"]])
    am_chunks = []
    am_reader = pd.read_csv(
        AM_PATH,
        sep="\t",
        header=3,
        usecols=["#CHROM", "POS", "REF", "ALT", "protein_variant", "am_pathogenicity"],
        dtype={"#CHROM": "string", "POS": "int64", "REF": "string", "ALT": "string", "protein_variant": "string", "am_pathogenicity": "float64"},
        chunksize=5_000_000,
    )
    for ci, ch in enumerate(am_reader, 1):
        ch = ch.rename(columns={"#CHROM": "chr", "POS": "pos", "REF": "ref", "ALT": "alt"})
        idx = pd.MultiIndex.from_arrays([ch["chr"], ch["pos"], ch["ref"], ch["alt"]])
        sub = ch[idx.isin(wanted)]
        if len(sub):
            am_chunks.append(sub)
        if ci % 5 == 0:
            print(f"      Scanned {ci*5:,}M AlphaMissense rows -> matched {sum(len(x) for x in am_chunks):,} ({time.time()-t3:.1f}s)", flush=True)

    if am_chunks:
        am_df = pd.concat(am_chunks, ignore_index=True)
        am_df = am_df.sort_values("am_pathogenicity", ascending=False).drop_duplicates(subset=["chr", "pos", "ref", "alt"])
        df = pd.merge(df, am_df, on=["chr", "pos", "ref", "alt"], how="left")
        del am_df, am_chunks
    else:
        df["am_pathogenicity"] = np.nan
        df["protein_variant"] = pd.Series(pd.NA, index=df.index, dtype="string")

    am_cov_mis = df.loc[is_mis, "am_pathogenicity"].notna().mean() * 100.0
    print(f"      AlphaMissense matched on {df['am_pathogenicity'].notna().sum():,} variants ({am_cov_mis:.2f}% of missense SNVs) in {time.time()-t3:.1f}s", flush=True)

    # [4/4] Save annotated parquet
    t4 = time.time()
    print(f"\n[4/4] Writing {OUT_PARQUET}...", flush=True)
    df.to_parquet(OUT_PARQUET, index=False)
    print(f"      Saved {len(df):,} rare coding standing-height variants across {df['gene_id'].nunique():,} genes in {time.time()-t4:.1f}s (total {time.time()-t0:.1f}s)", flush=True)
    print(f"      MAC quantiles: {np.quantile(df['mac'], [0, 0.25, 0.5, 0.75, 0.95, 0.99, 1.0])}", flush=True)
    print(f"      SE quantiles : {np.round(np.quantile(df['se'], [0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0]), 4)}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--validate-bipex", action="store_true", help="Run VEP concordance check on 100k BipEx variants")
    ap.add_argument("--run", action="store_true", help="Curate height single-variant summary stats")
    args = ap.parse_args()

    models, bins, smap = load_canonical_gencode_models(GTF_PATH, TWOBIT_PATH)
    if args.validate_bipex:
        validate_against_bipex(models, bins, smap)
    if args.run:
        run_height_curation(models, bins, smap)


if __name__ == "__main__":
    main()
