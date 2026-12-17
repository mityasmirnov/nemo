"""NEMO (Nonsense-mediated decay Escape MOdel) features, computed from the transcript only .

Pure functions, numpy / pandas only. A transcript structure is (exon lengths 5'->3' in nt, 1-based transcript position of the first CDS nt,
CDS length in nt including the stop codon). A premature stop is given by `stop_cds_nt`: the 1-based CDS position of the first nt of the
stop codon (for a frameshift, the NEW stop). Features never use an outcome.

NMDetective-style rules (Lindeboom 2019, 2016): last exon; <= 50 nt upstream of the last exon-exon junction; single exon; long exon
(PTC exon > 407 nt); start-proximal (stop < 150 nt from the start codon, owner rule 2026-12-13).
"""
import gzip
import re
from dataclasses import dataclass

import numpy as np
import pandas as pd

LONG_EXON_NT = 407


@dataclass(frozen=True)
class Structure:
    exon_lens: tuple      # exon lengths 5'->3' (nt), whole transcript incl. UTR
    cds_start_tx: int     # 1-based transcript position of the first CDS nt
    cds_len: int          # CDS length incl. the stop codon (nt)


def ptc_features(S, stop_cds_nt):
    """Feature dict for one premature stop; None when the stop lies outside the CDS."""
    if not (1 <= stop_cds_nt <= S.cds_len - 3):  # a stop in the last codon is the normal stop
        return None
    ptc_tx = S.cds_start_tx + int(stop_cds_nt) - 1
    ends = np.cumsum(S.exon_lens)                      # transcript position of the last nt of each exon
    ex = int(np.searchsorted(ends, ptc_tx))            # 0-based exon index containing the PTC
    starts = np.concatenate([[0], ends[:-1]])
    n = len(S.exon_lens)
    last_junction = int(ends[-2]) if n > 1 else 0
    d_last = last_junction - ptc_tx                     # > 0: PTC upstream of the last junction; <= 0: inside the last exon
    f = {"stop_cds_nt": float(stop_cds_nt), "n_exons": n, "ptc_exon": ex + 1, "ptc_exon_len": int(S.exon_lens[ex]),
         "n_junctions_downstream": n - 1 - ex, "d_last_junction": float(d_last), "cds_len": S.cds_len,
         "frac_cds": stop_cds_nt / S.cds_len, "nt_to_normal_stop": float(S.cds_len - stop_cds_nt),
         "utr3_len": int(ends[-1] - (S.cds_start_tx + S.cds_len - 1)), "utr5_len": S.cds_start_tx - 1}
    f["single_exon"] = n == 1
    f["last_exon"] = n > 1 and ex == n - 1
    f["within_50nt"] = n > 1 and ex < n - 1 and 0 < d_last <= 50
    f["long_exon"] = int(S.exon_lens[ex]) > LONG_EXON_NT and not f["last_exon"] and not f["single_exon"]
    f["start_proximal"] = stop_cds_nt < 150
    f["rule_escape"] = f["single_exon"] or f["last_exon"] or f["within_50nt"]
    # owner rule 2026-12-13: <= 100 nt escape, 100-150 partial, > 150 NMD; EJC escape classes override
    f["owner_rule"] = 0.0 if f["rule_escape"] else (0.0 if stop_cds_nt <= 100 else 0.5 if stop_cds_nt <= 150 else 1.0)
    return f


def load_structures(gtf_path, tx_ids):
    """Parse a GENCODE GTF (exon, CDS, stop_codon lines) into {ENST (no version): Structure} for the requested transcripts."""
    want = set(tx_ids)
    ex, cds, stop = {}, {}, set()
    op = gzip.open if str(gtf_path).endswith(".gz") else open
    with op(gtf_path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 8)
            if f[2] not in ("exon", "CDS", "stop_codon"):
                continue
            m = re.search(r'transcript_id "(ENST[R0-9]+)', f[8])
            if not m or m.group(1) not in want:
                continue
            tx = m.group(1)
            if f[2] == "exon":
                ex.setdefault(tx, []).append((int(f[3]), int(f[4]), f[6]))
            elif f[2] == "CDS":
                cds.setdefault(tx, []).append((int(f[3]), int(f[4])))
            else:
                stop.add(tx)
    out = {}
    for tx, exons in ex.items():
        if tx not in cds:
            continue
        plus = exons[0][2] == "+"
        e = sorted(exons) if plus else sorted(exons, reverse=True)
        c = cds[tx]
        g0 = min(a for a, _ in c) if plus else max(b for _, b in c)
        t, tcds = 0, None
        for s, en, _ in e:
            if s <= g0 <= en:
                tcds = t + (g0 - s if plus else en - g0) + 1
            t += en - s + 1
        if tcds is None:
            continue
        cl = sum(b - a + 1 for a, b in c) + (3 if tx in stop else 0)
        out[tx] = Structure(tuple(en - s + 1 for s, en, _ in e), tcds, cl)
    return out


def feature_frame(units, structures, tx_col="transcript", stop_col="stop_cds_nt"):
    """Add the transcript features to a units DataFrame (rows without a structure or with a stop outside the CDS are dropped, counted)."""
    rows, keep = [], []
    for i, (tx, st) in enumerate(zip(units[tx_col], units[stop_col])):
        S = structures.get(str(tx).split(".")[0])
        f = ptc_features(S, st) if S is not None and pd.notna(st) else None
        if f is not None:
            rows.append(f); keep.append(i)
    F = pd.DataFrame(rows, index=units.index[keep]).add_prefix("f_")
    return units.loc[units.index[keep]].join(F, rsuffix="_dup"), len(units) - len(keep)


def restart_features(cds, stop_cds_nt):
    """First in-frame ATG after the premature-stop codon in the reference CDS (any Kozak context).
    Returns (restart amino acid, fraction of the protein lost before it) or (nan, nan) when there is none."""
    n_aa = len(cds) // 3 - 1
    for i in range((int(stop_cds_nt) - 1) // 3 + 1, n_aa):
        if cds[3 * i:3 * i + 3] == "ATG":
            return float(i + 1), i / n_aa
    return np.nan, np.nan


# ---- mis-spliced mRNA, new stops of frameshifts (mirror of the Guideliner prepare functions; the Rust core implements the same)
def after_removal(S, a, b):
    """Structure of the mis-spliced mRNA that lacks transcript interval a..b (1-based, inclusive): exon lengths lose the removed
    bases (an emptied exon disappears), the CDS loses its removed coding bases, a removed 5'UTR part moves the CDS start."""
    lens, acc = [], 0
    for n in S.exon_lens:
        s, e = acc + 1, acc + n; acc += n
        m = n - max(0, min(b, e) - max(a, s) + 1)
        if m > 0: lens.append(m)
    c1 = S.cds_start_tx; c2 = c1 + S.cds_len - 1
    removed_cds = max(0, min(b, c2) - max(a, c1) + 1)
    removed_5utr = max(0, min(b, c1 - 1) - a + 1) if a < c1 else 0
    return Structure(tuple(lens), c1 - removed_5utr, S.cds_len - removed_cds)


def mutant_stop(cds, cs, ce, alt):
    """First in-frame stop (1-based CDS position of its first nt) of the mutant CDS, searched from the codon holding the variant.
    cs, ce = VEP cds_start / cds_end (an insertion has cs = ce + 1); alt = allele on the transcript strand ('' when deleted). None if there is none."""
    mut = cds[:cs - 1] + alt + cds[ce:]
    for i in range(3 * ((cs - 1) // 3), len(mut) - 2, 3):
        if mut[i:i + 3].upper() in ("TAA", "TAG", "TGA"):
            return i + 1
    return None


def stop_status(p, cds_len):
    """'premature' (scored), 'at_normal_stop' (the new stop is the normal stop codon or beyond it) or 'no_stop' (no stop in the mutant CDS)."""
    if p is None: return "no_stop"
    return "premature" if 1 <= p <= cds_len - 3 else "at_normal_stop"
