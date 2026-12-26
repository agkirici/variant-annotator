"""Predict the protein-level effect of DNA variants on a coding sequence."""
import argparse
import csv
import sys

BASES = "TCAG"
AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODONS = {a + b + c: AMINO[16 * i + 4 * j + k]
          for i, a in enumerate(BASES) for j, b in enumerate(BASES) for k, c in enumerate(BASES)}
SPLICE = 2


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif line:
                seqs[name].append(line.upper())
    return {n: "".join(parts) for n, parts in seqs.items()}


def translate(dna):
    protein = []
    for i in range(0, len(dna) - 2, 3):
        aa = CODONS.get(dna[i:i + 3], "X")
        protein.append(aa)
        if aa == "*":
            break
    return "".join(protein)


class Transcript:
    """Forward-strand transcript; exons are 1-based inclusive coding intervals in order."""

    def __init__(self, genome, exons):
        self.genome, self.exons = genome, exons
        self.positions = [p for start, end in exons for p in range(start, end + 1)]
        self.cds = "".join(genome[p - 1] for p in self.positions)

    def near_splice(self, start, end):
        junctions = []
        for i, (first, last) in enumerate(self.exons):
            if i:
                junctions.append((first - SPLICE, first - 1))
            if i < len(self.exons) - 1:
                junctions.append((last + 1, last + SPLICE))
        return any(start <= hi and end >= lo for lo, hi in junctions)

    def annotate(self, pos, ref, alt):
        """Return (consequence, protein change) for one variant in VCF coordinates."""
        ref, alt = ref.upper(), alt.upper()
        if self.genome[pos - 1:pos - 1 + len(ref)] != ref:
            raise ValueError(f"reference allele {ref} does not match the genome at {pos}")
        while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
            pos, ref, alt = pos + 1, ref[1:], alt[1:]
        end = pos + max(len(ref), 1) - 1
        if self.near_splice(pos, end):
            return "splice_site", "."
        covered = [p for p in range(pos, pos + len(ref)) if p in self.positions]
        if ref and not covered:
            return "non_coding", "."
        if not ref and not (pos in self.positions and pos - 1 in self.positions):
            either = pos in self.positions or pos - 1 in self.positions
            return ("exon_boundary" if either else "non_coding"), "."
        if ref and len(covered) != len(ref):
            return "exon_boundary", "."
        at = self.positions.index(pos)
        mutated = self.cds[:at] + alt + self.cds[at + len(ref):]
        if len(ref) != len(alt):
            kind = "frameshift" if (len(alt) - len(ref)) % 3 else (
                "inframe_insertion" if len(alt) > len(ref) else "inframe_deletion")
            return kind, f"p.{at // 3 + 1}{'fs' if kind == 'frameshift' else ''}"
        before, after = translate(self.cds), translate(mutated)
        codon = at // 3
        old = before[codon]
        new = CODONS.get(mutated[codon * 3:codon * 3 + 3], "X")
        if before == after:
            return "synonymous", f"p.{old}{codon + 1}="
        if codon == 0:
            return "start_lost", f"p.{old}1?"
        if new == "*":
            return "stop_gained", f"p.{old}{codon + 1}*"
        if old == "*":
            return "stop_lost", f"p.*{codon + 1}{new}"
        return "missense", f"p.{old}{codon + 1}{new}"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fasta")
    parser.add_argument("variants", help="tab-separated: pos, ref, alt")
    parser.add_argument("--exons", required=True, help="e.g. 4-12,23-31")
    args = parser.parse_args(argv)
    genome = next(iter(read_fasta(args.fasta).values()))
    exons = [tuple(map(int, e.split("-"))) for e in args.exons.split(",")]
    transcript = Transcript(genome, exons)
    out = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    out.writerow(["pos", "ref", "alt", "consequence", "protein"])
    with open(args.variants) as handle:
        for pos, ref, alt in csv.reader(handle, delimiter="\t"):
            out.writerow([pos, ref, alt, *transcript.annotate(int(pos), ref, alt)])


if __name__ == "__main__":
    main()
