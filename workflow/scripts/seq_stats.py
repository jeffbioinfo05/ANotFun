"""Basic statistics for a protein FASTA proteome."""
import statistics as st


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = (line[1:].split()[0] if len(line) > 1 else ""), []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


faa = snakemake.input.faa
sample = snakemake.params.sample

lengths, complete, total = [], 0, 0
for _, s in read_fasta(faa):
    s_core = s.rstrip("*")
    lengths.append(len(s_core.replace("*", "")))
    total += 1
    internal_stop = "*" in s_core
    if s[:1] == "M" and not internal_stop:
        complete += 1

n = len(lengths)
with open(snakemake.output.tsv, "w") as out:
    out.write("sample\tn_proteins\ttotal_aa\tmean_len\tmedian_len\tpct_complete_models\n")
    if n:
        out.write(
            f"{sample}\t{n}\t{sum(lengths)}\t{sum(lengths)/n:.1f}\t"
            f"{st.median(lengths):.1f}\t{100*complete/n:.1f}\n"
        )
    else:
        out.write(f"{sample}\t0\t0\t0\t0\t0\n")
