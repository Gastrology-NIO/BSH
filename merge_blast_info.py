import pandas as pd
# blastp -db ./databases/uniprot/trembl_sp  -out ./blast_results/uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins -query ../my.proteins.faa  -num_threads 10 \
# -outfmt "6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qcovs qseq sseq" \
# -evalue 0.01 \
# -qcov_hsp_perc 90


#./diamond makeblastdb 
# ../../diamond makedb --db proteins_uniprot --in uniprot_trembl.fasta
# ./diamond blastp --fast --db ./databases/uniprot/proteins_uniprot  --out ./blast_results/diamond_uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins --query ../my.proteins.faa \
# --outfmt 6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq qcovhsp

#../diamond makedb --db diamond_hmmer_pav --in hmmer_pav.fa
# ./diamond blastp --fast --db ./databases/diamond_hmmer_bsh  --out ./blast_results/diamond_hmmer_bsh_eval_0_01_hsp_perc_90 --query ../my.proteins.faa \
# --outfmt 6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq qcovhsp

#../diamond makedb --db diamond_hmmer_bsh --in hmmer_bsh.fa
# ./diamond blastp --fast --db ./databases/diamond_hmmer_pav  --out ./blast_results/diamond_hmmer_pav_eval_0_01_hsp_perc_90 --query ../my.proteins.faa \
# --outfmt 6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq qcovhsp


 
# blastp \
# >   -db ./databases/hmmer_bsh.fa \
# >   -out ./blast_results/hmmer_bsh_eval_0_01_hsp_perc_90 \
# >   -query ../my.proteins.faa \
# >   -num_threads 10 \
# >   -outfmt "6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitsco
# re qlen slen qcovs qseq sseq" \
# >   -evalue 0.01 \
# >   -qcov_hsp_perc 90

# blastp \
# >   -db ./databases/hmmer_pav.fa \
# >   -out ./blast_results/hmmer_pav_eval_0_01_hsp_perc_90 \
# >   -query ../my.proteins.faa \
# >   -num_threads 10 \
# >   -outfmt "6 qseqid sseqid pident ppos length mismatch gapopen qstart qend sstart send evalue bitsco
# re qlen slen qcovs qseq sseq" \
# >   -evalue 0.01 \
# >   -qcov_hsp_perc 90

# qseqid – Query sequence ID.
# sseqid – Subject protein ID.
# pident – Percentage of identical amino acids.
# ppos – Percentage of positive-scoring amino acid substitutions.
# length – Alignment length.
# evalue – Statistical significance of the alignment.
# bitscore – Bit score representing the strength of the alignment.
# qlen – Length of the query sequence.
# slen – Length of the subject protein.
# qcovs – Percentage of the query sequence covered by the alignment.
mafft --auto --thread 10 \
    bsh.fasta \
    > bsh_alignment.fasta

mafft --auto --thread 10 \
    pav.fasta \
    > pav_alignment.fasta

hmmbuild bsh_family.hmm bsh_alignment.fasta
hmmbuild pav_family.hmm pav_alignment.fasta

hmmsearch \
    --cpu 10 \
    -E 0.01 \
    --tblout bsh_hmmsearch.tsv \
    bsh_family.hmm \
    ./databases/uniprot/uniprot_trembl.fasta \
    > bsh_hmmsearch.log


hmmsearch \
    --cpu 10 \
    -E 0.01 \
    --tblout pav_hmmsearch.tsv \
    pav_family.hmm \
    ./databases/uniprot/uniprot_trembl.fasta \
    > pav_hmmsearch.log

files = {
    "PAV": "./blast_results/hmmer_pav_eval_0_01_hsp_perc_90",
    "BSH": "./blast_results/hmmer_bsh_eval_0_01_hsp_perc_90",
    "uniprot": "./blast_results/uniprot_trembl_eval_0_01_hsp_perc_90",
}

# Wczytanie wyników
dfs = []

columns = [
    "qseqid", "sseqid", "pident", "ppos", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovs", "qseq", "sseq"
]

dfs = []

for dataset, filename in files.items():
    df = pd.read_csv(
        filename,
        sep="\t",
        names=columns,
        header=None
    )

    print(dataset, df.shape)
    print(df[["qseqid", "sseqid", "evalue", "bitscore"]].head())

    df["bitscore"] = pd.to_numeric(df["bitscore"], errors="coerce")
    df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")

    df["dataset"] = dataset
    dfs.append(df)
print(df)

# Połączenie wszystkich zestawów
df = pd.concat(dfs, ignore_index=True)

# Najlepsze trafienie w każdym zestawie dla każdego query
best = (
    df.sort_values("bitscore", ascending=False)
      .groupby(["qseqid", "dataset"])
      .head(1)
)

# Porównanie zestawów
comparison = best.pivot(
    index="qseqid",
    columns="dataset",
    values=["sseqid", "pident", "evalue", "bitscore"]
)

comparison.columns = [
    f"{metric}_{dataset}"
    for metric, dataset in comparison.columns
]

comparison = comparison.reset_index()

# Wybór zestawu z najwyższym bitscore
score_cols = [f"bitscore_{name}" for name in files]

comparison["best_dataset"] = (
    comparison[score_cols]
    .idxmax(axis=1)
    .str.replace("bitscore_", "", regex=False)
)

comparison.to_csv(
    "./blast_results/comparison_ABC.tsv",
    sep="\t",
    index=False
)
