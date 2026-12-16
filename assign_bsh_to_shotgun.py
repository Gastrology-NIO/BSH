
import click
import pandas as pd

#replaced with grep regexp (large file)
tail -n +2 validated_bsh.csv | cut -d';' -f1 | awk -F'|' '{print "|" $2 "|"}' > validated_bsh_ids.txt
grep -Ff <(tail -n +2 tabela1.txt | cut -d';' -f1 | awk -F'|' '{print $2}') tabela2.txt

grep -Ff validated_bsh_ids.txt ./blast_results/diamond_uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins

grep -Ff <(tail -n +2 ./validated_bsh.csv | cut -d';' -f1 | awk -F'|' '{print $2}') ./blast_results/diamond_uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins
grep -E "$(tail -n +2 ./validated_bsh.csv | cut -d';' -f1 | awk -F'|' '{print "\\|" $2 "\\|"}' | paste -sd'|' -)" ./blast_results/diamond_uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins

awk -F'[;|]' '
NR==FNR {
    if (FNR>1) ids[$2]=1
    next
}
{
    split($2, a, "|")
    if (a[2] in ids) print
}
' ./validated_bsh.csv ./blast_results/diamond_uniprot_trembl_eval_0_01_hsp_perc_90_all_proteins


def read_blast(blast_file):
  columns = [
    "qseqid", "sseqid", "pident", "ppos", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovs", "qseq", "sseq"
  ]
  sep="\t"
  with open(blast_file) as f:
    for line in f:
      if line.strip()=="\t".join(columns):
        pass
      else:
        l=line.split("\t")
        yield {"protein_name":l[1].split("|")[1]}, line
  # df = pd.read_csv(
  #       blast_file,
  #       sep="\t",
  #       names=columns,
  #       header=None
  #   )

  # print(dataset, df.shape)
  # print(df[["qseqid", "sseqid", "evalue", "bitscore"]].head())

  # df["bitscore"] = pd.to_numeric(df["bitscore"], errors="coerce")
  # df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
  # # change format tr|A0A8G2BZA1|A0A8G2BZA1_9BACT to A0A8G2BZA1 in column sseqid
  # df['sseqid'] = df['sseqid'].str.split('|').str[1]
  # return df
  


def read_bsh(bsh_file):
  columns=["target_name","score","evalue"]
  file=pd.read_csv(bsh_file, 
                  sep=";",
                  names=columns,
                  header=None)
  file['target_name'] = file['target_name'].str.split('|').str[1]

  return file
  
def assign(bsh, blast):
  result=set()
  for blast_info, blast_line in blast:
    result.add(blast_line)
  return blast_line
  
def save_res(assigned_proteins, out_file):
  assigned_proteins.to_csv(out_file, index=False)

@click.command()
@click.option('--bsh_file', default="./", help='File with count of genes.')
@click.option('--blast_file', default="./", help='File with count of genes.')
@click.option('--out_file', default="./", help='Out file with normalised genes statistics.')
def run(bsh_file, blast_file, out_file):
  blast=read_blast(blast_file)
  bsh=read_bsh(bsh_file)
  res=assign(bsh, blast)
  save_res(res, out_file)

if __name__=="__main__":
  run()


