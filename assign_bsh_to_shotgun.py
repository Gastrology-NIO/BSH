
import click
import pandas as pd

def read_blast(blast_file):
  columns = [
    "qseqid", "sseqid", "pident", "ppos", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovs", "qseq", "sseq"
  ]
  df = pd.read_csv(
        blast_file,
        sep="\t",
        names=columns,
        header=None
    )

  print(dataset, df.shape)
  print(df[["qseqid", "sseqid", "evalue", "bitscore"]].head())

  df["bitscore"] = pd.to_numeric(df["bitscore"], errors="coerce")
  df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
  # change format tr|A0A8G2BZA1|A0A8G2BZA1_9BACT to A0A8G2BZA1 in column sseqid
  df['sseqid'] = df['sseqid'].str.split('|').str[1]
  return df
  


def read_bsh(bsh_file):
  columns=["target_name","score","evalue"]
  file=pd.read_csv(bsh_file, 
                  sep=";",
                  names=columns,
                  header=None)
  file['target_name'] = file['target_name'].str.split('|').str[1]

  return file
  
def assign(bsh, blast):
  blast['is_bsh'] = blast['sseqid'].isin(bsh['target_name'])
  return blast
  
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


