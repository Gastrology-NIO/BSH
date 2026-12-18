import click
import pandas as pd
import os

def align_new_file(fasta_file, mafft_file):
  command = f"mafft --auto {fasta_file} > {mafft_file}"
  print(command)
  os.system(command)
  
def read_mafft(mafft_file):
  pass

def prepare_shotgun_fasta(shotgun_file, blast_results, save_file):
  # wybrać tylko te blast co najwyższy pident
  # df = blast_results.loc[blast_results.groupby("qseqid")["pident"].idxmax()].reset_index(drop=True)
  df = blast_results.groupby("qseqid")["sseqid"].apply(",".join).to_dict()
  # przypisać sekwencje z shotgun_file
  result={}
  with open(shotgun_file) as f:
    seq=None
    for line in f:
      if line.startswith(">"):
        if seq is not None:
          id=header.strip().replace(">", "").split()[0]
          if id in df:
            result[header.strip()+" "+df[id]+"\n"]=seq
        header=line 
        seq=""
      else:
        seq+=line
    if seq is not None:
      id=header.strip().replace(">", "").split()[0]
      if id in df:
        result[header.strip()+" "+df[id]+"\n"]=seq
  # zapisać do save_file, ale jako "a", bo juz jest w nim referencyjna sekwencja
  with open(save_file, "a") as f:
    for header, sequence in result.items():
      f.write(header)
      f.write(sequence)
  
def check_mutations(mafft_result, positions, tolerance=0.9):
  pass
  
def read_blast_proteins(blast_result):
  columns = [
    "qseqid", "sseqid", "pident", "ppos", "length",
    "mismatch", "gapopen", "qstart", "qend",
    "sstart", "send", "evalue", "bitscore",
    "qlen", "slen", "qcovs", "qseq", "sseq"
  ]
  df = pd.read_csv(
        blast_result,
        sep="\t",
        names=columns,
        header=None
    )

  print(df.shape)
  print(df[["qseqid", "sseqid", "evalue", "bitscore"]].head())

  df["bitscore"] = pd.to_numeric(df["bitscore"], errors="coerce")
  df["evalue"] = pd.to_numeric(df["evalue"], errors="coerce")
  # change format tr|A0A8G2BZA1|A0A8G2BZA1_9BACT to A0A8G2BZA1 in column sseqid
  df['sseqid'] = df['sseqid'].str.split('|').str[1]
  return df
  
def save_file(validated_proteins, out_file):
  pass

@click.command()
@click.option('--blast_result', default="./", help='File with count of genes.')
@click.option('--all_proteins', default="./", help='File with count of genes.')
@click.option('--output_file', default="./output_file_validated_bsh.csv", help='File with count of genes.')
@click.option('--tolerance', default=0.9, help='File with count of genes.')
@click.option('--mafft_file', default="./mafft_file.fa", help='File with count of genes.')
@click.option('--tmp_fasta_file_mafft', default="./tmp_fasta_file_mafft.fa", help='File with count of genes.')

def run(blast_result, all_proteins,output_file, tolerance=0.9, mafft_file="./mafft_file.fa", tmp_fasta_file_mafft="./tmp_fasta_file_mafft.fa"):
  default_positions={
        2:("C", "S"),
        19: "D",
        24: ("Y", "F"), 
        65: ("F", "A"),
        79: "N",
        171: "N",
        224: "R",
        257: "Q", 
        270: ("Q", "A") #https://static-content.springer.com/esm/art%3A10.1038%2Fs41598-019-48850-6/MediaObjects/41598_2019_48850_MOESM1_ESM.pdf -> count true positions
    } #https://www.nature.com/articles/s41598-019-48850-6/tables/2 
  reference_sequence = '''>J7H3P9
MCTAITLNGNSNYFGRNLDLDFSYGEEVIITPAEYEFKFRKEKAIKNHKSLIGVGIVAND
YPLYFDAINEDGLGMAGLNFPGNAYYSDALENDKDNITPFEFIPWILGQCSDVNEARNLV
EKINLINLSFSEQLPLAGLHWLIADREKSIVVEVTKSGVHIYDNPIGILTNNPEFNYQMY
NLNKYRNLSISTPQNTFSDSVDLKVDGTGFGGIGLPGDVSPESRFVRATFSKLNSSKGMT
VEEDITQFFHILGTVEQIKGVNKTESGKEEYTVYSNCYDLDNKTLYYTTYENRQIVAVTL
NKDKDGNRLVTYPFERKQIINKLN
'''
  with open(tmp_fasta_file_mafft, "w") as f:
    f.write(reference_sequence)
  blast_results=read_blast_proteins(blast_result)
  prepare_shotgun_fasta(all_proteins, blast_results, tmp_fasta_file_mafft)
  align_new_file(tmp_fasta_file_mafft, mafft_file)
  mafft_res=read_mafft(mafft_file)
  validated_proteins=check_mutations(mafft_res, default_positions, float(tolerance))
  save_file(validated_proteins, output_file)
  
  #  Loop 1 (residues: 21–26), Loop 2 (residues: 56–63), Loop 3 (residues:127–138) and Loop 4 (residues: 257–268), 
# source: https://www.nature.com/articles/s41598-019-48850-6
# Rozpoznawanie i wiązanie GDCA: Tyr24/Phe, Phe65/Ala, Gln257 oraz pozostałe reszty tworzące kieszeń wiążącą.
# Kataliza: Cys2/Ser2, Asn79 i Asn171.

if __name__=="__main__":
  run()


# python3 ./find_important_location_with_position_mutations.py --blast_result ./bsh_diamond_blast.txt --all_proteins ../my.proteins.faa 
