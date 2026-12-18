import click
#  sth wrong, penicilin in file, not bsh - test it
# python3 ./validate_bsh.py --pav_file ./blast_results/hmmer_pav_eval_0_01_hsp_perc_90  --bsh_file ./blast_results/hmmer_bsh_eval_0_01_hsp_perc_90 --out_file ./validated_bsh.csv
def parse_tblout(file_path):
  result={}
  with open(file_path) as f:
      for line in f:
          if line.startswith("#"):
              continue
          parts = line.strip().split()
          target_name = parts[0]
          evalue = float(parts[4])
          score = float(parts[5])
          result[target_name] = {"evalue":evalue, "score":score}
  return result

# Pliki wyników
def compare_families(fam1, fam2):
  result={}
  family_no=0
  for target1, info1 in fam1.items():
    family_no=0
    if target1 in fam2:
      info2=fam2[target1]
      print(f"Family1: score={info1['score']}, evalue={info1['evalue']}")
      print(f"Family2: score={info2['score']}, evalue={info2['evalue']}")
      delta = info1['score'] - info2['score']
      if delta > 5:
          print("Protein belongs to Family 1")
      elif delta < -5:
          print("Protein belongs to Family 2")
          family_no=1    

      else:
          print("Scores are close — manual inspection needed",target1, info1, info2, delta)
          family_no=input()
      if int(family_no)==1:
        result[target1] = info1
    else:
      result[target1] = info1
  return result



def write_bsh_family(proteins_family_bsh, out_file):
  with open(out_file, "w") as f:
    f.write("target_name;score;evalue\n")
    for target_name, target_stats in proteins_family_bsh.items():
      f.write(f"{target_name}; {target_stats['score']}; {target_stats['evalue']}\n")

@click.command()
@click.option('--pav_file', default="./", help='File with count of genes.')
@click.option('--bsh_file', default="./", help='File with count of genes.')
@click.option('--out_file', default="./", help='Out file with normalised genes statistics.')
def run(pav_file, bsh_file, out_file):
  fam1 = parse_tblout(pav_file)
  fam2 = parse_tblout(bsh_file)
  proteins_family_bsh=compare_families(fam1, fam2)
  write_bsh_family(proteins_family_bsh, out_file)


if __name__=="__main__":
  run()
    
