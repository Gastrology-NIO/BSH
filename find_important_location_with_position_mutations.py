def align_new_file(fasta_file, mafft_file):
  command = f"mafft --auto {fasta_file} > {mafft_file}"
  os.system(command)
  
def read_mafft(mafft_file):
  pass

def check_if_active_center(location):
  pass

def check_mutations():
  pass

def save_file(out_file):
  pass


def run():
  location=(10,100)
  default_positions=important_positions={
        2: "C",
        18: "R",
        21: "D",
        (81, 82): "N", # często F, Y lub W
        175: "N",
        228: "R",
    }
