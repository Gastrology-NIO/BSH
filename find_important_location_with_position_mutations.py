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
        2:("C", "S"),
        18: "R", #? konserwownae
        19: "D",
        24: ("Y", "F"), 
        65: ("F", "A")
        79: "N",
        171: "N",
        224: "R",
        257: "Q"
        
    }
  #  Loop 1 (residues: 21–26), Loop 2 (residues: 56–63), Loop 3 (residues:127–138) and Loop 4 (residues: 257–268), 
# source: https://www.nature.com/articles/s41598-019-48850-6
# Rozpoznawanie i wiązanie GDCA: Tyr24/Phe, Phe65/Ala, Gln257 oraz pozostałe reszty tworzące kieszeń wiążącą.
# Kataliza: Cys2/Ser2, Asn79 i Asn171.
