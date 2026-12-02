
import click

def read_blast():
  pass
  
def read_bsh():
  pass
  
def assign(bsh, blast):
  pass
  
def save_res(assigned_proteins):
  pass

@click.command()
@click.option('--bsh_file', default="./", help='File with count of genes.')
@click.option('--blast_file', default="./", help='File with count of genes.')
@click.option('--out_file', default="./", help='Out file with normalised genes statistics.')
def run(bsh_file, blast_file, out_file):
  pass


if __name__=="__main__":
  run()


