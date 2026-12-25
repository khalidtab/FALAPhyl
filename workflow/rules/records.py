# Snakemake's records of how each result was made (.snakemake/metadata), and its marks of files that are not finished
# (.snakemake/incomplete), are in data/.snakemake in the image: start.sh makes links to it. When this folder was deleted while the
# container is open, the links lead nowhere and Snakemake would stop. Included first by workflow/snakefile.
import os
import sys

_gone = [path for path in (".snakemake/metadata", ".snakemake/incomplete") if os.path.islink(path) and not os.path.exists(path)]
for _path in _gone:
    os.makedirs(os.path.realpath(_path), exist_ok=True)
if ".snakemake/metadata" in _gone and os.path.isdir("data/tsv"):   # start.sh says the same about a folder without records, but this one gets new records now
    print("NOTE: the hidden folder data/.snakemake was deleted. It held the records of how your results were made. So most of the results in "
          "this folder stay as they are now, even after an edit of your files. To make them again, copy your biom file, your mapping file and "
          "falaphyl.yaml into a new folder and start there.", file=sys.stderr)
