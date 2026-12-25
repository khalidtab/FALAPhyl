#!/bin/bash
echo ""
echo ""
echo -e "\033[0;32m====================\033[0m"
echo -e "\033[0;32mWelcome to FALAPhyl!\033[0m"
echo -e "\033[0;32m====================\033[0m"
echo ""
echo ""
echo "Copying the template files in your directory if they don't exist (FALAPhyl_environments.txt, falaphyl.yaml, FALAPhyl_metadata.txt)"
# Step 1: Copy files as needed (if applicable)
cp -pn FALAPhyl_environments.txt data/
cp -pn falaphyl.yaml data/
cp -pn FALAPhyl_metadata.txt data/
# Step 2: Snakemake's records of how each result was made (mapping file, settings, command) and its marks of files that are not
# finished go into the data folder. docker run --rm deletes everything else, and without the records Snakemake does not see most edits
# of the mapping file and of falaphyl.yaml.
if [ -n "$(ls data/tsv 2>/dev/null)" ] && [ -z "$(find data/.snakemake -type f 2>/dev/null | head -1)" ]; then
  echo -e "\033[0;33mThe results in this folder have no records of how they were made (earlier versions of FALAPhyl did not keep them). So most of them stay as they are, even after an upgrade or an edit of your files. To make them again, copy your biom file, your mapping file and falaphyl.yaml into a new folder and start there.\033[0m"
else
  for records in metadata incomplete; do
    mkdir -p data/.snakemake/$records .snakemake/$records
    [ -L .snakemake/$records ] || { cp -R .snakemake/$records data/.snakemake/ && rm -r .snakemake/$records && ln -s ../data/.snakemake/$records .snakemake/$records; }
  done
fi

echo ""
echo ""
echo "Example command(s):"
echo -e "\033[0;36msnakemake include_biom_and_meta alpha beta breakdown diff network paired_beta paired_alpha paired_diff --use-conda --cores all --keep-going --retries 5 --rerun-incomplete --scheduler greedy \033[0m"
echo "The analysis modules below run only when switched on in falaphyl.yaml, except qc and composition, which run whenever their targets are requested:"
echo -e "\033[0;36msnakemake beta_models constrained_ordination composition alpha_lmm batch qc decontam clinical siamcat source_tracking netcomi ancombc2 --use-conda --cores all --keep-going --retries 5 --rerun-incomplete --scheduler greedy \033[0m"
echo "Please copy and paste the above command(s) or type your own command below."
echo ""
echo ""
# Open an interactive bash shell so the user can input commands
exec bash
