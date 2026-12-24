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
