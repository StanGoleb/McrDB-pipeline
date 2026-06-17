#!/bin/bash
source config.sh
set -e

mkdir -p ../data/taxdump
cd ../data/taxdump

echo "[INFO] Downloading NCBI TaxDump..."
wget https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip -O taxdmp.zip

echo "[INFO] Unzipping..."
unzip -o taxdmp.zip names.dmp nodes.dmp

echo "[INFO] Ready: nodes.dmp + names.dmp"
