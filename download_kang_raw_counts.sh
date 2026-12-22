#!/usr/bin/env bash
# Run from the project root.
set -e

mkdir -p data
cd data

base_url="https://raw.githubusercontent.com/chriscainx/gastric-cancer/main/00.Processed%20Data"

for i in 00 01 02 03 04 05 06 07 08; do
    curl -fL --retry 3 "$base_url/raw_counts.csv.gz$i" \
        -o "raw_counts.csv.gz$i"
done

cat raw_counts.csv.gz0[0-8] > raw_counts.csv.gz.tmp
gzip -t < raw_counts.csv.gz.tmp
mv raw_counts.csv.gz.tmp raw_counts.csv.gz

echo "Done: data/raw_counts.csv.gz"
